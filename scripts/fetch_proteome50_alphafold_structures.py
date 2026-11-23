"""Fetch AlphaFold DB structures for proteome50 SwissProt accessions.

Resumable, batched, and status-tracked.  Run with --help for options.

Typical usage
-------------
# Pilot: process first 1000 pending accessions
python scripts/fetch_proteome50_alphafold_structures.py --limit 1000

# Full run (after pilot validation)
python scripts/fetch_proteome50_alphafold_structures.py

# Retry only previous errors
python scripts/fetch_proteome50_alphafold_structures.py --retry-errors

# Dry-run: show what would run without downloading
python scripts/fetch_proteome50_alphafold_structures.py --limit 10 --dry-run
"""
import argparse
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE = Path(
    "/mnt/c/Users/Daniela/OneDrive - Universidad Nacional de Colombia"
    "/Escritorio/Tareas/Trabajo C.elegans/CeMbio"
)
REPO = Path.home() / "code" / "celegans-struct-annotator"

IN_TABLE    = BASE / "tables" / "proteome50_swissprot_accessions_for_alphafold.tsv"
STATUS_FILE = BASE / "tables" / "proteome50_alphafold_fetch_status.tsv"
STRUCT_DIR  = BASE / "structures" / "alphafold"
OUT_NOTE    = BASE / "notes"  / "proteome50_alphafold_fetch_summary.txt"
OUT_SUMMARY = REPO / "docs"   / "tables" / "proteome50_alphafold_fetch_summary.tsv"

AF_API     = "https://alphafold.ebi.ac.uk/api/prediction"
USER_AGENT = "celegans-struct-annotator/1.0 (research)"

STATUS_COLS = [
    "swissprot_accession",
    "alphafold_status",        # found | not_found | error
    "alphafold_version",
    "alphafold_plddt",
    "alphafold_cif_url",
    "alphafold_pdb_url",
    "alphafold_cif_path",
    "alphafold_pdb_path",
    "fetch_timestamp",
    "fetch_note",
]


# ---------------------------------------------------------------------------
# Network helpers
# ---------------------------------------------------------------------------

def _get(url: str, binary: bool = False, timeout: int = 30):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read() if binary else json.loads(resp.read())


def fetch_accession(acc: str, struct_dir: Path, dry_run: bool) -> dict:
    """Query AlphaFold API and download .cif/.pdb.  Returns a status dict."""
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    api_data = _get(f"{AF_API}/{acc}")
    if not api_data:
        return {
            "alphafold_status": "not_found",
            "alphafold_version": "", "alphafold_plddt": "",
            "alphafold_cif_url": "", "alphafold_pdb_url": "",
            "alphafold_cif_path": "", "alphafold_pdb_path": "",
            "fetch_timestamp": now, "fetch_note": "empty API response",
        }

    entry   = api_data[0]
    cif_url = entry["cifUrl"]
    pdb_url = entry["pdbUrl"]
    version = str(entry.get("latestVersion", ""))
    plddt   = str(entry.get("globalMetricValue", ""))

    # File names derived from the URL to avoid version guessing
    cif_name = cif_url.rstrip("/").split("/")[-1]
    pdb_name = pdb_url.rstrip("/").split("/")[-1]
    cif_path = struct_dir / cif_name
    pdb_path = struct_dir / pdb_name

    if dry_run:
        return {
            "alphafold_status": "dry_run",
            "alphafold_version": version, "alphafold_plddt": plddt,
            "alphafold_cif_url": cif_url, "alphafold_pdb_url": pdb_url,
            "alphafold_cif_path": str(cif_path), "alphafold_pdb_path": str(pdb_path),
            "fetch_timestamp": now, "fetch_note": "dry-run; not downloaded",
        }

    cif_path.write_bytes(_get(cif_url, binary=True))
    pdb_path.write_bytes(_get(pdb_url, binary=True))

    return {
        "alphafold_status": "found",
        "alphafold_version": version, "alphafold_plddt": plddt,
        "alphafold_cif_url": cif_url, "alphafold_pdb_url": pdb_url,
        "alphafold_cif_path": str(cif_path), "alphafold_pdb_path": str(pdb_path),
        "fetch_timestamp": now, "fetch_note": f"AlphaFold DB v{version} pLDDT={plddt}",
    }


# ---------------------------------------------------------------------------
# Status file helpers — append-friendly; deduplication on load
# ---------------------------------------------------------------------------

def load_status(path: Path) -> dict:
    """Return dict {accession: status_row} from status file.  Last row wins."""
    if not path.exists():
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    # Keep last occurrence (most recent run) per accession
    df = df.drop_duplicates(subset=["swissprot_accession"], keep="last")
    return df.set_index("swissprot_accession").to_dict(orient="index")


def save_status(path: Path, status: dict) -> None:
    rows = [{"swissprot_accession": acc, **vals} for acc, vals in status.items()]
    df = pd.DataFrame(rows, columns=STATUS_COLS)
    df.to_csv(path, sep="\t", index=False)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--limit",        type=int, default=None,
                        help="Max number of pending accessions to attempt this run (default: all).")
    parser.add_argument("--batch-size",   type=int, default=50,
                        help="Save status file after every N accessions (default: 50).")
    parser.add_argument("--delay",        type=float, default=1.5,
                        help="Seconds between API requests (default: 1.5).")
    parser.add_argument("--retry-errors", action="store_true",
                        help="Re-attempt accessions previously recorded as 'error'.")
    parser.add_argument("--dry-run",      action="store_true",
                        help="Query API metadata but do not download files.")
    args = parser.parse_args()

    STRUCT_DIR.mkdir(parents=True, exist_ok=True)

    # Load accession list (ordered by priority from selection script)
    print(f"Loading accession list: {IN_TABLE}")
    acc_df = pd.read_csv(IN_TABLE, sep="\t", dtype=str).fillna("")
    all_accessions = acc_df["swissprot_accession"].tolist()
    print(f"  Total eligible accessions: {len(all_accessions):,}")

    # Load existing status
    status = load_status(STATUS_FILE)
    print(f"  Already resolved in status file: {len(status):,}")

    # Determine which accessions are still pending
    skip_statuses = {"found", "not_found"}
    if not args.retry_errors:
        skip_statuses.add("error")

    pending = [
        acc for acc in all_accessions
        if status.get(acc, {}).get("alphafold_status", "pending") not in skip_statuses
    ]

    already_found    = sum(1 for v in status.values() if v["alphafold_status"] == "found")
    already_notfound = sum(1 for v in status.values() if v["alphafold_status"] == "not_found")
    already_error    = sum(1 for v in status.values() if v["alphafold_status"] == "error")

    print(f"  Already found:     {already_found:,}")
    print(f"  Already not_found: {already_notfound:,}")
    print(f"  Already error:     {already_error:,}")
    print(f"  Pending this run:  {len(pending):,}")

    if args.limit:
        targets = pending[: args.limit]
        print(f"  Limit applied:     {args.limit:,}  →  will attempt {len(targets):,}")
    else:
        targets = pending

    if not targets:
        print("\nNothing to do — all accessions already resolved.")
        _write_summary(status, all_accessions, args)
        return

    print(f"\nStructures → {STRUCT_DIR}")
    if args.dry_run:
        print("DRY-RUN MODE — API will be queried but no files written.\n")
    print()

    n_total = len(targets)
    batch_count = 0

    for i, acc in enumerate(targets, 1):
        conf = acc_df.loc[acc_df["swissprot_accession"] == acc, "confidence"].values
        conf_label = conf[0] if len(conf) else "?"
        print(f"  [{i}/{n_total}] {acc}  ({conf_label}) ...", end=" ", flush=True)

        try:
            result = fetch_accession(acc, STRUCT_DIR, dry_run=args.dry_run)
            status[acc] = result
            st = result["alphafold_status"]
            note = result.get("fetch_note", "")
            print(f"{st}  [{note}]" if note else st)

        except urllib.error.HTTPError as e:
            now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            if e.code == 404:
                st, note = "not_found", "HTTP 404 — not in AlphaFold DB"
            else:
                st, note = "error", f"HTTP {e.code}: {e.reason}"
            status[acc] = _empty_result(st, note, now)
            print(st)

        except Exception as e:
            now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            note = str(e)[:200]
            status[acc] = _empty_result("error", note, now)
            print(f"error: {note}")

        time.sleep(args.delay)
        batch_count += 1

        if batch_count % args.batch_size == 0:
            save_status(STATUS_FILE, status)
            print(f"    [checkpoint saved — {batch_count} processed this run]")

    # Final save
    save_status(STATUS_FILE, status)
    print(f"\nStatus file saved: {STATUS_FILE}")

    _write_summary(status, all_accessions, args)


def _empty_result(st: str, note: str, timestamp: str) -> dict:
    return {
        "alphafold_status": st,
        "alphafold_version": "", "alphafold_plddt": "",
        "alphafold_cif_url": "", "alphafold_pdb_url": "",
        "alphafold_cif_path": "", "alphafold_pdb_path": "",
        "fetch_timestamp": timestamp, "fetch_note": note,
    }


def _write_summary(status: dict, all_accessions: list, args) -> None:
    counts = {"found": 0, "not_found": 0, "error": 0, "dry_run": 0}
    for v in status.values():
        st = v.get("alphafold_status", "")
        if st in counts:
            counts[st] += 1

    n_total    = len(all_accessions)
    n_resolved = len(status)
    n_pending  = n_total - n_resolved

    # Repo-safe TSV summary (just counts)
    summary_rows = [
        {"metric": "total_eligible_accessions",    "value": n_total},
        {"metric": "resolved_in_status_file",      "value": n_resolved},
        {"metric": "found",                        "value": counts["found"]},
        {"metric": "not_found",                    "value": counts["not_found"]},
        {"metric": "error",                        "value": counts["error"]},
        {"metric": "dry_run",                      "value": counts["dry_run"]},
        {"metric": "pending_not_yet_attempted",    "value": n_pending},
    ]
    pd.DataFrame(summary_rows).to_csv(OUT_SUMMARY, sep="\t", index=False)

    with OUT_NOTE.open("w", encoding="utf-8") as f:
        f.write("Proteome 50 percent AlphaFold DB fetch summary\n")
        f.write("==============================================\n\n")

        f.write("Parameters\n")
        f.write("----------\n")
        f.write(f"  AlphaFold API:      {AF_API}\n")
        f.write(f"  Limit this run:     {args.limit if args.limit else 'all pending'}\n")
        f.write(f"  Batch size:         {args.batch_size}\n")
        f.write(f"  Delay (s):          {args.delay}\n")
        f.write(f"  Retry errors:       {args.retry_errors}\n")
        f.write(f"  Dry run:            {args.dry_run}\n")
        f.write(f"  Structure dir:      {STRUCT_DIR}\n\n")

        f.write("Progress\n")
        f.write("--------\n")
        f.write(f"  Total eligible accessions:   {n_total:>7,}\n")
        f.write(f"  Resolved (status file):      {n_resolved:>7,}\n")
        f.write(f"    found:                     {counts['found']:>7,}\n")
        f.write(f"    not_found:                 {counts['not_found']:>7,}\n")
        f.write(f"    error:                     {counts['error']:>7,}\n")
        f.write(f"    dry_run:                   {counts['dry_run']:>7,}\n")
        f.write(f"  Still pending:               {n_pending:>7,}\n\n")

        f.write("Files\n")
        f.write("-----\n")
        f.write(f"  Accession list:  {IN_TABLE}\n")
        f.write(f"  Status file:     {STATUS_FILE}\n")
        f.write(f"  Structures:      {STRUCT_DIR}\n")
        f.write(f"  This note:       {OUT_NOTE}\n")
        f.write(f"  Repo summary:    {OUT_SUMMARY}\n\n")

        f.write("Resuming\n")
        f.write("--------\n")
        f.write("  Re-run the same command to continue from where it stopped.\n")
        f.write("  found/not_found entries are never retried unless you delete the status file.\n")
        f.write("  Use --retry-errors to reattempt failed accessions.\n\n")

        f.write("Scientific caution\n")
        f.write("------------------\n")
        f.write("  Structures are for SwissProt homologs, not the original CeMbio proteins.\n")
        f.write("  not_found entries may be covered by ESMFold or direct structure prediction.\n")
        f.write("  pLDDT values are per-model global estimates; per-residue confidence varies.\n")

    print(f"Summary note:    {OUT_NOTE}")
    print(f"Repo summary:    {OUT_SUMMARY}")
    print()
    print("=" * 54)
    print("AlphaFold fetch — progress report")
    print("=" * 54)
    print(f"  Total eligible:        {n_total:>7,}")
    print(f"  Resolved total:        {n_resolved:>7,}")
    print(f"    found:               {counts['found']:>7,}")
    print(f"    not_found:           {counts['not_found']:>7,}")
    print(f"    error:               {counts['error']:>7,}")
    print(f"    dry_run:             {counts['dry_run']:>7,}")
    print(f"  Still pending:         {n_pending:>7,}")


if __name__ == "__main__":
    main()
