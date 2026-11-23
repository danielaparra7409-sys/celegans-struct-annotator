"""Fetch AlphaFold DB structures for proteome50 SwissProt accessions.

Resumable by per-accession directory; status tracked in a persistent log.
Structures are for SwissProt homologs — NOT the original CeMbio proteins.

Examples
--------
# Pilot: first 1000 accessions
python scripts/fetch_proteome50_alphafold.py \\
    --input "$BASE/tables/proteome50_swissprot_accessions_for_alphafold_pilot1000.tsv" \\
    --limit 1000

# Full run (no limit)
python scripts/fetch_proteome50_alphafold.py \\
    --input "$BASE/tables/proteome50_swissprot_accessions_for_alphafold.tsv"
"""
import argparse
import json
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Fixed paths (outputs always under BASE, same convention as all other scripts)
# ---------------------------------------------------------------------------
BASE = Path(
    "/mnt/c/Users/Daniela/OneDrive - Universidad Nacional de Colombia"
    "/Escritorio/Tareas/Trabajo C.elegans/CeMbio"
)
REPO = Path.home() / "code" / "celegans-struct-annotator"

STRUCT_ROOT  = BASE  / "structures" / "alphafold" / "proteome50"
LOG_FILE     = BASE  / "tables"     / "proteome50_alphafold_download_log.tsv"
NOTE_FILE    = BASE  / "notes"      / "proteome50_alphafold_fetch_summary.txt"
PROGRESS_FILE = REPO / "docs" / "tables" / "proteome50_alphafold_fetch_progress.tsv"

AF_API      = "https://alphafold.ebi.ac.uk/api/prediction"
USER_AGENT  = "celegans-struct-annotator/1.0 (research)"

LOG_COLS = ["accession", "status", "cif_path", "pdb_path", "timestamp", "error_msg"]
DONE_STATUSES = {"found", "already_done"}


# ---------------------------------------------------------------------------
# Network helpers (same logic as fetch_nls50_alphafold_pilot.py)
# ---------------------------------------------------------------------------

def _get(url: str, binary: bool = False, timeout: int = 30):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read() if binary else json.loads(resp.read())


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fetch_accession(acc: str, acc_dir: Path, delay: float) -> dict:
    """Query AlphaFold API and download .cif and .pdb into acc_dir."""
    api_data = _get(f"{AF_API}/{acc}")
    time.sleep(delay)

    if not api_data:
        return {"status": "not_found", "cif_path": "", "pdb_path": "",
                "error_msg": "empty API response"}

    entry   = api_data[0]
    cif_url = entry["cifUrl"]
    pdb_url = entry["pdbUrl"]

    # Use the filename from the URL so we never guess the version
    cif_name = cif_url.rstrip("/").split("/")[-1]
    pdb_name = pdb_url.rstrip("/").split("/")[-1]
    cif_path = acc_dir / cif_name
    pdb_path = acc_dir / pdb_name

    acc_dir.mkdir(parents=True, exist_ok=True)

    cif_path.write_bytes(_get(cif_url, binary=True))
    time.sleep(delay)
    pdb_path.write_bytes(_get(pdb_url, binary=True))
    time.sleep(delay)

    return {"status": "found", "cif_path": str(cif_path),
            "pdb_path": str(pdb_path), "error_msg": ""}


# ---------------------------------------------------------------------------
# Log helpers
# ---------------------------------------------------------------------------

def load_log(path: Path) -> dict:
    """Return {accession: row_dict} keeping the last row per accession."""
    if not path.exists():
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    df = df.drop_duplicates(subset=["accession"], keep="last")
    return df.set_index("accession").to_dict(orient="index")


def append_log_row(path: Path, row: dict) -> None:
    """Append one row to the log file (create with header if needed)."""
    write_header = not path.exists()
    with path.open("a", encoding="utf-8") as f:
        if write_header:
            f.write("\t".join(LOG_COLS) + "\n")
        f.write("\t".join(str(row.get(c, "")) for c in LOG_COLS) + "\n")


def deduplicate_log(path: Path) -> None:
    """Rewrite log keeping only the last row per accession (call after each batch)."""
    if not path.exists():
        return
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    df = df.drop_duplicates(subset=["accession"], keep="last")
    df.to_csv(path, sep="\t", index=False)


# ---------------------------------------------------------------------------
# Progress file (repo-safe, one row per run)
# ---------------------------------------------------------------------------

PROG_COLS = [
    "run_date", "input_file", "attempted",
    "found", "not_found", "error", "already_done",
    "total_cif", "total_pdb",
]

def append_progress(row: dict) -> None:
    write_header = not PROGRESS_FILE.exists()
    with PROGRESS_FILE.open("a", encoding="utf-8") as f:
        if write_header:
            f.write("\t".join(PROG_COLS) + "\n")
        f.write("\t".join(str(row.get(c, "")) for c in PROG_COLS) + "\n")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input",      required=True,
                        help="TSV file with swissprot_accession column.")
    parser.add_argument("--limit",      type=int, default=None,
                        help="Download at most N accessions this run (default: all).")
    parser.add_argument("--batch-size", type=int, default=100,
                        help="Deduplicate log every N accessions (default: 100).")
    parser.add_argument("--delay",      type=float, default=1.0,
                        help="Seconds between HTTP requests (default: 1.0).")
    args = parser.parse_args()

    # --- Sanity checks -------------------------------------------------------
    if not BASE.exists():
        sys.exit(f"ERROR: BASE directory not found:\n  {BASE}\n"
                 "Check that OneDrive is mounted and the path is correct.")

    input_path = Path(args.input)
    if not input_path.exists():
        sys.exit(f"ERROR: input file not found:\n  {input_path}")

    STRUCT_ROOT.mkdir(parents=True, exist_ok=True)

    # --- Load accession list -------------------------------------------------
    acc_df = pd.read_csv(input_path, sep="\t", dtype=str).fillna("")
    accessions = acc_df["swissprot_accession"].tolist()

    if args.limit:
        accessions = accessions[: args.limit]

    n_total = len(accessions)

    # --- Load existing log ---------------------------------------------------
    log = load_log(LOG_FILE)
    print(f"Input file:  {input_path.name}")
    print(f"Accessions:  {n_total:,}")
    print(f"Log entries: {len(log):,}")
    print(f"Structures:  {STRUCT_ROOT}")
    print()

    # --- Counters ------------------------------------------------------------
    cnt = {"found": 0, "not_found": 0, "error": 0, "already_done": 0}
    batch_n = 0

    for idx, acc in enumerate(accessions, 1):
        label = f"[{idx:04d}/{n_total:04d}] {acc}"
        acc_dir = STRUCT_ROOT / acc

        # --- Resume: filesystem check first ----------------------------------
        existing_cif = list(acc_dir.glob("*.cif"))
        existing_pdb = list(acc_dir.glob("*.pdb"))
        if existing_cif and existing_pdb:
            status = "already_done"
            cif_p  = str(existing_cif[0])
            pdb_p  = str(existing_pdb[0])
            print(f"  {label} → already_done (skip)")
            cnt["already_done"] += 1
            # Update log only if not already marked done
            if log.get(acc, {}).get("status") not in DONE_STATUSES:
                row = {"accession": acc, "status": status,
                       "cif_path": cif_p, "pdb_path": pdb_p,
                       "timestamp": _now(), "error_msg": ""}
                append_log_row(LOG_FILE, row)
                log[acc] = row
            batch_n += 1
            if batch_n % args.batch_size == 0:
                deduplicate_log(LOG_FILE)
            continue

        # --- Resume: log check -----------------------------------------------
        if log.get(acc, {}).get("status") in DONE_STATUSES:
            print(f"  {label} → already_done (log, skip)")
            cnt["already_done"] += 1
            batch_n += 1
            if batch_n % args.batch_size == 0:
                deduplicate_log(LOG_FILE)
            continue

        # --- Fetch -----------------------------------------------------------
        try:
            result = fetch_accession(acc, acc_dir, args.delay)
            status = result["status"]
            cif_p  = result["cif_path"]
            pdb_p  = result["pdb_path"]
            err    = result.get("error_msg", "")

            if status == "found":
                cif_name = Path(cif_p).name if cif_p else ""
                pdb_name = Path(pdb_p).name if pdb_p else ""
                print(f"  {label} → found  ({cif_name} + {pdb_name})")
            else:
                print(f"  {label} → not_found")

            cnt[status] = cnt.get(status, 0) + 1

        except urllib.error.HTTPError as e:
            if e.code == 404:
                status, err = "not_found", "HTTP 404"
                print(f"  {label} → not_found")
            else:
                status, err = "error", f"HTTP {e.code}: {e.reason}"
                print(f"  {label} → error: HTTP {e.code}")
            cif_p, pdb_p = "", ""
            cnt[status] = cnt.get(status, 0) + 1

        except Exception as e:
            status = "error"
            err    = str(e)[:200]
            cif_p, pdb_p = "", ""
            print(f"  {label} → error: {err}")
            cnt["error"] = cnt.get("error", 0) + 1

        row = {"accession": acc, "status": status,
               "cif_path": cif_p, "pdb_path": pdb_p,
               "timestamp": _now(), "error_msg": err}
        append_log_row(LOG_FILE, row)
        log[acc] = row

        batch_n += 1
        if batch_n % args.batch_size == 0:
            deduplicate_log(LOG_FILE)

    # Final log dedup
    deduplicate_log(LOG_FILE)

    # --- Counts from filesystem ----------------------------------------------
    total_cif = sum(1 for _ in STRUCT_ROOT.rglob("*.cif"))
    total_pdb = sum(1 for _ in STRUCT_ROOT.rglob("*.pdb"))

    attempted = cnt["found"] + cnt["not_found"] + cnt["error"]

    # --- Summary note (local) ------------------------------------------------
    NOTE_FILE.parent.mkdir(parents=True, exist_ok=True)
    with NOTE_FILE.open("w", encoding="utf-8") as f:
        f.write("Proteome 50 percent AlphaFold DB fetch summary\n")
        f.write("==============================================\n\n")

        f.write("Run parameters\n")
        f.write("--------------\n")
        f.write(f"  Input file:   {input_path}\n")
        f.write(f"  Limit:        {args.limit if args.limit else 'all'}\n")
        f.write(f"  Batch size:   {args.batch_size}\n")
        f.write(f"  Delay (s):    {args.delay}\n\n")

        f.write("Results\n")
        f.write("-------\n")
        f.write(f"  Attempted:    {attempted:>6,}\n")
        f.write(f"  Found:        {cnt['found']:>6,}\n")
        f.write(f"  Not found:    {cnt['not_found']:>6,}\n")
        f.write(f"  Error:        {cnt['error']:>6,}\n")
        f.write(f"  Already done: {cnt['already_done']:>6,}\n")
        f.write(f"  CIF files:    {total_cif:>6,}\n")
        f.write(f"  PDB files:    {total_pdb:>6,}\n\n")

        f.write("Files\n")
        f.write("-----\n")
        f.write(f"  Structures:  {STRUCT_ROOT}\n")
        f.write(f"  Log:         {LOG_FILE}\n")
        f.write(f"  This note:   {NOTE_FILE}\n")
        f.write(f"  Progress:    {PROGRESS_FILE}\n\n")

        f.write("Scientific caution\n")
        f.write("------------------\n")
        f.write("  Structures are for SwissProt homologs of CeMbio proteins.\n")
        f.write("  They are NOT structures of the original CeMbio proteins.\n")
        f.write("  Functional inference requires manual review.\n")

    # --- Progress row (repo) -------------------------------------------------
    append_progress({
        "run_date":    _now(),
        "input_file":  input_path.name,
        "attempted":   attempted,
        "found":       cnt["found"],
        "not_found":   cnt["not_found"],
        "error":       cnt["error"],
        "already_done": cnt["already_done"],
        "total_cif":   total_cif,
        "total_pdb":   total_pdb,
    })

    # --- Console summary -----------------------------------------------------
    print()
    print("=" * 48)
    print(f"  Attempted:    {attempted:>6,}")
    print(f"  Found:        {cnt['found']:>6,}")
    print(f"  Not found:    {cnt['not_found']:>6,}")
    print(f"  Already done: {cnt['already_done']:>6,}")
    print(f"  Errors:       {cnt['error']:>6,}")
    print(f"  CIF files:    {total_cif:>6,}")
    print(f"  PDB files:    {total_pdb:>6,}")
    print(f"  Log saved to: {LOG_FILE}")
    print("=" * 48)


if __name__ == "__main__":
    main()
