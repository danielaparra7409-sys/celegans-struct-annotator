"""Select unique SwissProt accessions for AlphaFold retrieval from proteome50 best hits."""
from pathlib import Path
import pandas as pd

BASE = Path("/mnt/c/Users/Daniela/OneDrive - Universidad Nacional de Colombia/Escritorio/Tareas/Trabajo C.elegans/CeMbio")
REPO = Path.home() / "code" / "celegans-struct-annotator"

# Input: prefer local copy; fall back to repo copy
local_input = BASE / "tables" / "proteome50_vs_swissprot_best_hits.tsv"
repo_input  = REPO / "docs" / "tables" / "proteome50_vs_swissprot_best_hits.tsv"
hits_file   = local_input if local_input.exists() else repo_input

# Outputs
out_full   = BASE / "tables" / "proteome50_swissprot_accessions_for_alphafold.tsv"
out_pilot  = BASE / "tables" / "proteome50_swissprot_accessions_for_alphafold_pilot1000.tsv"
out_note   = BASE / "notes"  / "proteome50_alphafold_accession_selection_summary.txt"
out_summary_repo = REPO / "docs" / "tables" / "proteome50_alphafold_accession_selection_summary.tsv"

PRIORITY_LABELS = ["strong_sequence_hit", "moderate_sequence_hit"]
PRIORITY_ORDER  = {label: i + 1 for i, label in enumerate(PRIORITY_LABELS)}

print(f"Reading: {hits_file}")
df = pd.read_csv(hits_file, sep="\t")
print(f"  Total best-hit rows loaded: {len(df):,}")

# Filter to actionable confidence levels only
eligible = df[df["confidence"].isin(PRIORITY_LABELS)].copy()
print(f"  Rows after filtering strong + moderate: {len(eligible):,}")
print(f"  Unique representatives (strong+moderate): {eligible['representative_canonical_id'].nunique():,}")

eligible["alphafold_lookup_priority"] = eligible["confidence"].map(PRIORITY_ORDER)

eligible = eligible.sort_values(
    ["alphafold_lookup_priority", "evalue", "bits", "pident", "alnlen"],
    ascending=[True, True, False, False, False],
)

# One row per SwissProt accession; keep the highest-priority hit
acc = eligible.drop_duplicates(subset=["swissprot_accession"], keep="first").copy()
print(f"  Unique SwissProt accessions eligible: {len(acc):,}")

acc["alphafold_status"]      = "pending"
acc["alphafold_cif_url"]     = ""
acc["alphafold_pdb_url"]     = ""
acc["alphafold_cif_path"]    = ""
acc["alphafold_pdb_path"]    = ""
acc["alphafold_lookup_note"] = ""

COLS_FIRST = [
    "swissprot_accession",
    "swissprot_entry",
    "confidence",
    "alphafold_lookup_priority",
    "representative_canonical_id",
    "representative_organism",
    "cluster_50_member_count",
    "cluster_50_contains_nls_candidate",
    "cluster_50_nls_sequence_count",
    "pident",
    "alnlen",
    "evalue",
    "bits",
    "sequence_length",
    "alphafold_status",
    "alphafold_cif_url",
    "alphafold_pdb_url",
    "alphafold_cif_path",
    "alphafold_pdb_path",
    "alphafold_lookup_note",
]
cols_present  = [c for c in COLS_FIRST if c in acc.columns]
cols_rest     = [c for c in acc.columns if c not in cols_present]
acc = acc[cols_present + cols_rest]

pilot = acc.head(1000).copy()

# Write outputs
acc.to_csv(out_full,  sep="\t", index=False)
pilot.to_csv(out_pilot, sep="\t", index=False)
print(f"\nWrote: {out_full}")
print(f"Wrote: {out_pilot}")

# Summary note (human-readable)
conf_counts = acc["confidence"].value_counts()
top20 = acc.head(20)

with out_note.open("w", encoding="utf-8") as f:
    f.write("Proteome 50 percent SwissProt accessions for AlphaFold lookup\n")
    f.write("=============================================================\n\n")

    f.write("Purpose\n")
    f.write("-------\n")
    f.write("Unique SwissProt accessions recovered from the proteome-wide 50% representative\n")
    f.write("search, filtered to strong and moderate confidence hits only, and prioritized\n")
    f.write("for AlphaFold DB retrieval.\n\n")

    f.write("Input\n")
    f.write("-----\n")
    f.write(f"  Source file:                       {hits_file}\n")
    f.write(f"  Total best-hit rows in input:      {len(df):,}\n")
    f.write(f"  Rows passing confidence filter:    {len(eligible):,}\n")
    f.write(f"  Unique representatives involved:   {eligible['representative_canonical_id'].nunique():,}\n\n")

    f.write("Selection\n")
    f.write("---------\n")
    f.write(f"  Unique SwissProt accessions eligible: {len(acc):,}\n")
    f.write(f"  Pilot subset (first 1000):            {len(pilot):,}\n\n")

    f.write("Confidence breakdown\n")
    f.write("--------------------\n")
    for label in PRIORITY_LABELS:
        n = conf_counts.get(label, 0)
        f.write(f"  {label:<30} {n:>6,}\n")
    f.write("\n")

    f.write("Sort order applied\n")
    f.write("------------------\n")
    f.write("  1. confidence (strong before moderate)\n")
    f.write("  2. evalue (ascending — lower is better)\n")
    f.write("  3. bits (descending — higher is better)\n")
    f.write("  4. pident (descending — higher is better)\n")
    f.write("  5. alnlen (descending — longer alignment preferred)\n\n")

    f.write("Deduplication\n")
    f.write("-------------\n")
    f.write("  One row per swissprot_accession; the best representative hit is kept.\n")
    f.write("  Multiple representatives sharing the same SwissProt accession are collapsed.\n\n")

    f.write("Top 20 accessions selected\n")
    f.write("--------------------------\n")
    preview_cols = ["swissprot_accession", "swissprot_entry", "confidence",
                    "representative_canonical_id", "pident", "evalue", "bits"]
    preview_cols = [c for c in preview_cols if c in top20.columns]
    for _, row in top20[preview_cols].iterrows():
        parts = [f"{c}: {row[c]}" for c in preview_cols]
        f.write("  " + " | ".join(parts) + "\n")
    f.write("\n")

    f.write("Output files\n")
    f.write("------------\n")
    f.write(f"  Full table:   {out_full}\n")
    f.write(f"  Pilot 1000:   {out_pilot}\n")
    f.write(f"  This note:    {out_note}\n")
    f.write(f"  Repo summary: {out_summary_repo}\n\n")

    f.write("Scientific caution\n")
    f.write("------------------\n")
    f.write("  SwissProt accessions here are homologs, NOT the original CeMbio proteins.\n")
    f.write("  Any AlphaFold structure retrieved is a homolog structure.\n")
    f.write("  Confidence labels are heuristic thresholds, not experimentally validated.\n")
    f.write("  Functional inference requires manual review beyond sequence similarity.\n\n")

    f.write("Next step\n")
    f.write("---------\n")
    f.write("  Run AlphaFold DB retrieval on the pilot 1000 accessions.\n")
    f.write("  Update alphafold_status, cif_url, pdb_url, cif_path, pdb_path columns.\n")
    f.write("  After pilot validation, proceed with the full eligible set.\n")

print(f"Wrote: {out_note}")

# TSV summary for repo (small, git-safe)
summary_rows = []
for label in PRIORITY_LABELS:
    n = conf_counts.get(label, 0)
    summary_rows.append({"category": label, "unique_swissprot_accessions": n})
summary_rows.append({"category": "total_eligible", "unique_swissprot_accessions": len(acc)})
summary_rows.append({"category": "pilot_1000", "unique_swissprot_accessions": len(pilot)})

summary_df = pd.DataFrame(summary_rows)
summary_df.to_csv(out_summary_repo, sep="\t", index=False)
print(f"Wrote: {out_summary_repo}")

# Stdout report
print()
print("=" * 62)
print("PROTEOME50 AlphaFold accession selection — RESULTS")
print("=" * 62)
print(f"Representatives with strong/moderate hit: {eligible['representative_canonical_id'].nunique():,}")
print(f"Unique SwissProt accessions eligible:     {len(acc):,}")
print(f"Pilot subset (first 1000):                {len(pilot):,}")
print()
print("Confidence breakdown:")
for label in PRIORITY_LABELS:
    print(f"  {label:<30} {conf_counts.get(label, 0):>6,}")
print()
print("Top 20 accessions selected:")
preview_cols = ["swissprot_accession", "swissprot_entry", "confidence",
                "representative_canonical_id", "pident", "evalue", "bits"]
preview_cols = [c for c in preview_cols if c in top20.columns]
print(top20[preview_cols].to_string(index=False))
print()
print("Files written:")
print(f"  {out_full}")
print(f"  {out_pilot}")
print(f"  {out_note}")
print(f"  {out_summary_repo}")
