#!/usr/bin/env python3
"""
summarize_runs.py

Collects per-barcode summary TSVs from all runs and merges them into
a single all_runs_summary.csv plus a separate mixed_bloodmeals.csv.
Called at the end of the pipeline after all barcodes have been processed.

Usage:
  summarize_runs.py --summaries run1/barcode01_summary.tsv ... --outdir reports/
"""

import argparse
import collections
import csv
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summaries", nargs="+", required=True,
                    help="Per-barcode summary TSV files")
    ap.add_argument("--outdir",    required=True,
                    help="Directory for combined output files")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    combined_rows = []
    mixed_rows    = []
    host_counts   = collections.Counter()

    for tsv_path in args.summaries:
        p = Path(tsv_path)
        if not p.exists():
            continue
        # Derive run name from path — parent dirs are run_name/reports/barcode.tsv
        run_name = p.parent.parent.name if p.parent.name == "reports" else "unknown"

        with open(p, newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                row["Run"] = run_name
                combined_rows.append(row)

                sp = row.get("Top_Species", "").strip('"')
                if sp and sp not in ("-", "", "BLAST_FAILED", "UNKNOWN"):
                    host_counts[sp] += 1

                if "MIXED" in row.get("Mixed_Bloodmeal", ""):
                    mixed_rows.append(row)

    if not combined_rows:
        print("No summary files found — nothing to merge", file=sys.stderr)
        sys.exit(0)

    # Write combined summary
    combined_out = outdir / "all_runs_summary.csv"
    fieldnames   = ["Run"] + [k for k in combined_rows[0] if k != "Run"]
    with open(combined_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(combined_rows)

    # Write mixed-only report
    mixed_out = outdir / "mixed_bloodmeals.csv"
    with open(mixed_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(mixed_rows)

    # Print summary stats to stdout
    total  = len(combined_rows)
    passed = sum(1 for r in combined_rows
                 if r.get("QC_Verdict", "").strip('"') == "PASS")
    warned = sum(1 for r in combined_rows
                 if r.get("QC_Verdict", "").strip('"') == "WARN")
    mixed  = len(mixed_rows)

    print(f"╔══════════════════════════════════════╗")
    print(f"║  BLOODMEAL IDENTIFICATION SUMMARY    ║")
    print(f"╠══════════════════════════════════════╣")
    print(f"║  Total samples processed : {total:<10}║")
    print(f"║  Passed QC (PASS)        : {passed:<10}║")
    print(f"║  Passed with warnings    : {warned:<10}║")
    print(f"║  Mixed bloodmeals        : {mixed:<10}║")
    print(f"╠══════════════════════════════════════╣")
    print(f"║  HOST SPECIES IDENTIFIED:            ║")
    for sp, n in host_counts.most_common(10):
        line = f"║  {n:3d}x  {sp}"
        print(f"{line:<42}║")
    print(f"╚══════════════════════════════════════╝")

    print(f"\nCombined summary : {combined_out}")
    print(f"Mixed bloodmeals : {mixed_out}")


if __name__ == "__main__":
    main()
