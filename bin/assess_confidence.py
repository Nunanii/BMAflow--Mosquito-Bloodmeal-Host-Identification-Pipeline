#!/usr/bin/env python3
"""
assess_confidence.py

Applies the Townzen et al. (2008) identification thresholds to BLAST
results and writes a per-barcode summary row.

Identity thresholds (Med Vet Entomol 22:386-393):
  >= 95 %  →  species-level identification is reliable
  90–94 %  →  genus-level only, cannot resolve to species
  < 90 %   →  not reliable — host is probably not represented in GenBank

Within the >= 95 % tier, HIGH_CONFIDENCE requires either:
  a) The top hit is >= 2 % ahead of the second hit (clear winner), OR
  b) The top two hits are from the SAME species (multiple haplotypes)

AMBIGUOUS_CHECK_GEOGRAPHY applies only when two GENUINELY DIFFERENT
species have nearly identical scores.  This needs resolving by checking
whether both species occur in the sampling region.

The "same species multiple isolates" fix was introduced in v3.0 because
many entries in GenBank (especially Homo sapiens, Bos taurus, and common
birds) have hundreds of named haplotypes.  Getting Homo_sapiens_isolate_XYZ
as the top 5 hits all at 99 % should be HIGH_CONFIDENCE, not AMBIGUOUS.
"""

import argparse
import csv
import re
import sys
from pathlib import Path


def extract_species(title: str) -> str:
    """
    Pull out 'Genus species' from a GenBank title string.
    e.g. 'Homo sapiens isolate HSQ186...'  →  'Homo sapiens'
         'Bos taurus mitochondrion...'     →  'Bos taurus'
    """
    # GenBank titles always start with Genus (capital) + species (lowercase)
    m = re.match(r"([A-Z][a-z]+)\s+([a-z]+)", title.strip())
    if m:
        return f"{m.group(1)} {m.group(2)}"
    # Fallback: just take the first word
    parts = title.strip().split()
    return parts[0] if parts else "Unknown"


def assess_confidence(top_id: float, sec_id: float,
                      top_title: str, sec_title: str,
                      min_id_species: int, min_id_genus: int,
                      borderline_gap: int) -> str:
    """
    Return confidence tier based on identity and hit diversity.
    """
    if top_id == 0:
        return "NO_HIT"

    gap    = top_id - sec_id
    top_sp = extract_species(top_title)
    sec_sp = extract_species(sec_title) if sec_title.strip() else ""

    if top_id >= min_id_species:
        # Above the 95 % species threshold — now check how clear the ID is
        if gap >= borderline_gap:
            # Top hit is clearly better than second — straightforward ID
            return "HIGH_CONFIDENCE"
        # Top two hits are very close — are they actually the same species?
        if sec_sp and top_sp.lower() == sec_sp.lower():
            # Same species, different isolates/haplotypes — totally normal for
            # mtDNA which has many named variants in GenBank.  Still HIGH_CONFIDENCE.
            return "HIGH_CONFIDENCE"
        # Two genuinely different species at similar identity — need geographic
        # range information to resolve which one is likely correct.
        return "AMBIGUOUS_CHECK_GEOGRAPHY"

    if top_id >= min_id_genus:
        # 90–94 %: matches the genus but not reliably the species
        return "GENUS_LEVEL_ONLY"

    # Below 90 %: the match is too weak to trust — host is probably not in GenBank
    return "BELOW_THRESHOLD"


def parse_blast_tsv(path: Path) -> dict:
    """Parse a BLAST TSV written by run_blast.py and return top + second hit."""
    result = {
        "top_acc":   "-",   "top_id":   0.0,
        "top_eval":  "-",   "top_title": "",
        "sec_id":    0.0,   "sec_title": "",
    }
    if not path.exists() or path.stat().st_size == 0:
        return result

    rows = path.read_text().strip().splitlines()
    if not rows:
        return result

    def parse_row(line: str) -> dict:
        parts = line.split("\t")
        return {
            "acc":   parts[1] if len(parts) > 1 else "-",
            "id":    float(parts[2]) if len(parts) > 2 else 0.0,
            "eval":  parts[6] if len(parts) > 6 else "-",
            "title": parts[8] if len(parts) > 8 else "",
        }

    r1 = parse_row(rows[0])
    result.update({"top_acc": r1["acc"], "top_id": r1["id"],
                   "top_eval": r1["eval"], "top_title": r1["title"]})

    if len(rows) > 1:
        r2 = parse_row(rows[1])
        result.update({"sec_id": r2["id"], "sec_title": r2["title"]})

    return result


def evaluate_qc(top_id: float, consensus_ok: bool,
                min_depth: int, min_id_species: int) -> tuple[str, str]:
    """
    Simple QC gate.  Returns (verdict, reason_string).

    We do not have depth/maprate here (those live in BAM stats that the
    GENERATE_CONSENSUS process already logged).  We assess what we can
    from the BLAST result itself.
    """
    fails = []
    warns = []

    if not consensus_ok:
        fails.append("no_consensus")

    # If we have a hit but it's below 95 %, flag it as a warning rather
    # than a failure — the sample may genuinely be from a rare/unsequenced
    # species that is not well-represented in GenBank
    if 0 < top_id < min_id_species:
        warns.append(f"below_95pct_{top_id:.1f}pct")

    if fails:
        return "FAIL", ",".join(fails)
    if warns:
        return "WARN", ",".join(warns)
    return "PASS", "none"


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--barcode",      required=True)
    ap.add_argument("--blast",        nargs="+", required=True,
                    help="BLAST TSV files, one per host (space-separated)")
    ap.add_argument("--min-id-sp",   type=int, default=95,
                    help="Minimum identity for species-level ID (Townzen 2008)")
    ap.add_argument("--min-id-ge",   type=int, default=90,
                    help="Minimum identity for genus-level ID")
    ap.add_argument("--gap",         type=int, default=2,
                    help="Top-vs-2nd gap below which we check for ambiguity")
    ap.add_argument("--min-depth",   type=int, default=20)
    ap.add_argument("--min-maprate", type=int, default=50)
    ap.add_argument("--out-tsv",     required=True)
    ap.add_argument("--out-csv",     required=True)
    args = ap.parse_args()

    host_results = []

    for i, bf in enumerate([Path(f) for f in args.blast]):
        hit = parse_blast_tsv(bf)
        conf = assess_confidence(
            hit["top_id"], hit["sec_id"],
            hit["top_title"], hit["sec_title"],
            args.min_id_sp, args.min_id_ge, args.gap,
        )
        host_results.append({
            "host_num":   i + 1,
            "top_title":  hit["top_title"],
            "top_id":     hit["top_id"],
            "top_acc":    hit["top_acc"],
            "confidence": conf,
        })

    n_hosts  = len(host_results)
    is_mixed = "YES" if n_hosts > 1 else "NO"

    # Combined host string for the All_Hosts column
    # e.g.  Homo sapiens (99.0%) [HIGH_CONFIDENCE]; Bos taurus (97.5%) [HIGH_CONFIDENCE]
    all_hosts = ";".join(
        f"{h['top_title']} ({h['top_id']}%) [{h['confidence']}]"
        for h in host_results
    )

    best = max(host_results, key=lambda h: h["top_id"]) if host_results \
           else {"top_title": "-", "top_id": 0.0,
                 "top_acc": "-", "confidence": "NA"}

    consensus_ok = n_hosts > 0 and best["top_id"] > 0
    verdict, reasons = evaluate_qc(
        top_id=best["top_id"],
        consensus_ok=consensus_ok,
        min_depth=args.min_depth,
        min_id_species=args.min_id_sp,
    )

    header = ["Barcode", "N_Hosts", "Mixed_Bloodmeal",
              "Top_Species", "Top_Identity_Pct", "Top_Accession",
              "Confidence", "All_Hosts", "QC_Verdict", "QC_Reasons"]
    row    = [args.barcode, n_hosts, is_mixed,
              best["top_title"], best["top_id"], best["top_acc"],
              best["confidence"], all_hosts, verdict, reasons]

    with open(args.out_tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerow(row)

    with open(args.out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerow(row)

    # Print to stderr so it shows up in the Nextflow log
    print(f"  {args.barcode}: {n_hosts} host(s) — {verdict} ({reasons})",
          file=sys.stderr)
    for h in host_results:
        print(f"    Host {h['host_num']}: {h['top_title']} "
              f"({h['top_id']}%) [{h['confidence']}]",
              file=sys.stderr)


if __name__ == "__main__":
    main()
