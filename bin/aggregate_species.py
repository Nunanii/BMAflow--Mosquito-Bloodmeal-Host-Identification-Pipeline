#!/usr/bin/env python3
"""
aggregate_species.py

Reads samtools idxstats output from stdin and collapses read counts
from individual reference sequences down to species level.

Why we need this:
  The curated reference FASTA contains multiple sequences per species —
  for example Bos_taurus_COI, Bos_taurus_COI_2, and Bos_taurus_cytb.
  idxstats reports one line per reference sequence.  We need to know
  how many reads mapped to Bos taurus TOTAL, not per-sequence, so that
  the mixed bloodmeal threshold applies at the species level.

Reference name format expected:
  Genus_species_GENE         e.g.  Bos_taurus_COI
  Genus_species_GENE_N       e.g.  Homo_sapiens_cytb_2
  Genus_species_GENE_long    e.g.  Turdus_migratorius_COI_long

Output (stdout, pipe-delimited, sorted by count descending):
  Species_name|read_count|fraction_of_total_mapped
"""

import re
import sys


def ref_to_species(ref_name: str) -> str:
    """
    Strip the gene and optional index suffix from a reference name.
    Bos_taurus_COI      → Bos_taurus
    Homo_sapiens_cytb_2 → Homo_sapiens
    """
    cleaned = re.sub(
        r'_(COI|cytb|COI_long|COI_short)(_\d+)?$',
        '',
        ref_name,
        flags=re.IGNORECASE,
    )
    return cleaned


def main():
    species_reads: dict[str, int] = {}
    total_mapped = 0

    for line in sys.stdin:
        parts = line.strip().split("\t")
        if len(parts) < 4:
            continue

        ref_name = parts[0]
        mapped   = int(parts[2])

        # The last line of idxstats is always "*" for unmapped reads — skip it
        if ref_name == "*" or mapped == 0:
            continue

        sp = ref_to_species(ref_name)
        species_reads[sp] = species_reads.get(sp, 0) + mapped
        total_mapped += mapped

    if total_mapped == 0:
        # Signal to the workflow that nothing mapped at all
        print("NO_READS|0|0")
        return

    # Sort by read count so the workflow can take the top entry as a simple head -1
    for sp, cnt in sorted(species_reads.items(),
                          key=lambda x: x[1], reverse=True):
        frac = cnt / total_mapped
        print(f"{sp}|{cnt}|{frac:.4f}")


if __name__ == "__main__":
    main()
