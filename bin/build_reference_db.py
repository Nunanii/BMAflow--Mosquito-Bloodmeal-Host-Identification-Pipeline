#!/usr/bin/env python3
"""
build_reference_db.py

Downloads COI + Cyt b sequences for representative vertebrate species
from NCBI Entrez and writes a multi-FASTA used for read mapping.

This reference is NOT used for host identification — BLAST against the
full nt database does that.  We just need something close enough to
align reads against so we can build a consensus.

Species chosen cover birds, mammals, and amphibians because those are
the main mosquito hosts documented in the literature (Townzen et al. 2008).
"""

import argparse
import json
import os
import time
import urllib.parse
import urllib.request

# ---------------------------------------------------------------------------
# Species list — broad enough that any common vertebrate host will find a
# reasonably close reference to map against.
# ---------------------------------------------------------------------------
SPECIES = [
    # Birds — mosquitoes preferentially feed on birds in many regions
    ("Turdus migratorius",     "COI",  3),
    ("Turdus migratorius",     "cytb", 3),
    ("Gallus gallus",          "COI",  3),
    ("Gallus gallus",          "cytb", 3),
    ("Passer domesticus",      "COI",  2),
    ("Passer domesticus",      "cytb", 2),
    ("Corvus brachyrhynchos",  "COI",  2),
    ("Corvus brachyrhynchos",  "cytb", 2),
    ("Columba livia",          "COI",  2),
    ("Columba livia",          "cytb", 2),
    # Mammals — humans and livestock are very common bloodmeal sources
    ("Homo sapiens",           "COI",  3),
    ("Homo sapiens",           "cytb", 3),
    ("Mus musculus",           "COI",  2),
    ("Mus musculus",           "cytb", 2),
    ("Bos taurus",             "COI",  2),
    ("Bos taurus",             "cytb", 2),
    ("Ovis aries",             "COI",  2),
    ("Ovis aries",             "cytb", 2),
    ("Equus caballus",         "COI",  2),
    ("Equus caballus",         "cytb", 2),
    ("Sus scrofa",             "COI",  2),
    ("Sus scrofa",             "cytb", 2),
    ("Canis lupus familiaris", "COI",  2),
    ("Procyon lotor",          "COI",  2),
    # Amphibians — less common but documented (Townzen et al. 2008)
    ("Pseudacris regilla",     "COI",  2),
    ("Pseudacris regilla",     "cytb", 2),
    ("Bufo bufo",              "COI",  2),
]


def build_params(base: dict) -> str:
    return urllib.parse.urlencode(base)


def search(organism: str, gene: str, max_results: int) -> list:
    # [All Fields] is the safest search field — [Gene] and [Title] both
    # trigger 400 errors on records where those field indexes are absent.
    # We drop the [SLEN] length filter; Chopper handles length filtering
    # downstream and including it in the Entrez query was causing 400s.
    gene_term = "cytochrome b" if gene.lower() == "cytb" \
                else "cytochrome oxidase subunit I"
    query = f'"{organism}"[Organism] AND "{gene_term}"[All Fields] AND mitochondrion[All Fields]'
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
           + build_params({"db": "nucleotide", "term": query,
                           "retmax": max_results, "retmode": "json"}))
    try:
        req = urllib.request.Request(
            url, headers={"User-Agent": "BloodmealPipeline/4.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            return (json.loads(r.read().decode())
                    .get("esearchresult", {})
                    .get("idlist", []))
    except Exception as e:
        print(f"  Search error {organism} {gene}: {e}")
        return []


def fetch(uid: str, label: str, out) -> bool:
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
           + build_params({"db": "nuccore", "id": uid,
                           "rettype": "fasta", "retmode": "text"}))
    try:
        req = urllib.request.Request(
            url, headers={"User-Agent": "BloodmealPipeline/4.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            seq = r.read().decode()
        if not seq.strip().startswith(">"):
            return False
        lines = seq.strip().split("\n")
        out.write(f">{label}\n" + "\n".join(lines[1:]) + "\n\n")
        return True
    except Exception as e:
        print(f"  Fetch error {label}: {e}")
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, help="Output FASTA path")
    args = ap.parse_args()

    print("  Downloading reference sequences from NCBI (anonymous access)...")

    seen = set()
    total = 0

    with open(args.out, "w") as out:
        for organism, gene, maxn in SPECIES:
            print(f"  Fetching: {organism} ({gene})...")
            uids = search(organism, gene, maxn)
            time.sleep(0.12)

            if not uids:
                print(f"    ⚠ No records found for {organism} {gene}")
                continue

            written = 0
            for i, uid in enumerate(uids):
                if uid in seen:
                    continue
                seen.add(uid)
                safe = organism.replace(" ", "_")
                label = f"{safe}_{gene}" if i == 0 else f"{safe}_{gene}_{i+1}"
                if fetch(uid, label, out):
                    written += 1
                    total += 1
                time.sleep(0.10)

            print(f"    ✓ {written} sequences written")

    print(f"\n  Total: {total} reference sequences → {args.out}")


if __name__ == "__main__":
    main()
