/*
 * WRITE_SUMMARY
 *
 * Collects all BLAST results for a barcode (one TSV per host if mixed),
 * applies the Townzen et al. 2008 identity thresholds, runs the QC gate,
 * and writes a per-barcode summary row in both TSV and CSV format.
 *
 * Confidence tiers (Townzen et al. Med Vet Entomol 2008):
 *   >= 95 % identity  →  species-level ID possible
 *   90–94 %           →  genus-level only, cannot resolve to species
 *   < 90 %            →  below threshold — host probably absent from GenBank
 *
 * Within the >= 95 % tier, we further distinguish:
 *   HIGH_CONFIDENCE          — one species clearly wins (gap >= 2 % to next hit)
 *   AMBIGUOUS_CHECK_GEOGRAPHY — two DIFFERENT species within 2 % of each other
 *                               (needs geographic range check to resolve)
 *
 * Note: multiple hits from the SAME species (e.g. many Homo sapiens
 * haplotypes at 99 %) → HIGH_CONFIDENCE, not AMBIGUOUS.  This was the
 * key fix in v3.0.  mtDNA has many named haplotypes in GenBank and it is
 * completely normal for the top 3–4 hits to all be the same species.
 *
 * assess_confidence.py handles both the threshold logic and the QC gate.
 */

process WRITE_SUMMARY {

    tag "${run_name}/${barcode}"
    label 'process_low'

    publishDir "${params.outdir}/${run_name}/reports", mode: 'copy'

    input:
    // blast_tsvs is a list because a mixed barcode produces one TSV per host
    tuple val(run_name), val(barcode),
          val(species_list), val(host_nums),
          path(blast_tsvs)

    output:
    path "${barcode}_summary.tsv", emit: tsv
    path "${barcode}_summary.csv", emit: csv

    script:
    """
    # assess_confidence.py accepts multiple --blast files and produces one
    # summary row with all hosts listed in the All_Hosts column (semicolon-separated).
    # It also applies the QC gate and writes the verdict (PASS / WARN / FAIL).
    assess_confidence.py \\
        --barcode     "${barcode}" \\
        --blast       ${blast_tsvs} \\
        --min-id-sp   ${params.min_id_species} \\
        --min-id-ge   ${params.min_id_genus} \\
        --gap         ${params.borderline_gap} \\
        --min-depth   ${params.qc_min_depth} \\
        --min-maprate ${params.qc_min_map_rate} \\
        --out-tsv     ${barcode}_summary.tsv \\
        --out-csv     ${barcode}_summary.csv
    """
}
