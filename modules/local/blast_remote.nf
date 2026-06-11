/*
 * BLAST_REMOTE
 *
 * BLASTs each consensus against NCBI nt restricted to Vertebrata using
 * the web API.  We use remote BLAST rather than a local database because:
 *   - nt is ~4 TB and updated monthly; keeping it current on HPC storage
 *     is a real overhead, and a stale database gives stale identifications
 *   - The pipeline is targeted at researchers without dedicated BLAST servers
 *   - Our amplicon targets vertebrate mtDNA, so the search space is small
 *     enough that remote latency is acceptable (typically 1–3 min per query)
 *
 * Entrez filter "Vertebrata[Organism]":
 *   This restricts results to vertebrate sequences before scoring begins.
 *   We will never see mosquito, bacterial, or viral hits — which would be
 *   a red flag anyway since our primers are vertebrate-specific.  It also
 *   speeds up the search because the database subset is much smaller.
 *
 * Rate limiting (maxForks):
 *   NCBI allows 10 requests/second with an API key, 3 without.
 *   blast_parallel (default 6) stays comfortably under that limit even
 *   accounting for the polling requests that run alongside submissions.
 *
 * run_blast.py handles submit → poll → parse and retries up to 3 times
 * on network errors, which happen occasionally with the public API.
 */

process BLAST_REMOTE {

    tag "${run_name}/${barcode}/host${host_num}"
    label 'process_long'

    // Hard limit on simultaneous BLAST submissions to avoid hitting NCBI rate limits
    maxForks params.blast_parallel.toInteger()

    input:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path(consensus_fasta)

    output:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path("${barcode}_host${host_num}_blast.tsv"),
          emit: tsv

    script:
    """
    run_blast.py \\
        --query    ${consensus_fasta} \\
        --out      ${barcode}_host${host_num}_blast.tsv \\
        --evalue   ${params.ncbi_remote_evalue} \\
        --perc-id  ${params.ncbi_remote_perc_ident} \\
        --max-hits ${params.ncbi_remote_max_targets} \\
        --entrez   "${params.ncbi_entrez_query}"
    """
}
