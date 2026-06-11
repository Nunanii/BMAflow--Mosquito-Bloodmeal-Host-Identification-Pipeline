/*
 * TRIM_ADAPTERS
 *
 * Porechop detects and removes ONT sequencing adapters from each read.
 * Adapter contamination is common in ONT libraries and will cause reads
 * to map poorly or not at all — particularly near read ends where the
 * adapter is most likely to be present.
 *
 * --discard_middle is important here: it removes chimeric reads where
 * an adapter ended up in the middle of a sequence.  This happens when
 * two DNA fragments ligate together during library prep with an adapter
 * in between.  For amplicon data like COI/Cytb, a chimeric read spanning
 * two different amplicon copies would produce a nonsense consensus — better
 * to discard it than carry the error forward.
 *
 * Parallelism: Nextflow submits one job per barcode, so all barcodes run
 * simultaneously on the cluster.  There is no need for manual xargs -P here.
 */

process TRIM_ADAPTERS {

    tag "${run_name}/${barcode}"
    label 'process_medium'

    publishDir "${params.outdir}/${run_name}/trimmed_fastq", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(fastq)

    output:
    tuple val(run_name), val(barcode), path("${barcode}_trimmed.fastq.gz"), emit: fastq

    script:
    """
    porechop \\
        -i ${fastq} \\
        -o ${barcode}_trimmed.fastq.gz \\
        --threads ${params.threads_porechop} \\
        --discard_middle \\
        2>${barcode}_porechop.log

    n_reads=\$(zcat ${barcode}_trimmed.fastq.gz | awk 'NR%4==1' | wc -l)
    echo "  ${barcode}: \$n_reads reads after adapter trimming"
    """
}
