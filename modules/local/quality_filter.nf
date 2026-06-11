/*
 * QUALITY_FILTER
 *
 * Chopper filters reads by quality score and length in a single pass.
 *
 * Quality threshold (Q10):
 *   Q10 means 90 % per-base accuracy, which sounds low but is normal
 *   for ONT reads.  We are not relying on individual read accuracy —
 *   the consensus step will average errors away across 50–200+ reads
 *   at each position.  Raising this threshold much higher (Q15+) throws
 *   away too many reads without meaningfully improving the consensus.
 *
 * Length window (200–800 bp):
 *   Set to cover all three amplicons without being too generous:
 *     COI_short  ~324 bp   (Folmer short fragment)
 *     Cyt b      ~457 bp
 *     COI_long   ~663 bp   (Folmer long fragment)
 *   Reads shorter than 200 bp are likely degraded fragments.
 *   Reads longer than 800 bp are almost certainly chimeras or
 *   molecules that escaped the size selection during library prep.
 */

process QUALITY_FILTER {

    tag "${run_name}/${barcode}"
    label 'process_low'

    publishDir "${params.outdir}/${run_name}/filtered_fastq", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(trimmed_fastq)

    output:
    tuple val(run_name), val(barcode), path("${barcode}_filtered.fastq.gz"), emit: fastq

    script:
    """
    # Count input reads so we can report what fraction survived
    trim_n=\$(zcat ${trimmed_fastq} | awk 'NR%4==1' | wc -l)

    # zcat → chopper → gzip avoids writing an intermediate uncompressed file.
    # chopper reads from stdin when no -i flag is given, which is what we want.
    # 2>/dev/null suppresses chopper's per-read progress noise in the log.
    zcat ${trimmed_fastq} | \\
        chopper \\
            --quality ${params.min_quality} \\
            --minlength ${params.min_length} \\
            --maxlength ${params.max_length} \\
        2>/dev/null | \\
        gzip > ${barcode}_filtered.fastq.gz

    filt_n=\$(zcat ${barcode}_filtered.fastq.gz | awk 'NR%4==1' | wc -l)

    # Integer percentage — fine for logging, no need for bc here
    pct=0
    [ "\$trim_n" -gt 0 ] && pct=\$(( filt_n * 100 / trim_n ))

    echo "  ${barcode}: \$trim_n → \$filt_n reads retained (\$pct%)"
    """
}
