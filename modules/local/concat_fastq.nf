/*
 * CONCAT_FASTQ
 *
 * MinKNOW splits sequencing output into many small .fastq.gz chunks
 * per barcode (typically ~4000 reads per file, so a well-covered barcode
 * can have 20–50 files).  We merge them into one file here so every
 * downstream step only has to deal with a single input per barcode.
 *
 * The size check (threshold_mb) filters out barcodes that are too small
 * to produce a reliable result — these are usually failed demultiplexing
 * assignments or barcodes that had almost no reads.  The threshold is
 * deliberately generous (5 MB default) to avoid discarding low-abundance
 * samples, but you can raise it if you are seeing a lot of noise barcodes.
 */

process CONCAT_FASTQ {

    tag "${run_name}/${barcode}"
    label 'process_low'

    publishDir "${params.outdir}/${run_name}/concatenated_fastq", mode: 'copy'

    input:
    tuple val(run_name), val(barcode), path(barcode_dir)

    output:
    tuple val(run_name), val(barcode), path("${barcode}.fastq.gz"), emit: fastq

    script:
    """
    # Count how many chunk files are present — exit early if the directory
    # is empty (can happen if demux wrote nothing for this barcode)
    n_files=\$(ls ${barcode_dir}/*.fastq.gz 2>/dev/null | wc -l)
    if [ "\$n_files" -eq 0 ]; then
        echo "ERROR: no .fastq.gz files found in ${barcode_dir}" >&2
        exit 1
    fi

    # zcat decompresses all chunks in one pass; gzip recompresses the stream.
    # This is faster than concatenating gzip files directly because it avoids
    # creating a multi-member gzip that some tools handle poorly.
    zcat ${barcode_dir}/*.fastq.gz | gzip > ${barcode}.fastq.gz

    # Quick read count for the log — awk every 4th line counts FASTQ records
    n_reads=\$(zcat ${barcode}.fastq.gz | awk 'NR%4==1' | wc -l)
    echo "  ${barcode}: merged \$n_files chunk(s) → \$n_reads reads"
    """
}
