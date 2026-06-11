/*
 * REMAP_SPECIES
 *
 * Remaps each species' extracted reads to its own single reference sequence.
 *
 * This is the second mapping step (the first was the competitive mapping
 * across all species).  By remapping to just one reference we get:
 *   1. A cleaner pileup — no off-target alignments from other species
 *   2. More accurate depth estimates per position
 *   3. Better edge alignment at the start and end of the amplicon
 *
 * The stats printed at the end (depth + map rate) are a quick sanity check.
 * Low map rate here (< 50 %) usually means the reference is too divergent —
 * the species is not well represented in our curated panel.  The BLAST step
 * will still run and can identify it; the consensus quality may just be lower.
 */

process REMAP_SPECIES {

    tag "${run_name}/${barcode}/host${host_num}"
    label 'process_high'

    input:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path(reads_fastq), path(ref_fa)

    output:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path("remapped.bam"), path("remapped.bam.bai"),
          path(ref_fa),
          emit: bam

    script:
    """
    # Same minimap2 settings as the competitive mapping step — map-ont preset,
    # multi-threaded, piped straight into samtools sort to avoid a SAM temp file
    minimap2 -ax map-ont -t ${params.threads_minimap} \\
        ${ref_fa} ${reads_fastq} \\
        2>minimap_remap.log | \\
        samtools sort -@ ${params.threads_minimap} -o remapped.bam
    samtools index remapped.bam

    # Mean depth across all covered positions (not the full reference length —
    # we only care about where our amplicon actually landed)
    depth=\$(samtools depth remapped.bam | \\
        awk '{s+=\$3; n++} END {printf "%.0f", (n>0 ? s/n : 0)}')

    # Parse the primary mapped percentage out of flagstat output.
    # flagstat reports: "N + 0 primary mapped (X%)" — we grab the X.
    maprate=\$(samtools flagstat remapped.bam | \\
        awk '/primary mapped/ {
            match(\$0, /\\(([0-9.]+)%/, a)
            print (RLENGTH > 0 ? a[1] : 0)
        }')

    echo "  ${barcode} host${host_num} (${species}): \${depth}x mean depth, \${maprate}% mapped"
    """
}
