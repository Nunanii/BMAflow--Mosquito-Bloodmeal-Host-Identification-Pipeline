/*
 * COMPETITIVE_MAP
 *
 * Maps all reads simultaneously to the full curated vertebrate reference panel.
 * "Competitive" means every species is in the same FASTA — a Bos taurus read
 * has to beat every other species' reference to land on Bos taurus.  Even in
 * conserved regions like COI, the ~15–20 % sequence divergence between cattle
 * and humans is enough for minimap2's Smith-Waterman scoring to separate them.
 *
 * This is exactly why we dropped Kraken2 (v3.0): k-mer matching collapses
 * shared k-mers to the LCA regardless of how well a read actually aligns.
 * minimap2 alignment scoring does not have that problem.
 *
 * After mapping, samtools idxstats gives us read counts per reference sequence.
 * aggregate_species.py strips the gene suffix from reference names
 * (e.g. Bos_taurus_COI → Bos_taurus) and sums counts across all references
 * for that species, writing one line per species to species_hits.txt.
 *
 * species_hits.txt format (pipe-delimited, sorted by count descending):
 *   Species_name|read_count|fraction_of_total_mapped
 */

process COMPETITIVE_MAP {

    tag "${run_name}/${barcode}"
    label 'process_high'

    // Only publish the species hits table — the BAM stays in the work dir
    // and gets passed forward through the channel, not copied to outdir.
    publishDir "${params.outdir}/${run_name}/mapped/${barcode}", mode: 'copy',
               saveAs: { fn -> fn.endsWith('.txt') ? fn : null }

    input:
    tuple val(run_name), val(barcode), path(filtered_fastq), path(ref_fasta)

    output:
    tuple val(run_name), val(barcode),
          path("all_mapped.bam"), path("all_mapped.bam.bai"),
          path("species_hits.txt"),
          emit: hits

    script:
    """
    # ── Competitive mapping ───────────────────────────────────────────────
    # -a         : output SAM (piped straight to samtools sort)
    # -x map-ont : preset for Oxford Nanopore reads — sets scoring params
    #              appropriate for the ~5–15 % error rate of ONT reads
    # -t         : threads
    # The pipe avoids writing an intermediate SAM to disk
    minimap2 -ax map-ont -t ${params.threads_minimap} \\
        ${ref_fasta} ${filtered_fastq} \\
        2>minimap_all.log | \\
        samtools sort -@ ${params.threads_minimap} -o all_mapped.bam
    samtools index all_mapped.bam

    # ── Count reads per species ───────────────────────────────────────────
    # idxstats columns: ref_name, ref_length, mapped_reads, unmapped_reads
    # aggregate_species.py reads from stdin, strips _COI/_cytb suffixes,
    # sums counts per species, and prints Species|count|fraction to stdout.
    samtools idxstats all_mapped.bam | \\
        aggregate_species.py > species_hits.txt

    # Quick log so you can see the distribution without opening the file
    echo "  ${barcode}: species distribution:"
    while IFS='|' read -r sp cnt frac; do
        pct=\$(awk -v f="\$frac" 'BEGIN {printf "%.1f", f * 100}')
        echo "    \$sp: \$cnt reads (\${pct}%)"
    done < species_hits.txt
    """
}
