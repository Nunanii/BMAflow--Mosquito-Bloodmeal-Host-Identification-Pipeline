/*
 * EXTRACT_SPECIES_READS
 *
 * Pulls out the subset of reads that mapped to a specific host species
 * from the competitive-mapping BAM, ready for species-specific remapping.
 *
 * Why we remap instead of just using the competitive-mapping alignments:
 *   The competitive BAM contains reads from ALL species aligned against
 *   ALL references.  A Bos taurus read that mapped to Bos_taurus_COI is
 *   in there alongside Homo sapiens reads mapped to Homo_sapiens_cytb.
 *   If we tried to call consensus from this BAM for one species, the
 *   pileup would be cluttered with off-target mappings and edge alignments
 *   from other species.  Extracting reads and remapping to a single
 *   species reference gives a much cleaner pileup and better consensus.
 *
 * "Best reference" selection:
 *   A species may have multiple references in the panel (e.g. Bos_taurus_COI
 *   and Bos_taurus_cytb).  We pick whichever attracted the most reads as the
 *   remapping target — that's the gene our amplification actually worked on.
 */

process EXTRACT_SPECIES_READS {

    tag "${run_name}/${barcode}/host${host_num}"
    label 'process_low'

    input:
    tuple val(run_name), val(barcode), val(species), val(read_count),
          val(bloodmeal_type), val(host_num),
          path(all_mapped_bam), path(all_mapped_bai),
          path(ref_fasta)

    output:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path("${barcode}_host${host_num}_reads.fastq"),
          path("${barcode}_host${host_num}_ref.fa"),
          emit: reads
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path("${barcode}_host${host_num}_reads.fasta"),
          emit: reads_fasta

    script:
    """
    # ── Find the best individual reference for this species ──────────────
    # idxstats columns: ref_name  ref_len  mapped_reads  unmapped_reads
    # We want the reference with the highest mapped count — that is the gene
    # our primers actually amplified for this host in this sample.
    best_ref=\$(samtools idxstats ${all_mapped_bam} | \\
        awk -v sp="${species}" '\$1 ~ sp && \$3 > 0 {print \$3, \$1}' | \\
        sort -rn | \\
        head -1 | \\
        awk '{print \$2}')

    if [ -z "\$best_ref" ]; then
        echo "ERROR: no mapped reference found for ${species} in this BAM" >&2
        exit 1
    fi
    echo "  ${barcode} host${host_num}: best reference = \$best_ref"

    # Extract just that one reference sequence from the curated FASTA
    samtools faidx ${ref_fasta} "\$best_ref" > ${barcode}_host${host_num}_ref.fa
    samtools faidx ${barcode}_host${host_num}_ref.fa

    # ── Extract reads mapped to any reference for this species ───────────
    # Build a space-separated list of all ref names for this species
    # (could be Bos_taurus_COI, Bos_taurus_COI_2, Bos_taurus_cytb, etc.)
    sp_refs=\$(samtools idxstats ${all_mapped_bam} | \\
        awk -v sp="${species}" '\$1 ~ sp && \$3 > 0 {print \$1}' | \\
        tr '\n' ' ')

    # samtools view -b extracts a subset BAM by region/reference names
    samtools view -b ${all_mapped_bam} \$sp_refs \\
        > species_reads.bam 2>/dev/null
    samtools index species_reads.bam

    # -F 4 excludes unmapped reads (SAM flag 4 = read unmapped)
    # We only want reads that actually aligned, not just reads assigned to
    # this reference in the header
    samtools fastq -F 4 species_reads.bam \\
        > ${barcode}_host${host_num}_reads.fastq

    # seqtk seq -a converts FASTQ → FASTA, needed by Medaka
    seqtk seq -a ${barcode}_host${host_num}_reads.fastq \\
        > ${barcode}_host${host_num}_reads.fasta

    n=\$(grep -c "^>" ${barcode}_host${host_num}_reads.fasta || echo 0)
    echo "  Extracted \$n reads for ${species} (host ${host_num})"

    # Hard stop if we do not have enough reads for a reliable consensus.
    # min_depth_consensus is the per-position depth threshold — we need
    # at least that many reads total to have any chance of meeting it.
    if [ "\$n" -lt "${params.min_depth_consensus}" ]; then
        echo "ERROR: only \$n reads for ${species} — minimum is ${params.min_depth_consensus}" >&2
        exit 1
    fi
    """
}
