/*
 * GENERATE_CONSENSUS
 *
 * Builds a draft consensus from the species-specific remapped BAM using
 * samtools consensus (majority vote at each position), then optionally
 * runs one round of iterative refinement.
 *
 * Medaka polishing (neural-network) is a separate process so it can be
 * skipped or run on different hardware without re-running this step.
 *
 * Two parameters control consensus quality:
 *   min_depth_consensus — positions with fewer reads than this are called
 *                          as N rather than a base.  Prevents calling bases
 *                          from a single read at the amplicon edges.
 *   call_fraction       — fraction of reads at a position that must agree
 *                          on the same base.  0.6 means we need 60 % agreement
 *                          to call a base; anything less ambiguous becomes N.
 *
 * Iterative refinement:
 *   After the draft is built, we remap the original reads back to it and
 *   call consensus again.  One round catches alignment-edge artefacts that
 *   the first consensus introduces — reads that were slightly mis-aligned
 *   against the curated reference will align more accurately against a
 *   sequence that is actually from their own species.
 */

process GENERATE_CONSENSUS {

    tag "${run_name}/${barcode}/host${host_num}"
    label 'process_medium'

    input:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path(bam), path(bai), path(ref_fa)

    output:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path("${barcode}_host${host_num}_consensus.fasta"),
          emit: consensus

    script:
    def label = "${barcode}_host${host_num}"
    """
    # ── Step 1: Draft consensus by majority vote ─────────────────────────
    # -f fasta          : output format
    # --min-depth       : skip positions with fewer reads than this (output N)
    # --call-fract      : minimum fraction needed to call a specific base
    samtools consensus -f fasta \\
        --min-depth ${params.min_depth_consensus} \\
        --call-fract ${params.call_fraction} \\
        -o draft.fasta \\
        ${bam} \\
        2>samtools_consensus.log

    if [ ! -s draft.fasta ]; then
        echo "ERROR: samtools consensus produced an empty file — coverage too low?" >&2
        exit 1
    fi

    # Remove N-runs from the draft before refinement.  Long N-stretches at
    # amplicon ends confuse minimap2 in the next step because it treats them
    # as unresolved sequence rather than gaps.
    awk '/^>/{print; next} {gsub(/N/, ""); print}' draft.fasta > draft_clean.fasta

    polished=draft_clean.fasta

    # ── Step 2: Iterative refinement ─────────────────────────────────────
    # Remap the species reads back to the draft and recall consensus once.
    # This is particularly useful for correcting the first and last ~20 bp
    # of the amplicon where alignment against the curated reference is messiest.
    if [ "${params.iterative_refinement}" = "true" ] && [ -s "\$polished" ]; then
        echo "  ${label}: running iterative refinement..."
        mkdir -p iter1
        cp "\$polished" iter1/ref.fa

        # Map reads to our own draft — alignments should be tighter now.
        # minimap2 reads FASTQ, not BAM, so we convert with samtools fastq first.
        samtools fastq ${bam} | \\
            minimap2 -ax map-ont -t ${params.threads_minimap} \\
                iter1/ref.fa - \\
                2>iter1/minimap.log | \\
            samtools sort -@ ${params.threads_minimap} -o iter1/aligned.bam
        samtools index iter1/aligned.bam

        samtools consensus -f fasta \\
            --min-depth ${params.min_depth_consensus} \\
            --call-fract ${params.call_fraction} \\
            -o iter1/refined.fasta \\
            iter1/aligned.bam \\
            2>iter1/samtools.log

        if [ -s iter1/refined.fasta ]; then
            polished=iter1/refined.fasta
            echo "  ${label}: refinement complete"
        else
            echo "  ${label}: refinement produced nothing — keeping draft"
        fi
    fi

    # ── Relabel and report ────────────────────────────────────────────────
    # Replace whatever header samtools wrote with our barcode + host label
    # so the BLAST query name is interpretable in the results table
    sed "s/^>.*/>${label}/" "\$polished" > ${label}_consensus.fasta

    # Quick stats: sequence length and N content
    stats=\$(grep -v "^>" ${label}_consensus.fasta | \\
        awk '{n += gsub(/N/, "N"); t += length(\$0)}
             END { printf "len=%d  Ns=%d  pct_N=%d%%", t, n,
                   (t > 0 ? int(n * 100 / t) : 100) }')
    echo "  ${label}: \$stats"
    """
}
