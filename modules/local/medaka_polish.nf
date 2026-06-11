/*
 * MEDAKA_POLISH
 *
 * Medaka is a neural network polisher trained specifically on Oxford
 * Nanopore read data.  It corrects systematic errors that simple majority
 * voting cannot fix — most importantly homopolymer length errors.
 *
 * Why homopolymers matter for COI/Cytb:
 *   ONT pores struggle to count bases accurately in runs of the same
 *   nucleotide (e.g. AAAA vs AAAAA).  These errors are non-random —
 *   the pore consistently miscounts in the same direction for the same
 *   motif.  Majority vote does not help because the error appears in most
 *   reads.  Medaka's RNN was trained to recognize and correct these
 *   systematic pore-specific errors.
 *
 * Model choice:
 *   r1041_e82_400bps_sup_v5.0.0 → R10.4.1 flow cell + SUP basecalling
 *   If you used a different flow cell or basecaller, change medaka_model
 *   in nextflow.config.  Using the wrong model is worse than no polishing.
 *   Run: medaka tools list_models   to see available options.
 *
 * This process is optional — set use_medaka = false in nextflow.config
 * to skip it.  The samtools draft alone is usually sufficient for
 * species-level BLAST identification even without Medaka.
 */

process MEDAKA_POLISH {

    tag "${run_name}/${barcode}/host${host_num}"
    label 'process_high'

    input:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path(draft_fasta), path(reads_fasta)

    output:
    tuple val(run_name), val(barcode), val(species), val(host_num),
          path("${barcode}_host${host_num}_polished.fasta"),
          emit: consensus

    script:
    def label = "${barcode}_host${host_num}"
    """
    # Medaka requires FASTQ input (it uses the quality scores internally).
    # We have FASTA at this point, so seqtk adds dummy Q40 scores — Medaka
    # ignores the actual values and only uses them to confirm the file format.
    # -F '#' sets all quality scores to '#' which is Phred 2 (minimum valid).
    seqtk seq -F '#' ${reads_fasta} > reads_for_medaka.fastq

    # medaka_consensus flags:
    #   -i  : input reads (FASTQ)
    #   -d  : draft to polish (FASTA)
    #   -o  : output directory
    #   -t  : threads
    #   -m  : model (must match your flow cell + basecaller combination)
    #
    # medaka 2.x renamed the command from medaka_consensus to medaka consensus.
    # We try the old name first (works in 1.x and most 2.x installs), then the
    # new subcommand form, and if both fail we just carry on — the fallback below
    # copies the samtools draft, which is accurate enough for BLAST identification.
    mkdir -p medaka_out
    if command -v medaka_consensus &>/dev/null; then
        medaka_consensus \\
            -i reads_for_medaka.fastq \\
            -d ${draft_fasta} \\
            -o medaka_out \\
            -t ${params.threads_medaka} \\
            -m ${params.medaka_model} \\
            2>medaka.log || echo "  ${label}: medaka_consensus exited non-zero — will fall back to draft"
    elif command -v medaka &>/dev/null; then
        medaka consensus \\
            --model ${params.medaka_model} \\
            --threads ${params.threads_medaka} \\
            reads_for_medaka.fastq ${draft_fasta} medaka_out/consensus.fasta \\
            2>medaka.log || echo "  ${label}: medaka consensus exited non-zero — will fall back to draft"
    else
        echo "  ${label}: medaka not found — falling back to draft" >&2
    fi

    if [ -s medaka_out/consensus.fasta ]; then
        # Relabel the header so the sequence name matches our barcode+host scheme
        sed "s/^>.*/>${label}/" medaka_out/consensus.fasta \\
            > ${label}_polished.fasta
        echo "  ${label}: Medaka polishing complete"
    else
        # Medaka sometimes fails on very short or fragmented drafts.
        # Fall back to the samtools draft rather than stopping the pipeline.
        echo "  ${label}: Medaka produced no output — falling back to draft" >&2
        cp ${draft_fasta} ${label}_polished.fasta
    fi
    """
}
