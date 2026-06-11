/*
 * BUILD_REFERENCE
 *
 * Downloads COI + Cyt b sequences for representative vertebrate species
 * from NCBI and builds the curated FASTA used for competitive mapping.
 *
 * WHY THIS EXISTS:
 *   ONT reads are noisy (~95–99 % accuracy per read).  Before BLASTing,
 *   we need a polished consensus built from many reads.  To build that
 *   consensus we must first align the reads to a reference so we can call
 *   a majority base at each position.
 *
 *   The reference does NOT determine the host identity — BLAST against the
 *   full NCBI nt does that.  We just need a vertebrate COI/Cytb sequence
 *   close enough to our target host that reads align correctly.
 *
 *   Species in the panel cover the main mosquito host groups (birds,
 *   mammals, amphibians) so that reads from any common host will find
 *   a close-enough reference to map against.
 *
 * storeDir means Nextflow will re-use the downloaded files across runs
 * rather than re-downloading every time.  If the FASTA already exists
 * and is indexed, this process is skipped entirely.
 */

process BUILD_REFERENCE {

    label 'process_low'

    // storeDir persists the output outside the work directory so it
    // survives between pipeline runs.  Saves time and NCBI API calls.
    storeDir "${params.curated_db_dir}"

    output:
    path "vertebrate_coi_cytb_curated.fa",      emit: fasta
    path "vertebrate_coi_cytb_curated.fa.fai",  emit: fai

    script:
    """
    # build_reference_db.py fetches sequences from NCBI Entrez and writes
    # a multi-FASTA.  Reference names follow the pattern:
    #   Genus_species_GENE  or  Genus_species_GENE_N
    # e.g.  Bos_taurus_COI,  Homo_sapiens_cytb_2
    # This naming scheme is relied on by aggregate_species.py downstream.
    build_reference_db.py \\
        --out vertebrate_coi_cytb_curated.fa

    # samtools faidx builds the .fai index so we can quickly extract
    # individual species sequences with samtools faidx <fa> <name>
    samtools faidx vertebrate_coi_cytb_curated.fa

    n=\$(grep -c "^>" vertebrate_coi_cytb_curated.fa)
    echo "  Reference DB ready: \$n sequences"
    """
}
