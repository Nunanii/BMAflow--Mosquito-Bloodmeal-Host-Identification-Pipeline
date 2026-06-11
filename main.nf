#!/usr/bin/env nextflow
/*
 * Mosquito Bloodmeal Host Identification Pipeline — v4.0
 *
 * Genes    : COI (cytochrome oxidase subunit I) + Cyt b (cytochrome b)
 * Method   : ONT long reads → Porechop → Chopper → minimap2 → consensus → remote BLAST
 * Threshold: >= 95 % identity for species-level ID (Townzen et al. 2008)
 *
 * Mixed bloodmeal detection works by mapping all reads competitively
 * to a curated vertebrate reference panel.  If two species each attract
 * >= 5 % of mapped reads, the sample is flagged as mixed and each
 * host gets its own consensus + BLAST result.
 *
 * Usage:
 *   nextflow run main.nf -profile slurm
 *   nextflow run main.nf --base_dir /path/to/BMA_ANALYSIS --runs "RUN1,RUN2"
 */

nextflow.enable.dsl = 2

include { BLOODMEAL_WORKFLOW } from './workflows/bloodmeal'

workflow {
    BLOODMEAL_WORKFLOW()
}
