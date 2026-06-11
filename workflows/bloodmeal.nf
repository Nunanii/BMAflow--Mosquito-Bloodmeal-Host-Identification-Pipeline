/*
 * Main bloodmeal workflow — wires all modules together.
 *
 * Channel flow:
 *   barcode dirs → concat → trim → filter → map → detect mixed
 *     → (per species) extract reads → remap → consensus → BLAST
 *     → assess confidence → summary
 */

nextflow.enable.dsl = 2

include { BUILD_REFERENCE        } from '../modules/local/build_reference'
include { CONCAT_FASTQ           } from '../modules/local/concat_fastq'
include { TRIM_ADAPTERS          } from '../modules/local/trim_adapters'
include { QUALITY_FILTER         } from '../modules/local/quality_filter'
include { COMPETITIVE_MAP        } from '../modules/local/competitive_map'
include { EXTRACT_SPECIES_READS  } from '../modules/local/extract_species_reads'
include { REMAP_SPECIES          } from '../modules/local/remap_species'
include { GENERATE_CONSENSUS     } from '../modules/local/generate_consensus'
include { MEDAKA_POLISH          } from '../modules/local/medaka_polish'
include { BLAST_REMOTE           } from '../modules/local/blast_remote'
include { WRITE_SUMMARY          } from '../modules/local/write_summary'

workflow BLOODMEAL_WORKFLOW {

    // ── Build / reuse the curated vertebrate reference ─────────────────────
    // We only need one reference for all runs — build it once and pass it
    // through as a value channel so every barcode can use it.
    BUILD_REFERENCE()
    ref_ch = BUILD_REFERENCE.out.fasta

    // ── Discover barcode directories across all requested runs ─────────────
    // Walks BASE_DIR/RUN_NAME/<minknow_session>/fastq_pass/barcodeNN/
    // and emits [run_name, barcode_id, barcode_dir] tuples.
    run_list = params.runs.tokenize(',')

    barcode_ch = Channel.fromList(run_list)
        .flatMap { run_name ->
            def run_path = file("${params.base_dir}/${run_name}")

            // MinKNOW names the session dir YYYYMMDD_HHMM_slot_flowcell_hash
            def session_dirs = run_path.listFiles()?.findAll {
                it.isDirectory() && it.name =~ /^\d{8}_/
            }?.sort()

            def input_dir = session_dirs ? session_dirs.first() : run_path
            def fastq_pass = file("${input_dir}/fastq_pass")

            if (!fastq_pass.exists()) {
                log.warn "fastq_pass not found in ${input_dir} — skipping ${run_name}"
                return []
            }

            fastq_pass.listFiles()
                ?.findAll { it.isDirectory() && it.name.startsWith('barcode') }
                ?.findAll { dir ->
                    // Skip tiny barcodes — likely empty or failed demux.
                    // directorySize() is not available on NIO paths, so we
                    // sum the sizes of the files directly inside the folder.
                    def size_bytes = dir.toFile().listFiles()
                                        ?.collect { it.length() }?.sum() ?: 0
                    def size_mb = size_bytes / (1024 * 1024)
                    size_mb >= params.threshold_mb.toInteger()
                }
                ?.collect { dir -> [run_name, dir.name, dir] }
                ?: []
        }

    // ── Step 1: Concatenate all FASTQ chunks per barcode ──────────────────
    CONCAT_FASTQ(barcode_ch)

    // ── Step 1b: Porechop adapter trimming ────────────────────────────────
    TRIM_ADAPTERS(CONCAT_FASTQ.out.fastq)

    // ── Step 2: Chopper quality + length filter ────────────────────────────
    QUALITY_FILTER(TRIM_ADAPTERS.out.fastq)

    // ── Step 3/4: Competitive mapping to full vertebrate reference panel ───
    // Combine each filtered FASTQ with the shared reference.
    map_input_ch = QUALITY_FILTER.out.fastq
        .combine(ref_ch)

    COMPETITIVE_MAP(map_input_ch)

    // ── Step 5: Decide mixed vs single, then fan out per detected species ──
    // aggregate_species.py writes one line per species that passes
    // the threshold (or the top species as fallback).  We flatMap so
    // a barcode with two hosts emits two items into the channel.
    species_ch = COMPETITIVE_MAP.out.hits
        .flatMap { run, barcode, bam, bai, hits_file ->
            def lines = hits_file.readLines()
                .findAll { it && !it.contains('NO_READS') }

            if (!lines) {
                log.warn "${barcode}: no reads mapped to any vertebrate reference"
                return []
            }

            // Parse species|reads|fraction
            def parsed = lines.collect { line ->
                def parts = line.split('\\|')
                [species: parts[0], reads: parts[1].toInteger(), frac: parts[2].toDouble()]
            }

            // Which species clear the threshold?
            def above = parsed.findAll {
                it.frac >= params.ref_mixed_threshold.toDouble() &&
                it.reads >= params.ref_mixed_min_reads.toInteger()
            }.take(params.max_clusters.toInteger())

            // If nothing clears it, just use the top-mapping species so we
            // still produce a result rather than an empty output.
            def to_process = above ?: [parsed.first()]

            def bloodmeal_type = to_process.size() >= 2 ? "MIXED" : "SINGLE"

            to_process.withIndex().collect { sp, idx ->
                [run, barcode, sp.species, sp.reads, bloodmeal_type, idx + 1, bam, bai]
            }
        }

    // ── Step 6: Extract reads that mapped to each species ─────────────────
    extract_input_ch = species_ch
        .combine(ref_ch)

    EXTRACT_SPECIES_READS(extract_input_ch)

    // ── Step 7: Remap each species' reads to its own reference ────────────
    // A second mapping against a species-specific reference gives a cleaner
    // alignment and better consensus accuracy than using the full panel.
    REMAP_SPECIES(EXTRACT_SPECIES_READS.out.reads)

    // ── Step 8: Build consensus (samtools majority vote) ──────────────────
    GENERATE_CONSENSUS(REMAP_SPECIES.out.bam)

    // ── Step 9 (optional): Medaka neural-network polishing ────────────────
    // Medaka is trained on ONT error profiles and does a much better job
    // on homopolymer errors than simple majority voting.
    if (params.use_medaka.toString() == 'true') {
        medaka_input_ch = GENERATE_CONSENSUS.out.consensus
            .join(EXTRACT_SPECIES_READS.out.reads_fasta, by: [0, 1, 2, 3])
        MEDAKA_POLISH(medaka_input_ch)
        final_consensus_ch = MEDAKA_POLISH.out.consensus
    } else {
        final_consensus_ch = GENERATE_CONSENSUS.out.consensus
    }

    // ── Step 10: Remote NCBI BLAST (Vertebrata-restricted) ────────────────
    BLAST_REMOTE(final_consensus_ch)

    // ── Step 11: Collect all hosts per barcode and write summary ──────────
    // Group BLAST results back by [run, barcode] so we emit one summary
    // row per barcode (with all hosts listed if mixed).
    summary_input_ch = BLAST_REMOTE.out.tsv
        .groupTuple(by: [0, 1])

    WRITE_SUMMARY(summary_input_ch)
}
