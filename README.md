# BMAflow — Mosquito Bloodmeal Host Identification Pipeline

BMAflow is a Nextflow DSL2 pipeline for identifying vertebrate hosts from mosquito bloodmeal samples sequenced on Oxford Nanopore (ONT) platforms. It targets two mitochondrial marker genes ( COI and Cyt b ), processes raw FASTQ output through adapter trimming, quality filtering, and competitive reference mapping, then BLASTs a polished consensus against NCBI nt (Vertebrata-restricted) to assign host identity. Mixed bloodmeals (mosquitos that fed on more than one host) are also detected and each host is identified independently. Identification confidence follows the thresholds of Townzen et al. (2008): ≥ 95 % identity for species-level, 90–94 % for genus-level.

---

## Contents

1. [Quick-Start Guide](#quick-start-guide)
2. [Requirements](#requirements)
3. [Run the Pipeline](#run-the-pipeline)
4. [Run Parameters](#run-parameters)
5. [Input Structure](#input-structure)
6. [Output Files](#output-files)
7. [Example Output](#example-output)
8. [Authors and Acknowledgements](#authors-and-acknowledgements)

---

## Quick-Start Guide

```bash
# 1. Clone
git clone https://github.com/Nunanii/BMAflow--Mosquito-Bloodmeal-Host-Identification-Pipeline.git
cd BMAflow--Mosquito-Bloodmeal-Host-Identification-Pipeline

# 2. Install all required dependencies
conda create -n bmaflow -c bioconda -c conda-forge \
    minimap2 samtools porechop chopper seqtk python=3.11
conda activate bmaflow

# Optional — neural-network polishing for better homopolymer accuracy
pip install medaka

# 3. Drop your sequencing run folder(s) into input_folder/
#    bmaflow/
#    └── input_folder/
#        └── MY_RUN_20260428/

# 4. Open run_pipeline.sh and set RUNS to your folder name
#    RUNS="MY_RUN_20260428"

# 5. Run
chmod +x run_pipeline.sh
./run_pipeline.sh
```

> **No local BLAST database needed.** BMAflow uses the remote NCBI BLAST API — no setup required.

> **Auto-resume.** If the pipeline is interrupted, just re-run `./run_pipeline.sh` — it detects the previous run and picks up where it left off. To force a clean restart: `./run_pipeline.sh --fresh`

[(↑)](#contents)

---

## Requirements

| Tool | Version | Required | Purpose |
|---|---|---|---|
| [Nextflow](https://www.nextflow.io/) | ≥ 23.04 | Yes | Pipeline executor |
| [minimap2](https://github.com/lh3/minimap2) | ≥ 2.24 | Yes | Read mapping |
| [samtools](https://www.htslib.org/) | **≥ 1.15** | Yes | BAM handling + consensus |
| [Porechop](https://github.com/rrwick/Porechop) | ≥ 0.2.4 | Yes | Adapter trimming |
| [Chopper](https://github.com/wdecoster/chopper) | ≥ 0.5.0 | Yes | Quality/length filter |
| [seqtk](https://github.com/lh3/seqtk) | ≥ 1.3 | **Yes** | FASTQ ↔ FASTA conversion (mixed bloodmeal extraction) |
| Python | ≥ 3.9 | Yes | Bundled helper scripts |
| [Medaka](https://github.com/nanoporetech/medaka) | ≥ 1.8 | No | Neural-network polishing — improves accuracy, not required |

> **All tools except Medaka are required.** The pipeline will fail mid-run with `command not found` if any are missing — install them all upfront with the conda command below.

> **samtools ≥ 1.15 is required** — `samtools consensus` was introduced in that version.

### Install with conda (recommended)

```bash
conda create -n bmaflow -c bioconda -c conda-forge \
    minimap2 samtools porechop chopper seqtk python=3.11
conda activate bmaflow

# Optional
pip install medaka
```

[(↑)](#contents)

---

## Run the Pipeline

### Option 1 — `run_pipeline.sh` (recommended)

Copy your run folder(s) into `input_folder/`, then open `run_pipeline.sh` and edit the one variable at the top:

```bash
RUNS="MY_RUN_20260428"

# Multiple runs: comma-separated
RUNS="MY_RUN_20260428,MY_RUN_20260429"
```

Then:

```bash
./run_pipeline.sh
```

### Option 2 — Nextflow directly

```bash
nextflow run main.nf \
    -profile standard \
    --base_dir /path/to/bmaflow/input_folder \
    --runs "MY_RUN_20260428"
```

### Execution profiles

| Profile | Use when |
|---|---|
| `standard` | Single workstation / local run |
| `slurm` | HPC with SLURM scheduler |
| `conda` | Resolve dependencies via conda automatically |

[(↑)](#contents)

---

## Run Parameters

### The only variable you need to change

| Parameter | Where | Description |
|---|---|---|
| `RUNS` | `run_pipeline.sh` | Names of the folders you placed inside `input_folder/` |

### All parameters

| Parameter | Default | Description |
|---|---|---|
| `--outdir` | `results/` | Results destination |
| `--threshold_mb` | `5` | Skip barcodes smaller than this (MB) |
| `--min_quality` | `10` | Chopper minimum Phred score |
| `--min_length` | `200` | Minimum read length (bp) |
| `--max_length` | `800` | Maximum read length (bp) |
| `--use_medaka` | `true` | Enable Medaka polishing |
| `--medaka_model` | `r1041_e82_400bps_sup_v5.0.0` | Medaka model — match to your flow cell |
| `--min_depth_consensus` | `20` | Min read depth to call a base |
| `--call_fraction` | `0.6` | Fraction of reads needed to call a base |
| `--ref_mixed_threshold` | `0.05` | Min fraction of mapped reads to count a species as a host |
| `--ref_mixed_min_reads` | `50` | Min raw reads per host species |
| `--max_clusters` | `3` | Max hosts reported per barcode |
| `--ncbi_remote_evalue` | `1e-30` | BLAST e-value cutoff |
| `--ncbi_remote_max_targets` | `10` | BLAST hits to retrieve |
| `--blast_parallel` | `6` | Max simultaneous BLAST jobs |
| `--min_id_species` | `95` | Min % identity for species-level ID |
| `--min_id_genus` | `90` | Min % identity for genus-level ID |

[(↑)](#contents)

---

## Input Structure

Place your run folders directly inside `input_folder/`. BMAflow reads MinKNOW output as-is — no reorganisation needed.

```
bmaflow/
├── input_folder/                            ← put your runs here
│   └── MY_RUN_20260428/
│       └── 20260428_1058_X3_FBA62124_b2e9/ ← MinKNOW session dir (auto-detected)
│           └── fastq_pass/
│               ├── barcode01/
│               │   └── *.fastq.gz
│               ├── barcode02/
│               └── ...
├── results/                                 ← created automatically
├── run_pipeline.sh
└── main.nf
```

[(↑)](#contents)

---

## Output Files

```
results/
├── MY_RUN_20260428/
│   ├── concatenated_fastq/
│   │   └── barcode01_all.fastq.gz
│   ├── trimmed_fastq/
│   │   └── barcode01_trimmed.fastq.gz
│   ├── filtered_fastq/
│   │   └── barcode01_filtered.fastq.gz
│   ├── mapped/
│   │   └── barcode01/
│   │       └── species_hits.txt           ← species distribution from competitive mapping
│   └── reports/
│       ├── barcode01_summary.tsv
│       └── barcode01_summary.csv
└── pipeline_info/
    ├── report.html                         ← Nextflow execution report
    └── timeline.html                       ← per-process timing
```

### Summary table columns

| Column | Description |
|---|---|
| `Barcode` | Barcode ID |
| `N_Hosts` | Number of hosts detected |
| `Mixed_Bloodmeal` | YES / NO |
| `Top_Species` | Top BLAST hit title |
| `Top_Identity_Pct` | % identity of top hit |
| `Top_Accession` | GenBank accession |
| `Confidence` | `HIGH_CONFIDENCE` · `AMBIGUOUS_CHECK_GEOGRAPHY` · `GENUS_LEVEL_ONLY` · `BELOW_THRESHOLD` |
| `All_Hosts` | All detected hosts with identity % (semicolon-separated for mixed samples) |
| `QC_Verdict` | `PASS` · `WARN` · `FAIL` |
| `QC_Reasons` | Reason for non-PASS verdict |

[(↑)](#contents)

---

## Example Output

The `input_folder/LUC_detected_mixed_feeding/` directory included with this repository is a real test dataset. Running the pipeline on it produces the following result for barcode67:

| Barcode | Mixed_Bloodmeal | Host 1 | Host 2 | Confidence |
|---|---|---|---|---|
| barcode67 | YES | *Capra hircus* (goat) — 99.0 % | *Homo sapiens* — 99.0 % | HIGH_CONFIDENCE |

This demonstrates BMAflow correctly identifying a two-host mixed bloodmeal at species level.

[(↑)](#contents)

---

## Authors and Acknowledgements

**Pipeline:** *(Genomics and Bioinformatic Lab, West African Centre for Cell Biology of Infectious Pathogens (WACCBIP), University of Ghana)*

**Tools used:** Nextflow · minimap2 · samtools · Porechop · Chopper · seqtk · Medaka

[(↑)](#contents)
