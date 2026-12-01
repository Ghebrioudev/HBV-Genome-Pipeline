# HBV Genome Pipeline — Projet « Enquête sur une maladie »

A fully automated, reproducible bioinformatics pipeline that downloads public *Hepatitis B virus* (HBV) nucleotide genomes from NCBI Virus, filters and validates them, aligns them to the official reference genome **NC_003977.2**, detects nucleotide mutations, and calculates the empirical frequency of each mutation across all analysed sequences.

A single unified command, `./run.sh`, executes the entire pipeline from raw data acquisition to statistical tables, graphical figures, an interactive HTML dashboard, and a timestamped results archive.

| Project Attribute | Description |
|---|---|
| **Disease** | Hepatitis B (chronic HBV infection) |
| **Research question** | Which nucleotide positions of the HBV genome are most frequently mutated, relative to the reference genome NC_003977.2, among the HBV sequences publicly available in NCBI Virus? |
| **Dataset** | NCBI Datasets *virus genome* package, taxon 10404 (*Hepadnaviridae*), ≈ 406 MB uncompressed (142,288 records) — see [SOURCES.md](SOURCES.md) |
| **Pattern (motif)** | A *mutation* is defined as a definitive nucleotide difference from the reference NC_003977.2 at a 1-based reference position: `position:REF>ALT` (single nucleotide substitution, insertion, or deletion). A *recurrent mutation* is one shared across many analysed viral sequences; its frequency is defined as `n_sequences / denominator`. |
| **Deliverable report** | [rapport.pdf](rapport.pdf) (4 pages maximum) — source in [report/rapport.md](report/rapport.md) |
| **Repository link** | [LIEN_GIT.txt](LIEN_GIT.txt) |

---

## 1. Quick Start (Clean Ubuntu / Linux Machine)

To run the complete pipeline on a clean Ubuntu/Debian installation (including WSL2):

```bash
# 1. Install system dependencies (Python >= 3.11 with venv, MAFFT aligner, core utilities)
sudo apt update
sudo apt install -y python3 python3-venv mafft coreutils gawk tar gzip

# 2. Clone or extract the repository, then enter the directory
cd HBV-Genome-Pipeline

# 3. Configure executable permissions on all shell scripts
chmod +x run.sh download.sh scripts/*.sh tests/*.sh data-collection/download.sh data-collection/scripts/*.sh data-collection/tests/*.sh

# 4. Set up the isolated Python virtual environment (.venv)
bash scripts/setup_env.sh

# 5. Run the entire end-to-end pipeline
./run.sh
```

`run.sh` automatically detects and uses `.venv/bin/python`; there is no need to manually activate the virtual environment. Re-running `./run.sh` at any time (even after an interruption via `Ctrl-C` or `kill`) works cleanly and deterministically without requiring manual cleanup.

---

## 2. Permissions & File Modes

Proper permission management is essential for pipeline security, automated testing, and execution in Unix/Linux environments.

### 2.1. Script Permission Classification

The scripts in this project are strictly divided into three functional categories:

| Category | Files | Required Mode | Rationale |
|---|---|---|---|
| **Primary Executable Scripts** | `run.sh`<br>`download.sh`<br>`data-collection/download.sh`<br>`data-collection/scripts/validate_dataset.sh`<br>`scripts/setup_env.sh`<br>`scripts/install_cron.sh`<br>`scripts/shell_analysis.sh`<br>`scripts/build_report.sh`<br>`scripts/make_submission.sh`<br>`tests/run_tests.sh`<br>`tests/run_integration_test.sh`<br>`data-collection/tests/run_tests.sh` | `chmod +x`<br>(Octal `0755` / Git `100755`) | **Direct Execution**: These scripts are intended to be executed directly from the terminal or invoked by cron (`./run.sh`, `./download.sh`). Automated test suites (e.g., `test_shell_scripts.py`) verify the presence of the execution bit (`st_mode & 0o111`). |
| **Sourced Library Scripts** | `scripts/lib.sh` | Read-only / Read-write<br>(Octal `0644` / Git `100644`) | **Sourced Only**: `lib.sh` defines reusable Bash functions (`log`, `die`, `require_file`, `run_stage`, etc.). It contains a guard (`_HBV_LIB_LOADED`) and is sourced via `source "$SCRIPTS_DIR/lib.sh"` by `run.sh` and helper scripts. It must never be executed standalone. |
| **Interpreted Python Scripts** | `preprocess.py`<br>`analyze_mutations.py`<br>`statistics.py`<br>`report/make_dashboard.py`<br>`data-collection/src/*.py` | Read-only / Read-write<br>(Octal `0644` / Git `100644`) | **Explicit Interpreter Call**: While these scripts contain standard shebang lines (`#!/usr/bin/env python3`), `run.sh` and `setup_env.sh` invoke them explicitly via the isolated interpreter (`"$PYTHON" "$BASE_DIR/script.py"`). Executable bits are not required. |

### 2.2. How to Configure Permissions with `chmod`

On Ubuntu/Linux, set execution permissions on all required scripts using either of the following commands:

```bash
# Specific list of all executable scripts:
chmod +x run.sh download.sh \
         data-collection/download.sh \
         data-collection/scripts/validate_dataset.sh \
         data-collection/tests/run_tests.sh \
         scripts/setup_env.sh \
         scripts/install_cron.sh \
         scripts/shell_analysis.sh \
         scripts/build_report.sh \
         scripts/make_submission.sh \
         tests/run_tests.sh \
         tests/run_integration_test.sh

# Or recursively set executable permissions on all shell scripts:
find . -name "*.sh" -exec chmod +x {} +
```

### 2.3. Git Executable Modes (`100755` vs `100644`)

Git tracks POSIX executable permissions internally as file modes:
- `100755`: Executable script.
- `100644`: Standard non-executable file.

If a script is committed to Git with mode `100644`, cloning or checking out the repository on a fresh Linux or WSL2 machine produces non-executable files, causing unit tests like `test_scripts_are_executable` to fail.

To ensure Git tracks the correct executable mode on Linux or Windows:

```bash
# Register executable mode in the Git index
git update-index --chmod=+x run.sh download.sh
git update-index --chmod=+x data-collection/download.sh data-collection/scripts/validate_dataset.sh data-collection/tests/run_tests.sh
git update-index --chmod=+x scripts/setup_env.sh scripts/install_cron.sh scripts/shell_analysis.sh scripts/build_report.sh scripts/make_submission.sh
git update-index --chmod=+x tests/run_tests.sh tests/run_integration_test.sh

# Verify tracked modes in Git
git ls-files -s | grep '\.sh$'
```

### 2.4. Raw Data Read-Only Protection

To ensure data integrity and fulfill the system administration criteria:
- Once Stage 1 completes downloading and verifying the raw NCBI data package, Stage 2 in `run.sh` invokes `set_readonly "$RAW_DIR"` (`chmod -R a-w data-collection/data/raw/`).
- This protects raw files (`genomic.fna`, `data_report.jsonl`, `ncbi_dataset.zip`) from accidental modification, deletion, or tampering.
- When a refresh is forced (`./run.sh -f`), `run.sh` temporarily restores owner write permissions (`chmod -R u+w`) before downloading, then re-applies read-only protection.

---

## 3. Environment & Dependencies

### System Requirements
- **Operating System:** Ubuntu 22.04 LTS, Ubuntu 24.04 LTS, Debian 12, or Ubuntu under WSL2.
- **Python:** Python 3.11, 3.12, 3.13, or 3.14 (tested up to Python 3.14.4).
- **MAFFT:** Version >= 7.487 (tested with v7.505 and v7.525).
- **Disk Space:** Approximately 2.0 GB free (raw dataset ≈ 406 MB, cleaned dataset ≈ 213 MB, full mutation table ≈ 800 MB, figures and logs ≈ 50 MB).

### Option A: Standard Setup with Python Virtualenv (Recommended)

Run the included environment setup script:

```bash
bash scripts/setup_env.sh
```

This script:
1. Verifies that Python >= 3.11 is installed.
2. Creates an isolated virtual environment at `.venv/`.
3. Installs pinned dependencies from `requirements.txt` (`pandas==3.1.1`, `matplotlib==3.11.2`).
4. Checks for required system binaries (`mafft`, `sha256sum`, `md5sum`, `tar`, `gzip`, `awk`, `sed`, `grep`, `cut`, `sort`, `uniq`, `join`).

### Option B: Conda / Mamba Environment

If you prefer using Conda or Mamba, an `environment.yml` specification is provided:

```bash
# Create and activate conda environment
conda env create -f environment.yml
conda activate hbv-pipeline

# Run pipeline directly with the active environment
./run.sh
```

---

## 4. Pipeline Execution & Command-Line Options

The complete pipeline is launched through `run.sh`:

```text
./run.sh [-h] [-s] [-c] [-f] [-n] [-t TAXON] [-j THREADS] [-k TOP] [-m N]
```

### Available Options (Handled via `getopts`)

| Flag | Long Option | Description |
|---|---|---|
| `-h` | `--help` | Display usage help and exit code documentation. |
| `-s` | `--skip-download` | Skip the NCBI download stage and reuse existing data in `data-collection/data/`. Integrity checksums are still verified. |
| `-c` | `--clean` | Wipe all previously generated results in `results/` before starting. |
| `-f` | `--force` | Force a fresh download from NCBI even if valid local files exist. |
| `-n` | — | Do not create the dated tar results archive at the end of the run. |
| `-t TAXON` | — | NCBI taxonomy ID to download (default: `10404`, *Hepadnaviridae*). |
| `-j THREADS` | — | Number of MAFFT alignment threads per batch (default: `1`). |
| `-k TOP` | — | Number of top mutations to plot and cross-check in shell (default: `20`). |
| `-m N` | — | Keep only `N` retained sequences (evenly spaced across the validated records; the reference `NC_003977.2` is always kept) for a fast demo/presentation run. Default: keep all sequences. |

### Environment Variables

- `PYTHON`: Override the Python interpreter path (default: `.venv/bin/python` if present, otherwise `python3`).
- `NCBI_API_KEY`: Optional NCBI API key to increase NCBI REST rate limits from 3 req/s to 10 req/s.

### Exit Codes

| Code | Meaning | Example Trigger |
|---|---|---|
| `0` | Success | Pipeline ran to completion. |
| `1` | Stage failure | A child process or script exited with an unhandled error. |
| `2` | Bad command-line usage | Unknown option or invalid argument passed to `run.sh`. |
| `3` | Missing required file | Required script or input dataset is missing. |
| `4` | Missing dependency | Python < 3.11, missing `pandas`, missing `mafft`, etc. |
| `5` | Checksum mismatch | SHA-256 or MD5 integrity verification failed (tampered data). |
| `130` | Interrupted | User pressed `Ctrl-C` (SIGINT); cleanup trap executed. |
| `143` | Terminated | Process received SIGTERM; cleanup trap executed. |

---

## 5. Pipeline Stages Architecture

The pipeline consists of 10 sequential stages orchestrated by `run.sh`:

```mermaid
flowchart TD
    S1["1. Download NCBI Dataset<br/>(download.sh / ncbi_client.py)"] --> S2["2. Verify Checksums & Lock Raw Data<br/>(MD5 / SHA-256 / chmod a-w)"]
    S2 --> S3["3. Shell Profile of Sequences<br/>(shell_analysis.sh -m sequences)"]
    S3 --> S4["4. Preprocess & Validate HBV Records<br/>(preprocess.py)"]
    S4 --> S5["5. MAFFT Alignment & Mutation Calling<br/>(analyze_mutations.py)"]
    S5 --> S6["6. Statistical Tables & Figures<br/>(statistics.py)"]
    S6 --> S7["7. Shell Cross-Check of Top Mutations<br/>(shell_analysis.sh -m mutations)"]
    S7 --> S8["8. Build HTML Dashboard<br/>(report/make_dashboard.py)"]
    S8 --> S9["9. Calculate Results Checksums<br/>(results/checksums.sha256)"]
    S9 --> S10["10. Create Dated Results Archive<br/>(archives/hbv_results_*.tar.gz)"]
```

### Detailed Breakdown of the 10 Stages

1. **Stage 1 — Download NCBI Dataset (`data-collection/download.sh`)**:
   Downloads the *Hepadnaviridae* (taxon 10404) genome package from NCBI Virus via the NCBI Datasets v2 REST API. Validates ZIP integrity and extracts `genomic.fna` and `data_report.jsonl`.
2. **Stage 2 — Dataset Integrity & Read-Only Locking**:
   Verifies NCBI's internal `md5sum.txt` with `md5sum -c` and the project's SHA-256 manifest with `sha256sum -c`. Raw files are protected with `chmod -R a-w`.
3. **Stage 3 — Shell Sequence Profiling (`scripts/shell_analysis.sh -m sequences`)**:
   Executes POSIX pipe chains (`grep`, `awk`, `cut`, `sort`, `uniq`, `tr`) to profile sequence lengths, base compositions, and duplicate accessions directly from the FASTA stream.
4. **Stage 4 — Preprocessing & Taxonomy Validation (`preprocess.py`)**:
   Filters records for *Hepatitis B virus* (taxid 10407), validates sequence lengths and IUPAC characters, audits duplicate accessions and identical sequences, and produces `data/processed/hbv_sequences.fasta` and `data/processed/hbv_metadata.csv`.
5. **Stage 5 — Sequence Alignment & Mutation Calling (`analyze_mutations.py`)**:
   Extracts the RefSeq reference genome `NC_003977.2` (3,182 nt). Performs batch alignment using MAFFT (`--6merpair --addfragments`) and calls nucleotide substitutions, insertions, and deletions. Emits `results/mutations.csv` and `results/mutation_analysis_skipped.csv`.
6. **Stage 6 — Statistics & Graphical Figures (`statistics.py`)**:
   Streams `mutations.csv` in chunks (250,000 rows/chunk) to compute exact mutation frequencies without exhausting RAM. Generates summary CSVs, JSON records, and publication figures (`top_mutations.png`, `mutations_along_genome.png`, `mutation_types.png`).
7. **Stage 7 — Shell Cross-Check (`scripts/shell_analysis.sh -m mutations`)**:
   Recounts the top 20 definitive mutations using an independent 8-command shell pipe (`tail | cut | grep | awk | sort | uniq | sort | awk`) and compares results against Python's `summary.csv` (`crosscheck_top_mutations.tsv`).
8. **Stage 8 — Interactive HTML Dashboard (`report/make_dashboard.py`)**:
   Compiles figures, summaries, and cleaning reports into a standalone HTML report (`report/dashboard.html`).
9. **Stage 9 — Results Checksum Manifest**:
   Computes SHA-256 digests for all 24 result files into `results/checksums.sha256` and verifies them with `sha256sum -c`.
10. **Stage 10 — Dated Results Archive**:
    Creates a dated `.tar.gz` archive in `archives/` containing the complete results and dashboard.

---

## 6. Genotype Analysis & Metadata Requirements

### 6.1. Biological Context: HBV Genotypes and Single Reference
* *Hepatitis B virus* is classified into at least 9 distinct genotypes (**A** through **I**) and a putative genotype **J**, displaying greater than 8% nucleotide sequence divergence.
* The standard NCBI RefSeq reference genome, **`NC_003977.2`**, belongs to genotype **D** (serotype *ayw*).
* Consequently, aligning diverse sequences against a single reference means that frequent differences observed in the global population represent a mixture of **genotype-defining polymorphic markers** and **within-host mutations**.

### 6.2. Genotype Metadata: Available Fields and Safe Extraction
- The NCBI Datasets Virus report does not provide a standardized, curated `genotype` column.
- The downloaded metadata can nevertheless contain explicit genotype annotations in `organism_name`, `isolate`, and `lineage` (for example, `Hepatitis B virus genotype D` or `SubgenotypeD1`).
- `statistics.py` now checks curated genotype columns (`genotype`, `Genotype`, `hbv_genotype`) and these three descriptive fields. It extracts only explicit genotype/subgenotype statements; it does not infer a genotype from taxonomy alone.
- Subgenotypes are grouped under their parent genotype (for example, D1 under D). If metadata fields or duplicate rows give conflicting explicit genotypes for one accession, that accession is excluded from genotype stratification and a warning is logged.
- Records without an explicit, unambiguous genotype remain unassigned. Therefore, genotype comparison represents only the labelled subset and must not be interpreted as representative of all downloaded HBV sequences.

### 6.3. Metadata Fields Used for Genotype Stratification

| Field | Example | Handling |
|---|---|---|
| `genotype`, `Genotype`, `hbv_genotype` | `A` | Accepted as a curated assignment. |
| `organism_name` | `Hepatitis B virus genotype D` | Explicit genotype extracted. |
| `isolate` | `H427/NIB SubgenotypeD1` | Parent genotype D extracted. |
| `lineage` | `...; hepatitis B virus genotype C` | Explicit genotype extracted. |

### 6.4. Outputs Generated When Genotype Labels Are Available

When a metadata table with a valid genotype column is passed (e.g. `python3 statistics.py --metadata custom_metadata.csv`):
1. **`results/genotype_comparison.csv`**: Contains mutation frequencies stratified per genotype:
   `mutation, genotype, n_sequences, genotype_size, frequency`.
2. **`results/figures/genotype_heatmap.png`**: Heatmap displaying the frequency of top mutations across genotypes.
3. **`results/statistics_summary.json`**: Records `"genotype_comparison": true`.

---

## 7. Generated Files & Results Verification

A complete pipeline execution produces **24 verified files** in `results/` plus the HTML dashboard and dated archive:

```text
results/
├── checksums.sha256                       # SHA-256 checksums of all 24 output files
├── mutations.csv                          # All detected mutation calls (~800 MB, 10M rows)
├── summary.csv                            # Ranked unique mutations with sequence counts & frequencies
├── mutation_types.csv                     # Event counts per mutation type (substitution, insertion, deletion)
├── mutation_analysis_skipped.csv          # Sequences skipped during alignment with specific reasons
├── mutation_analysis.json                 # Stage 5 audit (MAFFT version, parameters, execution time)
├── statistics_summary.json                # Stage 6 summary metrics (denominator, call counts, status)
├── figures/
│   ├── top_mutations.png                  # Bar chart of the 20 most frequent mutations
│   ├── mutations_along_genome.png         # Mutation density across reference genome NC_003977.2
│   └── mutation_types.png                 # Breakdown of mutation events by classification
├── preprocessing/
│   ├── cleaning_report.json               # Record counts before/after HBV filtering
│   ├── duplicate_accessions.csv           # Audit of duplicated sequence identifiers
│   ├── excluded_non_hbv.csv               # Non-HBV sequences removed by taxonomy filter
│   ├── identical_sequences.csv            # Audit of 100% sequence-identical accessions
│   ├── rejected_records.csv               # Records rejected for length or invalid characters
│   ├── review_records.csv                 # Sequences flagged for review
│   └── unresolved_taxonomy.csv           # Records with ambiguous taxonomy
└── shell/
    ├── base_composition.tsv               # Nucleotide frequency profile from shell
    ├── crosscheck_top_mutations.tsv       # Verification comparing Shell vs Python counts
    ├── events_by_type.tsv                 # Shell counts of mutation events
    ├── header_annotations.tsv             # FASTA header description keywords
    ├── length_distribution.tsv            # 500-nt binned sequence length distribution
    ├── sequence_profile.tsv               # Basic dataset metrics from shell
    └── top_mutations_shell.tsv            # Top mutations counted via Unix pipes
report/
└── dashboard.html                         # Interactive standalone HTML dashboard
archives/
└── hbv_results_YYYYMMDD_HHMMSS.tar.gz     # Dated archive of results and dashboard
```

---

## 8. Automated Testing

The project includes unit and integration tests covering all phases:

```bash
# Run the complete test suite (all phases)
bash tests/run_tests.sh

# Run only the end-to-end integration tests
bash tests/run_integration_test.sh

# Run Phase 1 data collection tests
bash data-collection/tests/run_tests.sh
```

### Test Suites Overview

1. **`data-collection/tests/` (57 tests)**:
   - `test_ncbi_client.py`: Mocked HTTP retrieval, retry mechanisms, rate limit backoff.
   - `test_dataset_validator.py`: Size policy enforcement, IUPAC validation, SHA-256 relative path calculations.
   - `test_file_loader.py`: FASTA parsing, NCBI data report normalisation, staging promotion.
   - `test_shell_scripts.py`: Bash syntax (`bash -n`), CLI arguments, and executable permission verification.
2. **`tests/preprocessing/` (20 tests)**:
   - Taxonomy filtering (taxon 10407), IUPAC ambiguous base handling, duplicate detection, manifest consistency.
3. **`tests/task3/` (17 tests)**:
   - Alignment parsing, mutation detection against synthetic fixtures, batch failure recovery with MAFFT test double.
4. **`tests/task4/` (7 tests)**:
   - Frequency calculations, denominator selection, streaming chunk aggregation, genotype table stratification, and graceful handling of missing genotype columns.
5. **`tests/integration/` (10 tests)**:
   - End-to-end execution of `run.sh` on synthetic fixture with a deterministic MAFFT stub.
   - Validates `getopts` argument handling, tamper detection (exit code 5), read-only raw data locking, log creation, dated tar archive generation, and `SIGTERM` interrupt cleanup.

---

## 9. Scheduled Automation (Cron & Systemd)

### Cron Job Installation

The project includes an automated weekly cron job configured to run every Sunday at 03:00 AM with a forced dataset refresh (`./run.sh -f`):

```bash
# Preview the crontab entry
bash scripts/install_cron.sh -p

# Install or update the cron job (idempotent)
bash scripts/install_cron.sh

# Inspect active crontab
crontab -l

# Remove the cron job
bash scripts/install_cron.sh -r
```

The installed crontab line:
```cron
0 3 * * 0 cd "/path/to/HBV-Genome-Pipeline" && ./run.sh -f >> "/path/to/HBV-Genome-Pipeline/logs/cron.log" 2>&1 # hbv-genome-pipeline
```

`run.sh` incorporates concurrency protection via a PID file (`logs/.run.pid`); if a scheduled run overlaps with a manual execution, `run.sh` safely refuses execution and logs an informative message.

---

## 10. Building the Classroom Submission Archive

To build the official delivery archive `Projet_Maladie_Groupe_07.zip` as specified in Section 5 of the university assignment guidelines:

```bash
bash scripts/make_submission.sh
```

This script:
1. Validates that `LIEN_GIT.txt`, `run.sh`, `README.md`, `SOURCES.md`, and `rapport.pdf` are present.
2. Packages code and documentation into `Projet_Maladie_Groupe_07.zip`.
3. Ensures raw datasets (`data/`), results (`results/`), logs (`logs/`), and git history (`.git/`) are excluded to keep the archive lightweight, as required by the assignment.
4. Sets standard POSIX executable attributes (`0755`) on all shell scripts inside the zip archive.

---

## 11. Troubleshooting Common Issues

### 1. `Permission denied` when running scripts
Ensure execution permissions are set on shell scripts:
```bash
chmod +x run.sh download.sh scripts/*.sh tests/*.sh data-collection/download.sh data-collection/scripts/*.sh data-collection/tests/*.sh
```

### 2. MAFFT fails or runs out of memory
On systems with limited RAM, reduce the number of alignment threads:
```bash
./run.sh -s -j 1
```

### 3. NCBI download rate limits (HTTP 429)
The NCBI Datasets API limits unauthenticated requests to 3 requests per second. The pipeline includes automatic exponential backoff. To increase your rate limit to 10 requests per second, obtain an NCBI API key from NCBI Account Settings and set:
```bash
export NCBI_API_KEY="https://api.ncbi.nlm.nih.gov/datasets/v2/virus/genome/download"
./run.sh
```

### 4. Browser cannot open dashboard automatically
If running on a headless Linux server or WSL2 without an X server, `xdg-open` will not launch a browser. You can view the dashboard by opening `report/dashboard.html` in your host browser.

---

## 12. Work Distribution

| Student | Main Responsibilities | Key Contributions |
|---|---|---|
| **Student 1** | Phase 1: Data Acquisition & Validation | `data-collection/download.sh`, `ncbi_client.py`, `dataset_validator.py`, `file_loader.py`, SHA-256 manifests |
| **Student 2** | Phase 2: Data Preprocessing & Cleaning | `preprocess.py`, HBV taxonomy filtering (taxid 10407), IUPAC ambiguity handling, duplicate sequence audit |
| **Student 3** | Phase 3: Alignment & Mutation Detection | `analyze_mutations.py`, batch MAFFT orchestration (`--addfragments`), nucleotide variant calling, error recovery |
| **Student 4** | Phase 4: Statistical Analysis & Visualization | `statistics.py`, chunked streaming frequency calculation, figures generation, `report/make_dashboard.py` |
| **Student 5** | Orchestration & System Administration | `run.sh`, `scripts/lib.sh`, `shell_analysis.sh`, `setup_env.sh`, cron scheduling, unit/integration tests, `rapport.pdf` |
