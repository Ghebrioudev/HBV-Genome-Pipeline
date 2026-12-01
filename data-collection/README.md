# Data collection (Phase 1)

Acquires the HBV nucleotide dataset for the pipeline, from **NCBI by default**,
with a **local-file** pathway as an alternative. Both pathways produce the same
normalised outputs, so downstream stages never need to know where the data came
from.

## Quick start

```bash
# From the repository root
./download.sh                 # NCBI, Hepadnaviridae (taxon 10404)
./download.sh --taxon 10407   # HBV only
./download.sh --file my.fasta # local dataset
```

## Dependencies

| Requirement | Version | Notes |
|---|---|---|
| Python | ≥ 3.8 (tested 3.12.3) | **standard library only** — no pip installs |
| bash | ≥ 4 | `set -euo pipefail`, arrays |
| `zip`/`unzip` | any | only needed for the tests, not the pipeline |

No `pandas`, `requests`, `samtools` or `datasets` CLI is required. The official
`datasets` CLI is *optional* and is useful only for inspecting the data package.

## What it does

```
                 ┌── NCBI Datasets REST API ──┐
                 │   (default, taxon 10404)   │
input source ────┤                            ├──> normalise ──> verify ──> checksums
                 │   local FASTA/.gz/.zip     │
                 └────────────────────────────┘
```

1. **Retrieve** — `src/ncbi_client.py` POSTs to
   `https://api.ncbi.nlm.nih.gov/datasets/v2/virus/genome/download`, streams the
   ZIP to `<name>.part`, validates it, then promotes it atomically.
2. **Validate** — `src/dataset_validator.py` checks ZIP integrity, FASTA parsing,
   IUPAC characters, record counts and the 100 MB maximum import size.
3. **Normalise** — `src/file_loader.py` writes `sequences.fasta`, `metadata.csv`
   and `manifest.json`. The processed directory is staged and only swapped in
   after every step succeeds.
4. **Checksum** — SHA-256 for the source and every processed artefact.

## Options

| Flag | Default | Meaning |
|---|---|---|
| `--taxon ID` | `10404` | NCBI taxonomy id or name |
| `--include LIST` | `genome` | `genome,cds,protein,annotation,biosample` |
| `--file PATH` | — | Use a local dataset instead of the API |
| `--out-dir DIR` | `data/raw` | Raw download directory |
| `--min-mb N` | `0` | Minimum dataset size |
| `--max-mb N` | `100` | Maximum dataset size (imports above this are rejected) |
| `--api-key KEY` | `$NCBI_API_KEY` | Optional NCBI API key |
| `--force` | off | Re-download even if a valid package is cached |

Both pathways use the **hard** size policy: an import larger than 100 MB is
rejected before anything reaches `data/processed/`. Pass a larger `--max-mb`
(e.g. `--max-mb 1024`) only when you deliberately need a bigger dataset.

## Outputs

```
data/
  raw/
    ncbi_dataset.zip            raw package, as downloaded
    retrieval.json              request body + timestamp + archive SHA-256
    extracted/                  unpacked at runtime from ncbi_dataset.zip
  processed/
    sequences.fasta             normalised sequences  (downstream input)
    metadata.csv                normalised metadata
    manifest.json               counts + SHA-256 of the outputs
  checksums/
    dataset.sha256              SHA-256 of source + processed files
    ncbi_validation.json        validation report
    ncbi_extracted.sha256       per-file checksums of the extracted package
```

`data/raw/` and `data/processed/` are git-ignored; `data/checksums/` is kept so
integrity values are versioned. In the submission archive, the original NCBI ZIP
is retained but its expanded `raw/extracted/` copy is omitted. The client
recreates the extraction from the ZIP before validation and normalisation.

## Standalone validation

```bash
./scripts/validate_dataset.sh --dataset data/raw/extracted --strict
./scripts/validate_dataset.sh --dataset ~/upload/hbv.fasta          # warn only
```

## Tests

The suite is dependency-free (`unittest`, standard library only) and never touches
the network or the real dataset:

```bash
./tests/run_tests.sh                  # all 57 Task 1 tests
./tests/run_tests.sh test_file_loader # one module
```

| Module | Covers |
|---|---|
| `test_dataset_validator.py` | FASTA/`.gz`/`.zip` parsing, IUPAC checks, empty records, size policy (hard/warn), checksums |
| `test_file_loader.py` | local `.fasta`/`.gz`/`.zip` normalisation, NCBI report mapping (camelCase + snake_case), output contract |
| `test_ncbi_client.py` | request payload, ZIP validation, extraction, path-traversal guard, retry/backoff (urllib mocked) |
| `test_shell_scripts.py` | `bash -n`, `--help`, unknown args, failure paths, "failed run must not touch the dataset" |

`data-collection/tests/data/` holds real 2-record fixtures; see
[`tests/README.md`](tests/README.md).

## Manual verification

```bash
bash -n download.sh scripts/validate_dataset.sh
python3 -m py_compile src/*.py

# small dataset smoke test (fast, ~12 KB) — note: replaces data/processed
./download.sh --taxon 10406
```

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `HTTP 429` | Rate limit (5 req/min). The client backs off automatically; wait and retry. |
| `HTTP 404` | Wrong endpoint — only `POST /v2/virus/genome/download` exists. |
| `above the allowed maximum of 100 MB` | The dataset is larger than the import cap. Use a smaller subset, or raise `--max-mb` deliberately. |
| `not a valid ZIP archive` | Interrupted download. Re-run with `--force`. |
| `no FASTA records found` | The local file is not FASTA, or a ZIP has no FASTA members. |
| Stale dataset after changing `--taxon` | Handled automatically: the cached request is compared and re-downloaded when it differs. |

## Dataset documentation

See [`dataset_documentation.md`](dataset_documentation.md) for provenance, scope,
size, metadata fields and checksums.
