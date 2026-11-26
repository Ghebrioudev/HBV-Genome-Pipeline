#!/usr/bin/env bash
#
# scripts/make_submission.sh — build the final submission archive
# Projet_Maladie_Groupe_07.zip as defined in Section 5 of the assignment PDF:
#
# Archive contains:
#   - LIEN_GIT.txt
#   - Pipeline code (run.sh and scripts)
#   - README.md
#   - SOURCES.md
#   - rapport.pdf (4 pages max)
#
# Raw/processed data are NOT included (run.sh downloads and verifies them).
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

# shellcheck source=lib.sh
source "$SCRIPT_DIR/lib.sh"

ARCHIVE_NAME="Projet_Maladie_Groupe_07.zip"
DEST_ZIP="$BASE_DIR/$ARCHIVE_NAME"

require_file "$BASE_DIR/run.sh" "missing pipeline entry point"
require_file "$BASE_DIR/LIEN_GIT.txt" "missing git repository link"
require_file "$BASE_DIR/README.md" "missing documentation"
require_file "$BASE_DIR/SOURCES.md" "missing sources documentation"
require_file "$BASE_DIR/rapport.pdf" "missing 4-page report"

log "Creating submission archive: $ARCHIVE_NAME"
rm -f "$DEST_ZIP"

python3 - "$BASE_DIR" "$DEST_ZIP" <<'PY'
import os
import sys
import zipfile
from pathlib import Path

base_dir = Path(sys.argv[1]).resolve()
out_zip = Path(sys.argv[2]).resolve()

# Root files required
included_patterns = [
    "run.sh",
    "download.sh",
    "preprocess.py",
    "analyze_mutations.py",
    "statistics.py",
    "requirements.txt",
    "environment.yml",
    "LIEN_GIT.txt",
    "README.md",
    "SOURCES.md",
    "PREPROCESSING.md",
    "TASK3.md",
    "rapport.pdf",
]

excluded_prefixes = [
    "data/",
    "data-collection/data/",
    "results/",
    "logs/",
    "archives/",
    ".git/",
    ".venv/",
    "__pycache__/",
    ".pytest_cache/",
]

with zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED) as zf:
    for root, dirs, files in os.walk(base_dir):
        # Exclude bulky / runtime dirs
        rel_root = os.path.relpath(root, base_dir)
        if rel_root == ".":
            rel_root = ""
        else:
            rel_root = rel_root.replace("\\", "/") + "/"

        if any(rel_root.startswith(ex) for ex in excluded_prefixes):
            continue

        for file in files:
            full_path = Path(root) / file
            rel_path = os.path.relpath(full_path, base_dir).replace("\\", "/")

            if any(rel_path.startswith(ex) for ex in excluded_prefixes):
                continue
            if rel_path.endswith(".tar.gz") or rel_path.endswith(".zip"):
                continue

            # Set POSIX permission attributes (0755 for scripts, 0644 for regular files)
            is_exec = file.endswith(".sh") or file == "run.sh"
            mode = 0o100755 if is_exec else 0o100644

            zinfo = zipfile.ZipInfo(rel_path)
            zinfo.external_attr = mode << 16
            zinfo.compress_type = zipfile.ZIP_DEFLATED

            with open(full_path, "rb") as f:
                zf.writestr(zinfo, f.read())

print(f"[make_submission] Successfully built {out_zip.name} ({out_zip.stat().st_size:,} bytes)")
PY

log "Submission archive created at: ${DEST_ZIP#"$BASE_DIR"/}"
