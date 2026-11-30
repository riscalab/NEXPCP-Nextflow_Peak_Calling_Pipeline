#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "\${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 <pipeline-output-directory-or-pdf> [--fraction 0.015] [--output DIR]" >&2
    exit 2
fi
exec python3 "\${script_dir}/scale_pdf_text.py" "$@"
