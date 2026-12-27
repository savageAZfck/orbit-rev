#!/usr/bin/env bash
# check_receipts.sh - fail when README/NASA_EVALUATION receipt blocks drift
# from the proof logs under artifacts/.  Wrapper around gen_doc_receipts.sh.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec bash "$HERE/gen_doc_receipts.sh" --check "$@"
