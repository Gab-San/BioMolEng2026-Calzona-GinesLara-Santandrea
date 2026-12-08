#!/usr/bin/env bash
set -euo pipefail
if (( $# < 1 )); then
    echo "Usage: $0 FEATURE [GROUP_SIZE] [OPTIONS...]" >&2
    exit 1
fi
feature=$1; shift
size=5
if [[ ${1:-} =~ ^[0-9]+$ ]]; then
    size=$1; shift
fi
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
script="$here/plot_mutations.py"
if [[ ! -f $script ]]; then script="$here/common/plot_mutations.py"; fi
exec poetry run python3 "$script" "$feature" --group-size "$size" "$@"
