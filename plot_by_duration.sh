#!/usr/bin/env bash
set -euo pipefail
duration=${1:?Usage: plot_by_duration.sh 1_ns|10_ns FEATURE [GROUP_SIZE] [OPTIONS]}
shift
feature=${1:?Specify feature, all or --list}
shift
size=5
if [[ ${1:-} =~ ^[0-9]+$ ]]; then size=$1; shift; fi
script="$(dirname "$0")/common/plot_mutations_duration.py"
exec poetry run python3 "$script" --duration "$duration" --group-size "$size" "$feature" "$@"
