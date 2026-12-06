#!/usr/bin/env bash
set -euo pipefail

if (( $# < 1 )); then
    echo "Usage: $0 FEATURE [GROUP_SIZE] [--last-frames N]" >&2
    exit 1
fi
feature=$1
shift
group_size=5
if [[ ${1:-} =~ ^[0-9]+$ ]]; then
    group_size=$((10#$1))
    shift
fi
if (( group_size < 2 )); then
    echo 'Group size must be at least 2 (including WT).' >&2
    exit 1
fi
extra=("$@")
wt_file="postprocessed/WT/analysis/$feature.dat"
if [[ ! -f $wt_file ]]; then
    printf 'Missing WT reference: %s\n' "$wt_file" >&2
    exit 1
fi
mutants_per_group=$((group_size - 1))
files=()
labels=()
shopt -s nullglob
for directory in postprocessed/*/; do
    directory=${directory%/}
    [[ ${directory##*/} == WT ]] && continue
    file="$directory/analysis/$feature.dat"
    if [[ ! -f $file ]]; then
        printf 'Skipping missing file: %s\n' "$file" >&2
        continue
    fi
    files+=("$file")
    labels+=("${directory##*/}")
done
count=${#files[@]}
for (( start=0, group=1; start<count || group==1; start+=mutants_per_group, group++ )); do
    batch_files=("$wt_file" "${files[@]:start:mutants_per_group}")
    batch_labels=(WT "${labels[@]:start:mutants_per_group}")
    args=("${batch_files[@]}" --compare --labels "${batch_labels[@]}" --title "$feature — Group $group")
    printf 'Group %d: %s\n' "$group" "${batch_labels[*]}"
    poetry run python3 common/plot_last_frames.py "${args[@]}" "${extra[@]}"
done
