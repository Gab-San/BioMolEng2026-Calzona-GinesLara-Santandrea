#!/bin/bash

if [[ ${1-} == --help ]]; then
    cat <<'EOF'
Usage: bash ./scripts/pipeline.sh [-k COUNT] [-r COUNT] [-p THREADS] [-g] [-m] [-w]
Run from the pipeline/ directory.
  -k COUNT    Process up to COUNT mutation entries (default: 15).
  -r COUNT    Bring each selected mutation to COUNT total runs (default: 1).
  -p THREADS  Use THREADS for NAMD (default: 2).
  -g          Use the GPU configuration (default: CPU).
  -m          Skip the position scan and use sorted_positions.txt.
  -w          Run ONLY the wildtype simulation.
  --help      Show this help and exit.
EOF
    exit 0
fi

# Getting parameters
k=15
repetitions=1
processors=2
gpu=0
manual_positions=0
wildtype=0

while getopts ":k:r:p:gmw" option; do
    case "$option" in
        k) k=$OPTARG ;;
        r) repetitions=$OPTARG ;;
        p) processors=$OPTARG ;;
        g) gpu=1 ;;
        m) manual_positions=1 ;;
        w) wildtype=1 ;;
        :) echo "Option -$OPTARG needs a value." >&2; exit 1 ;;
        \?) echo "Unknown option: -$OPTARG" >&2; exit 1 ;;
    esac
done

if [[ ! $repetitions =~ ^[1-9][0-9]*$ ]]; then
    echo 'Option -r needs a positive integer.' >&2
    exit 1
fi

# Running pipeline.
bash scripts/repair.sh

# Wildtype simulation case: creating folder and files for wildtype
if [[ $wildtype -eq 1 ]]; then
    touch sorted_positions.txt
    printf 'WT\n' > sorted_positions.txt
    k=1
elif [[ $manual_positions -eq 0 ]]; then
    # Scanning positions if mutations are not chosen manually.
    bash scripts/position_scan.sh
else
    echo "Manual positions chosen, position scan skipped"
fi

run_mutation_stages() {
    if [[ $wildtype -eq 1 ]]; then
        mkdir -p "output/build_model/WT$1" || return 1
        cp 1COF_Repair.pdb "output/build_model/WT$1/1COF_Repair_1.pdb" || return 1
    else
        bash scripts/build_model.sh "$k" "$1" || return 1
    fi
    bash scripts/preprocess.sh "$k" "$1" || return 1
    bash scripts/simulate.sh "$k" "$processors" "$gpu" "$1" || return 1
    bash scripts/postprocess.sh "$k" "$1"
}
run_repetitions() {
    local mutation=${1-} run suffix k=$k
    [[ -z $mutation ]] || k=1
    for ((run = ${2:-0}; run < ${3:-repetitions}; run++)); do
        suffix="_$run"
        PIPELINE_MUTATION=$mutation run_mutation_stages "${suffix#_0}" || return 1
    done
}
idx=0
while read -r mutation rest && ((idx++ < k)); do
    base="output/postprocessed/$mutation"
    existing=0 next=0
    [[ ! -d $base ]] || { existing=1; next=1; }
    for folder in "$base"_[1-9]*; do
        suffix=${folder#"$base"_}
        [[ -d $folder && $suffix =~ ^[1-9][0-9]*$ ]] || continue
        ((existing++))
        ((suffix < next)) || next=$((suffix + 1))
    done
    if ((existing < repetitions)); then
        run_repetitions "$mutation" "$next" "$((next + repetitions - existing))" || exit 1
    fi
done < sorted_positions.txt
