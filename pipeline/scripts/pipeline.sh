#!/bin/bash

if [[ ${1-} == --help ]]; then
    cat <<'EOF'
Usage: bash ./scripts/pipeline.sh [-k COUNT] [-r COUNT] [-j COUNT] [-p THREADS] [-g] [-l] [-m] [-w] [-t]
Run from the pipeline/ directory.
  -k COUNT    Process up to COUNT mutation entries (default: 15).
  -r COUNT    Bring each selected mutation to COUNT total runs (default: 1).
  -j COUNT    Run up to COUNT simulations concurrently across mutations (default: 1).
  -p THREADS  Use THREADS for NAMD (default: 2).
  -g          Use the GPU configuration (default: CPU).
  -l          Run 10 ns simulations (default: 1 ns).
  -m          Skip the position scan and use sorted_positions.txt.
  -w          Run ONLY the wildtype simulation.
  -t          Report elapsed time and resource usage for each new run.
  --help      Show this help and exit.
EOF
    exit 0
fi

# Getting parameters
k=15
repetitions=1
jobs=1
processors=2
gpu=0
manual_positions=0
wildtype=0
timing=0
export PIPELINE_DURATION=1_ns

while getopts ":k:r:j:p:glmwt" option; do
    case "$option" in
        k) k=$OPTARG ;;
        r) repetitions=$OPTARG ;;
        j) jobs=$OPTARG ;;
        p) processors=$OPTARG ;;
        g) gpu=1 ;;
        l) PIPELINE_DURATION=10_ns ;;
        m) manual_positions=1 ;;
        w) wildtype=1 ;;
        t) timing=1 ;;
        :) echo "Option -$OPTARG needs a value." >&2; exit 1 ;;
        \?) echo "Unknown option: -$OPTARG" >&2; exit 1 ;;
    esac
done

if [[ ! $repetitions =~ ^[1-9][0-9]*$ ]]; then
    echo 'Option -r needs a positive integer.' >&2
    exit 1
fi
[[ $jobs =~ ^[1-9][0-9]*$ ]] || { echo 'Option -j needs a positive integer.' >&2; exit 1; }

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
    local run="${PIPELINE_MUTATION}$1" prepared report
    prepared="output/preprocessed/$run/cof_ionized"
    if [[ ! -s $prepared.psf || ! -s $prepared.pdb ]]; then
        if [[ $wildtype -eq 1 ]]; then
            mkdir -p "output/build_model/$run" || return 1
            cp 1COF_Repair.pdb "output/build_model/$run/1COF_Repair_1.pdb" || return 1
        else
            bash scripts/build_model.sh "$k" "$1" || return 1
        fi
        bash scripts/preprocess.sh "$k" "$1" || return 1
    fi
    local -a profiler=()
    if (( timing )); then
        report="output/timing/$PIPELINE_DURATION/$run/timing.txt"
        mkdir -p "${report%/*}" || return 1
        printf 'Pipeline timing report\nRun                 %s\nSimulation length   %s\n' \
            "$run" "${PIPELINE_DURATION/_/ }" > "$report" || return 1
        profiler=(python3 scripts/time_stage.py "$report")
    fi
    "${profiler[@]}" bash scripts/simulate.sh "$k" "$processors" "$gpu" "$1" || return 1
    "${profiler[@]}" bash scripts/postprocess.sh "$k" "$1"
}
wait_for_runs() {
    local pid failed=0
    for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
    pids=()
    return "$failed"
}
run_repetitions() {
    local mutation=${1-} run suffix k=$k
    [[ -z $mutation ]] || k=1
    for ((run = ${2:-0}; run < ${3:-repetitions}; run++)); do
        suffix="_$run"
        PIPELINE_MUTATION=$mutation run_mutation_stages "${suffix#_0}" &
        pids+=("$!")
        if (( ${#pids[@]} == jobs )); then wait_for_runs || return 1; fi
    done
}
idx=0 pids=()
declare -A scheduled=()
while read -r mutation rest && ((idx++ < k)); do
    [[ -n $mutation && -z ${scheduled[$mutation]:-} ]] || continue
    scheduled[$mutation]=1
    existing=0 next=0
    for stage in postprocessed simulated; do
        base="output/$stage/$PIPELINE_DURATION/$mutation"
        for folder in "$base" "$base"_[1-9]*; do
            [[ -d $folder ]] || continue
            suffix=0
            if [[ $folder != "$base" ]]; then
                suffix=${folder#"$base"_}
                [[ $suffix =~ ^[1-9][0-9]*$ ]] || continue
            fi
            [[ $stage != postprocessed ]] || ((existing++))
            ((suffix < next)) || next=$((suffix + 1))
        done
    done
    if ((existing < repetitions)); then
        run_repetitions "$mutation" "$next" "$((next + repetitions - existing))" || exit 1
    fi
done < sorted_positions.txt && wait_for_runs
