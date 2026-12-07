#!/bin/bash

pipeline_dir=$PWD
duration=${PIPELINE_DURATION:-1_ns}

# Assigning k: either the first argument or the first 15 available (default)
k=${1:-"15"}
idx=0

# Setting the correct processor
case ${3:-0} in
    0) config="cpu_$duration.conf" ;;
    1) config="gpu_$duration.conf" ;;
    *) echo "Third argument must be 0 (CPU) or 1 (GPU)." >&2; exit 1 ;;
esac
export NAMD_PARAMETERS="$pipeline_dir/../common/par_all27_prot_lipid.inp"

# We can only preprocess as many models have been built by build_model
folder_count=$(find output/preprocessed -mindepth 1 -maxdepth 1 -type d | wc -l)

while read -r mutation rest; do
    [[ -z ${PIPELINE_MUTATION:-} || $mutation == "$PIPELINE_MUTATION" ]] || continue
    if [[ $idx -ge $k || $idx -ge $folder_count ]]; then
        break
    fi
    mutation+=${4-}

    # Creating input and output environment variables
    export NAMD_STRUCTURE="${PWD}/output/preprocessed/${mutation}/cof_ionized.psf"
    export NAMD_COORDINATES="${PWD}/output/preprocessed/${mutation}/cof_ionized.pdb"

    # Creating output folder and environment variable
    output_dir="$pipeline_dir/output/simulated/$duration/$mutation"
    mkdir -p "$output_dir" || exit 1
    export NAMD_OUTPUT="$output_dir/cof_eq.pdb"

    (
        cd "$output_dir" || exit 1
        # Actual namd3 simulation
        namd3 "+p$2" "${pipeline_dir}/${config}"

    ) || exit 1

    idx=$((idx + 1))
done < "sorted_positions.txt"
