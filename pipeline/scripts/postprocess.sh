#!/bin/bash

pipeline_dir=$PWD
export VMD_EXTENSIONS="$pipeline_dir/../common/VMDextensions.tcl"
duration=${PIPELINE_DURATION:-1_ns}
# Match timestep and dcdfreq in the NAMD configurations.
timestep=2.0 dcdfreq=250

# Assigning k: either the first argument or the first 15 available (default)
k=${1:-"15"}
idx=0

# We can only preprocess as many models have been built by the simulation
folder_count=$(find "output/simulated/$duration" -mindepth 1 -maxdepth 1 -type d | wc -l)

while read -r mutation rest; do
    [[ -z ${PIPELINE_MUTATION:-} || $mutation == "$PIPELINE_MUTATION" ]] || continue
    if [[ $idx -ge $k || $idx -ge $folder_count ]]; then
        break
    fi
    mutation+=${2-}

    simulation="$pipeline_dir/output/simulated/$duration/$mutation"
    trajectory="$simulation/cof_eq.pdb.dcd"
    psf="$pipeline_dir/output/preprocessed/$mutation/cof_ionized.psf"
    [[ ! -f $simulation/cof_ionized.psf ]] || psf="$simulation/cof_ionized.psf"
    analysis_dir="output/postprocessed/$duration/$mutation"
    mkdir -p "$analysis_dir" || exit 1

    (
        cd "$analysis_dir" || exit 1

        # Postprocessing analysis
        vmd -dispdev text -e "${pipeline_dir}/../common/analysisMD.tcl" \
         -args "$psf" "$trajectory" "$timestep" "$dcdfreq" < /dev/null || exit 1

        # Postprocessing Q-value calculation
        vmd -dispdev text -e "${pipeline_dir}/../common/atomq.tcl" \
         -args "$psf" "$trajectory" "$timestep" "$dcdfreq" < /dev/null || exit 1
        [[ -s analysis/qvalue.dat ]] || { echo "Missing Q values for $mutation" >&2; exit 1; }

        # Per-residue Q-value calculation
        vmd -dispdev text -e "${pipeline_dir}/../common/per_residue.tcl" \
         -args "$psf" "$trajectory" "$timestep" "$dcdfreq" < /dev/null || exit 1
        compgen -G 'analysis/qvalue_per_residue/residue_*.dat' > /dev/null || { echo "Missing per-residue Q values for $mutation" >&2; exit 1; }

        # Plotting
        poetry run python3 "${pipeline_dir}/../common/plot.py" analysis/*.dat -o plots || exit 1
    ) || exit 1

    idx=$((idx + 1))
done < "${3:-sorted_positions.txt}"
