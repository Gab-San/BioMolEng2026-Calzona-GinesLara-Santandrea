# Pipeline data flow

```mermaid
flowchart TD
    Start([Start pipeline.sh]) --> Cached{"Repaired PDB exists?"}
    Cached -->|yes, reuse| Repaired[/"1COF_Repair.pdb"/]
    Cached -->|no| Repair("Run FoldX RepairPDB")
    Original[/"common/1COF.pdb"/] --> Repair
    Repair -->|move repaired PDB to pipeline root| Repaired
    Repair --> RepairArtifacts[/"output/repair_pdb/ auxiliary outputs"/]

    Repaired --> Mode{"Which variant selection mode?"}
    Mode -->|wild type, -w takes precedence over -m| WriteWT("Replace list with WT")
    Mode -->|manual, -m, reuse existing list| Ranked
    Mode -->|default| Scan("Run FoldX PositionScan per position")
    Codes[/"amino_acid_codes.txt"/] --> Scan
    Scan --> ScanArtifacts[/"output/position_scan/runs/POSITION/ and POSITION.txt in output/position_scan/"/]
    ScanArtifacts --> Rank("Drop first row per position, sort by score and convert residue codes")
    Codes --> Rank
    Rank --> Ranked[/"sorted_positions.txt"/]
    WriteWT --> Ranked

    Ranked --> Schedule("Select up to k entries and schedule missing runs to reach -r")
    Duration[/"DURATION is 1_ns by default or 10_ns with -l"/] --> Schedule
    DoneDirs[/"output/postprocessed/DURATION/ run directories"/] -->|count matches| Schedule
    SimDirs[/"output/simulated/DURATION/ run directories"/] -->|reserve existing suffixes alongside postprocessed runs| Schedule
    Schedule -->|for each missing run| Prepared{"Shared ionized PDB and PSF present?"}
    Prepared -->|yes, reuse| Ionized
    Prepared -->|no| IsWT{"Wild-type mode?"}
    IsWT -->|yes| Copy("Copy repaired PDB")
    IsWT -->|no| List("Convert underscores in the entry to commas for FoldX")
    List --> Mutants[/"output/build_model/RUN/individual_list.txt"/]
    Mutants --> Build("Run FoldX BuildModel")
    Repaired --> Copy
    Repaired --> Build
    Copy --> Model[/"output/build_model/RUN/1COF_Repair_1.pdb"/]
    Build --> Model

    Model --> Extract("Extract protein atoms with VMD")
    Extract --> Protein[/"output/preprocessed/RUN/cofp.pdb"/]
    Protein --> Psfgen("Run cof.pgn with VMD psfgen")
    Psfgen --> Dry[/"output/preprocessed/RUN/cof.pdb and cof.psf"/]
    Dry --> Solvate("Solvate with VMD")
    Solvate --> Water[/"output/preprocessed/RUN/cof_wb.pdb and cof_wb.psf"/]
    Water --> Ionize("Ionize with VMD")
    Ionize --> Ionized[/"output/preprocessed/RUN/cof_ionized.pdb and cof_ionized.psf"/]
    Ionized --> Sim("Run NAMD 3")
    Config[/"cpu_DURATION.conf or gpu_DURATION.conf"/] -->|selected by duration and -g| Sim
    Sim --> Traj[/"output/simulated/DURATION/RUN/cof_eq.pdb.dcd"/]

    Traj --> Analyze("Analyze trajectory with VMD and Tcl")
    Ionized -->|shared PSF unless the trajectory has its own PSF| Analyze
    ArchivedPSF[/"output/simulated/10_ns/WT_N/cof_ionized.psf link"/] -->|original PSF for migrated WT runs| Analyze
    FrameTime[/"Timing arguments in postprocess.sh"/] -->|2 fs timestep and 250 steps per DCD frame| Analyze
    Analyze --> Data[/"output/postprocessed/DURATION/RUN/analysis/*.dat"/]
    Analyze --> Residues[/"output/postprocessed/DURATION/RUN/analysis/qvalue_per_residue/residue_*.dat"/]
    Data --> Plot("Plot with Poetry and common/plot.py")
    Plot --> Plots[/"output/postprocessed/DURATION/RUN/plots/"/]
    Sim -->|with -t, simulation process group| Measure("Measure stage wall time and average and peak CPU, GPU, RAM and VRAM")
    Analyze -->|with -t, postprocessing process group| Measure
    Plot -->|with -t, same postprocessing process group| Measure
    Measure -->|one section per executed stage| TimingReport[/"output/timing/DURATION/RUN/timing.txt"/]
    Data -->|qvalue.dat from separately selected WT and mutant durations| OverallQ("Average finite Q from the final quarter of each run and summarize the run means")
    OverallQ -->|optionally restrict boxes to variants with multiple usable runs| OverallQFigure[/"Overall Q boxplot PNG with WT mean and 2 sample SD band when defined"/]
    Data -->|qvalue.dat for all standalone single-point mutants and same-duration WT| QGain("Average final-quarter Q by run, then floor each substitution's relative gain at zero")
    QGain -->|pool substitutions by residue position or region-edge category, as selected| QGainFigures[/"Q-gain plot PNG in eda/output/"/]
    Residues --> QPlot("Average finite per-residue Q from the final quarter of each run")
    QPlot -->|1 ns means across runs, grouped by class or region, with WT in each facet| QFigures[/"Per-residue Q plot PNG"/]
    QPlot -->|10 ns WT and DA18E distributions of run means for each residue| QFigures
    Residues -->|WT runs for selected durations| WorstQ("Select the ten residues with lowest mean WT Q")
    WorstQ -->|WT mode| WTRankings("Print the rankings for 1 ns and 10 ns")
    WorstQ -->|grouped mode, selected residues at 1 ns| Families("Print the group with the largest mean Q change at each residue and flag neighbouring regions in region mode")
    Residues -->|mutant runs at 1 ns| Families
```

Rounded boxes are operations, diamonds are decisions, and slanted boxes are files or artifact directories. Paths are relative to `pipeline/` except for `common/` and `eda/` paths, which are relative to the repository root. `RUN` is the mutation name or `WT`, with a numeric suffix for later runs. `POSITION` is the scanned residue position.

[Position scanning](../../pipeline/scripts/position_scan.sh) sorts on the second column in ascending numeric order. [Postprocessing](../../pipeline/scripts/postprocess.sh) passes only the top-level `analysis/*.dat` files to the pipeline plotter. The [overall Q](../../eda/plot_qvalues.py) and [per-residue Q](../../eda/plot_per_residue_q_stats.py) plots also run as standalone exploratory analyses.
