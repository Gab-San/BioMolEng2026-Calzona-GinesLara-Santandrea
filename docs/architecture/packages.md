# Repository directories and dependencies

```mermaid
flowchart LR
    subgraph Root["Repository root"]
        Env["pyproject.toml and poetry.lock"]
    end
    subgraph Pipeline["pipeline/"]
        subgraph Scripts["scripts/"]
            Entry["pipeline.sh"]
            Select["repair.sh and position_scan.sh"]
            Model["build_model.sh"]
            Prep["preprocess.sh"]
            Sim["simulate.sh"]
            Post["postprocess.sh"]
            Timing["time_stage.py"]
            Explore["plot_promising_positions.py"]
        end
        Inputs["amino_acid_codes.txt, repaired PDB and sorted_positions.txt"]
        Scores["sorted_positions_single.txt"]
        Pgn["cof.pgn"]
        Conf["CPU and GPU configs for 1_ns and 10_ns"]
        Results[/"output/ stage artifacts"/]
        DurationResults[/"output/simulated/ and output/postprocessed/ split into 1_ns and 10_ns"/]
        TimingResults[/"output/timing/DURATION/RUN/timing.txt"/]
    end
    subgraph Common["common/"]
        Pdb["1COF.pdb"]
        Top["CHARMM topology"]
        Params["CHARMM parameters"]
        Analysis["analysisMD.tcl, atomq.tcl and per_residue.tcl"]
        Extensions["VMDextensions.tcl"]
        Plot["plot.py"]
    end
    subgraph Eda["eda/"]
        QPlots["plot_qvalues.py and plot_per_residue_q_stats.py"]
        QGain["plot_mutation_positions.py"]
        QBoxStats["q_boxplot_stats.py"]
        Groups["mutation_groups.py"]
        WorstQ["worst_q_value_residues.py"]
        QFigures[/"output/ exploratory plots"/]
    end
    subgraph WT["wt/"]
        WTInputs["Wild-type structures, cof.pgn and NAMD configurations"]
    end
    subgraph References["Reference and auxiliary directories"]
        Supporting["ref/, references/ and aux/"]
    end

    Entry -->|calls| Select
    Entry -->|calls for mutants| Model
    Entry -->|calls| Prep
    Entry -->|calls directly without -t| Sim
    Entry -->|calls directly without -t| Post
    Entry -->|calls with -t| Timing
    Timing -->|wraps| Sim
    Timing -->|wraps| Post
    Entry -->|initializes with -t| TimingResults
    Timing -->|appends stage measurements| TimingResults
    Entry -->|reads or replaces sorted_positions.txt| Inputs
    Entry -->|counts postprocessed runs and finds the next suffix for the selected duration| DurationResults
    Select -->|reads original PDB for repair| Pdb
    Select -->|reads or writes stage files| Inputs
    Model -->|reads repaired PDB and mutation list| Inputs
    Prep -->|executes with VMD| Pgn
    Pgn -->|loads topology| Top
    Sim -->|passes selected config to NAMD| Conf
    Conf -->|references force-field parameters| Params
    Sim -->|reads shared prepared inputs| Results
    Sim -->|writes trajectories and restart files| DurationResults
    Post -->|runs with VMD using PSF, DCD, timestep and DCD frequency| Analysis
    Analysis -->|Q scripts source the absolute path supplied by postprocess.sh| Extensions
    Post -->|executes through Poetry| Plot
    Post -->|Poetry uses project environment| Env
    Post -->|reads prepared PSF by default| Results
    Post -->|reads trajectories and writes analysis data and plots| DurationResults
    Explore -->|reads mutation scores| Scores
    Explore -->|reads WT RMSF by duration and writes 10 ns RMSF figures| DurationResults
    Explore -->|writes shared scores plot and 1 ns RMSF figures| Results
    Explore -->|imports read_data and create_graph| Plot
    QPlots -->|read overall and per-residue Q tables by duration, with independent WT and mutant durations for overall Q| DurationResults
    QPlots -->|write overall Q comparisons and default per-residue comparisons| QFigures
    QPlots -->|share run-mean boxplot statistics| QBoxStats
    QPlots -->|classify mutants for per-residue facets| Groups
    QGain -->|discovers all standalone single-point mutants and reads overall Q| DurationResults
    QGain -->|imports run-name grouping and overall Q reader| QPlots
    QGain -->|uses shared structural region boundaries| Groups
    QGain -->|writes position or region-edge gain plot| QFigures
    WorstQ -->|imports run discovery and per-residue averaging from plot_per_residue_q_stats.py| QPlots
    WorstQ -->|classifies mutants and annotates residue regions| Groups
    WTInputs -->|preparation config references| Top
    WTInputs -->|NAMD configs reference| Params
```

Subgraphs show repository containment. Labelled arrows show script calls, configuration references, or file access. The `output/` node represents generated artifacts.

[Overall Q plotting](../../eda/plot_qvalues.py) uses the mutation-name parser from [per-residue Q plotting](../../eda/plot_per_residue_q_stats.py) to group replicate runs.

[The automated wild-type branch](../../pipeline/scripts/pipeline.sh) copies the repaired PDB when shared prepared inputs are missing. The [simulation wrapper](../../pipeline/scripts/simulate.sh) launches NAMD from the duration-specific run directory and supplies the absolute force-field parameter path. The [standalone wild-type preparation](../../wt/cof.pgn) and [NAMD configuration](../../wt/eq_min.conf) declare their own force-field references.
