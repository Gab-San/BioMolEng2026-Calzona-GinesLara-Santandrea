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
            Explore["plot_promising_positions.py"]
        end
        Inputs["amino_acid_codes.txt, repaired PDB and sorted_positions.txt"]
        Scores["sorted_positions_single.txt"]
        Pgn["cof.pgn"]
        Conf["cpu.conf and gpu.conf"]
        Results[/"output/ stage artifacts"/]
        WTReplicates[/"output/wt-gpu-10ns-8-replicates/"/]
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
        QFigures[/"output/ exploratory Q plots"/]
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
    Entry -->|calls| Sim
    Entry -->|calls| Post
    Entry -->|reads or replaces sorted_positions.txt| Inputs
    Entry -->|counts postprocessed run directories| Results
    Select -->|reads original PDB for repair| Pdb
    Select -->|reads or writes stage files| Inputs
    Model -->|reads repaired PDB and mutation list| Inputs
    Prep -->|executes with VMD| Pgn
    Pgn -->|loads topology| Top
    Sim -->|passes selected config to NAMD| Conf
    Conf -->|references force-field parameters| Params
    Post -->|runs with VMD using PSF, DCD, timestep and DCD frequency| Analysis
    Analysis -->|atomq.tcl and per_residue.tcl source| Extensions
    Post -->|executes through Poetry| Plot
    Post -->|Poetry uses project environment| Env
    Post -->|reads PSF and DCD, writes analysis data and plots| Results
    Explore -->|reads mutation scores| Scores
    Explore -->|reads WT RMSF and writes figures| Results
    Explore -->|imports read_data and create_graph| Plot
    QPlots -->|read mutant qvalue.dat or per-residue tables| Results
    QPlots -->|plot_qvalues.py reads WT qvalue.dat| WTReplicates
    QPlots -->|write overall Q comparisons and default per-residue comparisons| QFigures
    WTInputs -->|preparation config references| Top
    WTInputs -->|NAMD configs reference| Params
```

Subgraphs show repository containment. Labelled arrows show script calls, configuration references, or file access. The `output/` node represents generated artifacts.

[The automated wild-type branch](../../pipeline/scripts/pipeline.sh) copies the repaired PDB into the pipeline's build-model directory. The [standalone wild-type preparation](../../wt/cof.pgn) and [NAMD configuration](../../wt/eq_min.conf) declare their own shared force-field references. The [pipeline CPU](../../pipeline/cpu.conf) and [GPU](../../pipeline/gpu.conf) configs both declare `../common/par_all27_prot_lipid.inp`; the simulation wrapper launches NAMD from the run's `output/simulated/` subdirectory.
