# Pipeline components

```mermaid
flowchart LR
    CLI["Bash pipeline entry point"] -->|calls| Select["Repair structure and select variants"]
    CLI -->|calls for each missing run| Model["Construct a mutant model or copy the repaired wild type"]
    CLI -->|calls| Prep["Prepare topology and coordinates"]
    CLI -->|without -t, calls directly| Sim["Simulate for 1 ns or 10 ns on CPU or GPU"]
    CLI -->|without -t, calls directly| Post["Analyze trajectories and plot results"]
    CLI -->|with -t, run through| Timing["Python stage timer and resource monitor"]
    Timing -->|launches and measures| Sim
    Timing -->|launches and measures| Post
    Timing -->|reads process statistics| Proc["Linux procfs"]
    Timing -->|reads per-process GPU and VRAM usage| Nvidia["NVIDIA nvidia-smi, when available"]
    Select -->|RepairPDB and PositionScan| FoldX["FoldX"]
    Model -->|BuildModel for mutants| FoldX
    Prep -->|protein selection, psfgen, solvate and autoionize| VMD["VMD and Tcl"]
    Sim -->|configuration and thread count| NAMD["NAMD 3"]
    Post -->|trajectory metrics and Q values using timestep and DCD frequency| VMD
    Post -->|runs plot.py on analysis data| Python["Poetry and Python"]
```

[The entry point](../../pipeline/scripts/pipeline.sh) runs repair first, then scans by default, reads the existing list with `-m`, or writes a WT-only list with `-w`. It defaults to 1 ns, selects 10 ns with `-l`, and counts existing postprocessing directories for the selected duration when applying `-r`.
[Preprocessing](../../pipeline/scripts/preprocess.sh), [simulation](../../pipeline/scripts/simulate.sh), and [postprocessing](../../pipeline/scripts/postprocess.sh) run in that order for each scheduled run. The arrows show calls and tool interfaces.

With `-t`, the [stage timer](../../pipeline/scripts/time_stage.py) wraps the simulation and postprocessing commands, monitors each stage's process group, and appends its results to the run's timing report.
