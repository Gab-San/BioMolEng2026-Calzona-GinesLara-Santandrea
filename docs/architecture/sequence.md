# Pipeline execution sequence

```mermaid
sequenceDiagram
    actor User
    participant Pipeline as pipeline.sh
    participant Repair as repair.sh
    participant Scan as position_scan.sh
    participant Model as build_model.sh
    participant Prep as preprocess.sh
    participant Timing as time_stage.py
    participant Sim as simulate.sh
    participant Post as postprocess.sh
    participant FoldX
    participant VMD
    participant NAMD as NAMD 3
    participant Plot as Poetry and Python

    User->>Pipeline: Run from pipeline/ with CLI options
    Pipeline->>Pipeline: Select 1 ns by default or 10 ns with -l
    Pipeline->>Repair: Ensure 1COF_Repair.pdb is available
    opt Repaired PDB is absent
        Repair->>FoldX: RepairPDB using common/1COF.pdb
        Note right of Repair: Move the repaired PDB to pipeline/
    end
    alt Wild type (-w, takes precedence over -m)
        Pipeline->>Pipeline: Replace sorted_positions.txt with WT and set k to 1
    else Manual mutations (-m)
        Pipeline->>Pipeline: Use the existing sorted_positions.txt
    else Default scan
        Pipeline->>Scan: Scan and rank mutations
        loop Each new ATOM position in the repaired PDB
            Scan->>FoldX: PositionScan for the position
        end
        Scan-->>Pipeline: Write ranked sorted_positions.txt
    end

    loop Up to k entries from sorted_positions.txt
        Pipeline->>Pipeline: Count postprocessed folders and find the next suffix for this duration
        loop Each run still needed to reach -r
            opt Shared ionized PDB or PSF missing
                alt Wild type
                    Pipeline->>Pipeline: Copy repaired PDB as the run's build model
                else Mutant
                    Pipeline->>Model: Select the mutation and pass the run suffix
                    Model->>FoldX: BuildModel with individual_list.txt
                end
                Pipeline->>Prep: Prepare the selected run
                Prep->>VMD: Extract protein atoms
                Prep->>VMD: Run cof.pgn with psfgen
                Prep->>VMD: Solvate and ionize
            end
            alt Timing enabled with -t
                Pipeline->>Pipeline: Initialize the run's timing.txt
                Pipeline->>Timing: Profile simulate.sh
                Timing->>Sim: Pass duration, run suffix, thread count and CPU/GPU flag
            else Timing disabled
                Pipeline->>Sim: Pass duration, run suffix, thread count and CPU/GPU flag
            end
            Sim->>NAMD: Read ionized PSF/PDB and the selected config
            opt Timing enabled
                Timing-->>Pipeline: Append simulation metrics and return its exit status
            end
            opt Simulation succeeded
                alt Timing enabled with -t
                    Pipeline->>Timing: Profile postprocess.sh
                    Timing->>Post: Analyze the selected run for this duration
                else Timing disabled
                    Pipeline->>Post: Analyze the selected run for this duration
                end
                Note over Post,VMD: All three scripts receive a 2 fs timestep and 250 steps per DCD frame
                Post->>VMD: Run analysisMD.tcl on PSF and DCD
                Post->>VMD: Run atomq.tcl on PSF and DCD
                Post->>VMD: Run per_residue.tcl on PSF and DCD
                Post->>Post: Check overall and per-residue Q outputs before plotting
                Post->>Plot: Run plot.py on analysis/*.dat
                opt Timing enabled
                    Timing-->>Pipeline: Append postprocessing metrics and return its exit status
                end
            end
        end
    end
```

[The entry point](../../pipeline/scripts/pipeline.sh) exports `PIPELINE_DURATION` and passes the selected entry as `PIPELINE_MUTATION` and the run suffix as an argument. Run zero uses the bare mutation name, and later runs append `_1`, `_2`, and so on. For the selected duration, the scheduler counts postprocessed directories even if analysis files are missing and assigns new runs after the highest suffix in either simulated or postprocessed output.

Solid arrows show calls and their inputs. Dashed arrows show the scan's file output and the timer's stage results.
With `-j`, each batch can run simulations from different mutations. The pipeline waits for the batch before scheduling more.
