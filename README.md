# Engineering a thermostable mutation of Cofilin (1-COF)

The task of the Biomolecular Modeling's Project (A.A. 2026-2027) is to engineer a thermostable mutation of enzyme Cofilin.

Starting from wild type analysis and following the procedure presented in the reference paper[^1] we are tasked to research mutations
that supposedly would make Cofilin protein more thermically stable.

---

<!--toc:start-->
- [Engineering a thermostable mutation of Cofilin (1-COF)](#engineering-a-thermostable-mutation-of-cofilin-1-cof)
  - [TOOLS](#tools)
  - [GUIDE](#guide)
    - [Automated pipeline](#automated-pipeline)
    - [Auxiliary Code](#auxiliary-code)
      - [Export Principal Protein Atoms](#export-principal-protein-atoms)
      - [How To Add Water](#how-to-add-water)
      - [How To Add Ions](#how-to-add-ions)
  - [Notes from VMD the tutorial](#notes-from-vmd-the-tutorial)
    - [Electrostatics with MSM](#electrostatics-with-msm)
    - [Electrostatics with PME](#electrostatics-with-pme)
<!--toc:end-->

---


## TOOLS

The tools we used are:

- [VMD](https://www.ks.uiuc.edu/Research/vmd/)
- [NAMD](https://www.ks.uiuc.edu/Research/namd/)

## GUIDE

### Automated pipeline

From the repository root, run `poetry install` and make sure `foldx`, `vmd`, `namd3`, and `poetry` are on your `PATH`. Use a CUDA-enabled NAMD build for `-g`.
Then `cd pipeline` and run `bash ./scripts/pipeline.sh --help` for options or `bash ./scripts/pipeline.sh -k 5 -p 4` to scan and process up to five entries.
For `-m`, create `pipeline/sorted_positions.txt` with one entry per line **and a final newline**. Use FoldX mutation codes such as `KA23R`, or join codes with `_` for a combined mutant, as in `KA23R_SA89M`.
Use `bash ./scripts/pipeline.sh -w` to run only the wild-type simulation. This replaces `sorted_positions.txt` with `WT`.
From `pipeline/`, run `bash ./scripts/pipeline.sh -m -k 1 -r 3` to bring the first listed mutation to three 1 ns runs. Add `-l` for 10 ns, and combine it with `-g` to use the 10 ns GPU configuration.
Only postprocessed folders for the selected duration count toward `-r`. New runs continue after the highest suffix in the simulated and postprocessed folders for that duration.
Simulations and analyses are stored in `pipeline/output/simulated/{1_ns,10_ns}/` and `pipeline/output/postprocessed/{1_ns,10_ns}/`. Both durations reuse available ionized inputs from `pipeline/output/preprocessed/`.

Add `-t` to write a report for each newly scheduled run at `pipeline/output/timing/<length>/<mutation>/timing.txt`. The duration and replicate suffixes match the simulation folder, for example `10_ns/WT_1/timing.txt`. Each stage reports elapsed wall time and average and peak usage for its process group. CPU usage is expressed in logical cores, GPU usage in equivalent fully busy GPUs, and memory in MiB. Percentages use the host's logical CPU count and physical RAM, and the total GPU count and VRAM reported by NVIDIA. Host resources are sampled about every 0.25 s and GPU resources about every 1 s. RAM sums resident memory across the stage's processes, which can count shared pages more than once. GPU and VRAM show `N/A` when compatible `nvidia-smi pmon` data is unavailable.

The original inputs and logs for the migrated 10 ns wild-type runs are preserved under `pipeline/output/postprocessed/10_ns/wt-gpu-10ns-8-replicates/`.

`eda/plot_qvalues.py` compares overall Q run means over the final quarter of saved frames. The boxplot outlier rule and WT reference band use two sample standard deviations across runs. Both `--wt-duration {1,10}` and `--mutant-duration {1,10}` are required. Pass mutation names in plot order or omit them to plot all available mutants. Use `--multiple-runs-only` to plot boxes only for variants with at least two usable run means.

`eda/plot_per_residue_q_stats.py` uses the 1 ns results by default and accepts `-l` for 10 ns results or `--postprocessed-dir` to specify another directory. Pass mutation names or omit them to select all mutations. The script uses the final quarter of saved frames and gives each run with finite Q equal weight for that residue.

We present here a step by step guide on what we did.

1. Download the [1-COF](https://www.rcsb.org/structure/1COF) `.pdb` file from the Protein Data Bank;
2. Import `top_all27_prot_lipid.inp` that describes the CHARMM22 force field from a given library;
3. Export the protein atoms and remove noise atoms using the lines in [here](#export-principal-protein-atoms);
4. Write the `.pgn` file to generate the protein structure with the addition of the missing atoms;
5. Run the `.pgn` file by launching `vmd -dispdev text -e cof.pgn` 
6. [Add water to the obtained protein](#how-to-add-water)
7. [Add ions to the obtained water solution](#how-to-add-ions)
8. Run the simulation with namd: `namd +p<threads_num>  <config-file>.conf`
9. Post-process using [analysisMD.tcl](common/analysisMD.tcl) script: `vmd -dispdev text -e analysisMD.tcl -args PSF DCD [TIMESTEP DCDFREQ OUTPUT_DIR STEP TIME_UNIT]`
10. Plot the analysis data with [plot.py](common/plot.py): `python plot.py <path-to-file> | <path-to-directory>`


> To use the plotting script you will need some libraries. The required libraries are in [requirements.txt](common/requirements.txt) and can be installed with pip install -r requirements.txt.
>
> One can create a [python virtual environment](https://docs.python.org/3/library/venv.html) so not to clutter the global pip library.



### Auxiliary Code
#### Export Principal Protein Atoms

Open the target protein in vmd: `vmd 1COF.pdb`

In vmd Plugins --> TkConsole

```
tkcon font 'Courier' 18 # Better readability
set a [atomselect top protein]
$a writepdb cofp.pdb
```

#### How To Add Water

In vmd Plugins --> TkConsole

```
package require solvate
solvate cof.psf cof.pdb -t <dist> -o cof_wb
```

`-t <dist>` is the box padding in Armstrong

> We used a distance of 8Å due to choosing a cutoff distance of 12Å.
> 
> The distance used in the reference paper is 15Å.

#### How To Add Ions

In vmd Plugins --> TkConsole

```
package require autoionize
autoionize -psf cof_wb.psf -pdb cof_wb.pdb -sc 0.1 -o cof_ionized
```

`-sc <concentration>` option neutralizes and dissolves ions 
in order to reach concentration (M)


## Notes from VMD the tutorial

### Electrostatics with MSM

Multilevel Summation Method (MSM) is a useful method for dealing
with electrostatic interactions in a system that does not have fully pe-
riodic boundary conditions along all three dimensions, in other words,
when employing non-periodic or semi-periodic boundaries. 
Although
MSM also supports fully periodic boundary conditions, the Particle
Mesh Ewald (PME) method discussed in Section 1.5 is more efficient
for smaller periodic systems, such as ubiquitin simulated in a water
box. In the present simulation involving a water sphere, MSM is the
best alternative for electrostatics.

MSM uses particle meshes, similar to PME, arranged as 3-D grids for
evaluating long-range electrostatic interactions. 
Charges are assigned
to nearby grid points, and the interaction of these gridded charges
result in gridded potentials that are interpolated back to the atoms
to determine the long-range atomic forces. 
Unlike PME which uses
a single grid resolution, MSM uses a nesting of grids having coarser
resolution at each successive “level” in real space for resolving the
long-ranged tail of the 1/r Coulomb potential. 
Rather than evaluating the Ewald sum as PME does, MSM uses a continued splitting of the interaction potential and performs interpolation from these
nested grid levels.

- MSM: indicates whether or not the simulation uses the Multilevel
Summation Method; uses values yes and no.

- MSMGridSpacing: The grid spacing between the finest level grid
points determines, in part, the accuracy and efficiency of MSM.
According to an error versus cost analysis, the optimal value is for
the grid spacing to be a bit larger than the average interatomic
spacing; since the performance is extremely sensitive to the grid
spacing, it is best to leave this parameter set to its default value
of 2.5Å.

- MSMxmin, MSMxmax, MSMymin, MSMymax, MSMzmin, MSMzmax: For
non-periodic simulation, MSM needs to know the expected max-
imum and minimum coordinates so as to establish grids that will
contain all atoms throughout the entire simulation. To keep the
atoms from leaving the simulated space, it might be necessary
to use a restraining potential, such as the spherical boundary
restraints used for the water sphere simulation.

Additional MSM parameters that further control accuracy and per-
formance are documented in the [NAMD User’s Guide](https://www.ks.uiuc.edu/Research/namd/3.0.2/ug/).


### Electrostatics with PME

Particle Mesh Ewald (PME) is a useful method for dealing with elec-
trostatic interactions in a system when periodic boundary conditions
are present. The Ewald sum is an efficient way of calculating long
range forces in a periodic system. The particle mesh is a 3-D grid
created in the system over which the system charge is distributed.
From this charge, potentials and forces on atoms in the system are
determined. As a result, your grid size should be chosen such that
it is fine enough to accurately represent the configuration of your
system.

- PME: indicates whether or not the simulation uses the Particle
Mesh Ewald Sum method; uses values yes and no.

- PMEGridSpacing: sets the minimum ratio between the number
of PME grid points along each cellBasisVector and the phys-
ical dimensions. 
Since the grid will replicate the charge distri-
bution in your system, PMEGridSpacing should be chosen to be
large enough so that the grid spacing accurately reproduces your
charge distribution. However, it should not be so large that it
will slow down your simulation to provide unnecessary precision.
Typically, a grid density of slightly more than 1/Å is a good
choice to reproduce charge distribution in biological systems,
where the closest atoms have a bond separation on the order
of 1 Å. 
This corresponds to a PMEGridSpacing of 1.0. NAMD
will then automatically set the PME grid sizes (see below) such
that there is always less than 1.0 Å between grid points and the
sizes contain only small prime factors (e.g. 2, 3, and 5).


Alternatively, one can define the PME grid sizes manually, using
PMEGridSizeX, PMEGridSizeY, and PMEGridSizeZ. 
These set the size
of the PME grid along cellBasisVector1, 2 and 3, respectively
(not the x, y, and z directions as implied). 
For speed in computing
Fast Fourier Transforms, PMEGridSizeX should be chosen so that it
can be factorized by 2, 3, or 5. 
If your cellBasisVector1 = (60,
0, 0), a good choice for PMEGridSizeX might be 64, since 60 Å /
64 = 0.9375 Å and 64 = 26. 
Note that since cellBasisVector is
defined with slightly different values in each direction, the size of the
mesh spacing (in length) will be different in each direction.
Note also that when using the PME method, the command cutoff
dictates the separation between long and short range forces for the
method; it does not simply turn off interactions.

[^1]: <!--TODO: add doi--->
