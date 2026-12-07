# Selection criteria

| Decision criterion | Distinct mutant variants | Simulations |
| --- | ---: | ---: |
| FoldX | 59 | 72 |
| Combined from best Q-value | 6 | 6 |
| RMSF | 9 | 12 |
| Alignment with homologous sequences | 2 | 2 |
| FireProt | 5 | 14 |
| WT | 0 | 14 |
| **Total** | **81** | **120** |

| Substitutions per mutant | Distinct mutant variants | Simulations |
| --- | ---: | ---: |
| Single | 42 | 54 |
| Double | 19 | 25 |
| Triple | 18 | 23 |
| More than three | 2 | 4 |
| **Total for mutants** | **81** | **106** |

| Simulation duration | Simulations including WT |
| --- | ---: |
| 1 ns | 109 |
| 10 ns | 11 |
| **Total** | **120** |

The counts pool both durations. Each mutant variant is counted once, and each completed replicate counts as a separate simulation. The WT total includes six 1 ns runs, including the standalone run in `wt/output_1ns_300k/`, and eight 10 ns runs. The interrupted 1 ns attempt `WT_5` ended at about 0.59 ns and is excluded.

## FoldX

### RepairPDB
From the FoldX website:

First it looks for all Asn, Gln and His residues and flips them by 180 degrees. This is done to prevent incorrect rotamer assignment in the structure due to the fact that the electron density of Asn and Gln carboxamide groups is almost symmetrical and the correct placement can only be discerned by calculating the interactions with the surrounding atoms. The same applies to His. We do a small optimization of the side chains to eliminate small VanderWaals’ clashes. This way we will prevent moving side chains in the final step. We identify the residues that have very bad energies and we mutate them and their neighbours to themselves exploring different rotamer combinations to find new energy minima.

### PositionScan
From the FoldX website:

First it mutates the selected position to Ala and annotates all neighbour residues; then it mutates the WT residue to itself, and then the neighbours to themselves followed each time by the WT residue to itself. In this way we ensure that when we mutate we will not move any residue that has not been moved in the WT reference. Once this is done, the new WT reference is mutated at the selected position to the target amino acids. To prevent problems, neighbour side chains are only optimized when creating the WT reference after self- mutation, but not when making the individual mutants unless we select a new rotamer for the neighbour.

### Single-point mutations
These were selected because they were the top 30 (22-nd excluded) FoldX mutations for $\Delta \Delta G$.

KA23R, SA89M, LA112F, GA139F, GA139P, GA139M, SA89L, GA139Y, TA87I, TA117L, VA95P, VA132L, SA137L, PA94D, TA44L, AA9N, TA117I, KA23G, SA104V, TA87L, AA15F, SA103F, VA40R, SA103Y, AA65M, VA95E, SA49R, DA91P, DA51W


### Double and triple-point mutations

These were selected because FoldX ranked the relative single-point mutations as having the lowest $\Delta \Delta G$:

- Doubles: KA23R_SA89M, KA23R_LA112F, KA23R_GA139F, KA23R_GA139P, SA89M_LA112F, SA89M_GA139F, SA89M_GA139P, LA112F_GA139F, LA112F_GA139P, TA44L_PA94D, TA44L_LA112F, TA44L_GA139M, TA44L_GA139Y, PA94D_LA112F, PA94D_GA139M, PA94D_GA139Y, LA112F_GA139M, LA112F_GA139Y
- Triples: KA23R_SA89M_LA112F, KA23R_SA89M_GA139F, KA23R_SA89M_GA139P, KA23R_LA112F_GA139F, KA23R_LA112F_GA139P, TA44L_PA94D_LA112F, TA44L_PA94D_GA139M, TA44L_PA94D_GA139Y, TA44L_LA112F_GA139M, TA44L_LA112F_GA139Y, PA94D_LA112F_GA139M, PA94D_LA112F_GA139Y

## Combined from best Q-value

- Doubles: AA15F_TA117I
- Triples: TA44L_LA112F_VA132L, TA44L_VA95P_LA112F, TA44L_TA87I_LA112F, TA44L_VA132L_GA139M, TA44L_VA95P_GA139M

## RMSF

With the Root Mean Square Fluctuation, the following measure is considered:
$$
\operatorname{RMSF}_i =
\sqrt{\frac{1}{N}\sum_{t=1}^{N}
\|\mathbf r_i(t)-\overline{\mathbf r}_i\|^2}
$$

where \mathbf{r}_i(t) is the position of particle $i$ at time $t$, and $N$ is the total number of timesteps considered in a simulation. Observing this measure, it was clear that the portion between $\beta4$ and $\beta5$ was the one with the highest RMSF. Consequently, the following mutations were attempted:

 - NA74P_NA76G_EA77L (connective section made hydrophobic)
 - NA74D, NA74P, NA76G, EA77D (best mutations for FoldX on the connection)
 - EA72P, YA71F, KA79W, RA80F (best mutations for FoldX right outside the connection points)


## Alignment with homologous sequences
Actophorin, is a protein belonging to the same ADF/cofilin family (same function, but it belongs to an amoeba). Its thermostability was increased in this paper [https://pmc.ncbi.nlm.nih.gov/articles/PMC8996146/] and we tried to align it to the WT and to the mutated, i.e. ACTO-2.

The alignment was computed using Biopython with:
- Algorithm: global pairwise alignment, using wild-type actophorin as the reference for the three sequences.
- Substitution matrix: BLOSUM62.
- Gap opening penalty: −10.
- Gap extension penalty: −0.5.

11 mutations were already present and 7 were to be added.

Selected mutations:
NA113D, LA29I.

## FireProt

FireProt considers both the outputs of FoldX to assess the energetic difference of the mutations, as well as the evolutionary compatibility: is the new proposed amino-acid more frequent among homologous proteins?
The low-risk energetic group excludes whatever is not observed in homologous sequence alignment.
The combined group aggregated the results of both type of analysis.
DA18E was chosen as a single-point mutation extracted from the low-risk energy group.

Selected mutations: DA18E, VA115I, DA130E, AA9N_DA18E_TA87M_SA89I (low-risk energy), AA9N_DA18E_LA29I_AA35D_NA76G_SA81N_TA87M_SA89I_VA95I_RA96K_VA115I_SA116A_VA119I_DA130E (low-risk combined)

