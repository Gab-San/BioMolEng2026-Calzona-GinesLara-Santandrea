# Selection criteria
## Alignment with homologous sequences
Actophorin, is a protein belonging to the same ADF/cofilin family (same function, but it belongs to an amoeba). Its thermostability was increased in this paper [https://pmc.ncbi.nlm.nih.gov/articles/PMC8996146/] and we tried to align it to the WT and to the mutated, i.e. ACTO-2.

The alignment was computed using Biopython with:
- Algorithm: global pairwise alignment, using wild-type actophorin as the reference for the three sequences.
- Substitution matrix: BLOSUM62.
- Gap opening penalty: −10.
- Gap extension penalty: −0.5.

11 mutations were already present and 7 were to be added.
The same mutations were performed as single-points:
NA113D, LA29I.

## FireProt

FireProt considers both the outputs of FoldX to assess the energetic difference of the mutations, as well as the evolutionary compatibility: is the new proposed amino-acid more frequent among homologous proteins?
The low-risk energetic group excludes whatever is not observed in homologous sequence alignment.
The combined group aggregated the results of both type of analysis.
DA18E was chosen as a single-point mutation extracted from the low-risk energy group.

Selected mutations: DA18E, AA9N_DA18E_TA87M_SA89I (low-risk energy), AA9N_DA18E_LA29I_AA35D_NA76G_SA81N_TA87M_SA89I_VA95I_RA96K_VA115I_SA116A_VA119I_DA130E (low-risk combined)

# KNN

Selected mutations:
TA44L_LA112F_VA132L
TA44L_TA87I_LA112F
TA44L_VA132L_GA139M
TA44L_VA95P_GA139M
TA44L_VA95P_LA112F