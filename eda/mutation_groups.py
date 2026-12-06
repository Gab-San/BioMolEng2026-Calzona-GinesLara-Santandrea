AMINO_ACID_CLASSES = {
    "hydrophobic": "AFGILMPVW",
    "hydrophilic (polar uncharged)": "CNQSTY",
    "acidic": "DE",
    "basic": "HKR",
}
CLASS_BY_AMINO_ACID = {
    amino_acid: family
    for family, amino_acids in AMINO_ACID_CLASSES.items()
    for amino_acid in amino_acids
}


STRUCTURAL_REGIONS = (  # Figure 1B, inclusive. β2 takes precedence at residue 33.
    ("α1", 10, 21), ("α2", 50, 55), ("α3", 95, 111), ("α4", 129, 137),
    ("β1", 7, 9), ("β2", 27, 33), ("β3", 38, 45),
    ("β4", 63, 73), ("β5", 78, 89), ("β6", 117, 121),
    ("reverse turn III", 33, 36), ("open reverse turn I", 58, 61), ("reverse turn I", 90, 93),
)


def residue_region(position):
    return next((region for region, start, end in STRUCTURAL_REGIONS if start <= position <= end), "rest")


def mutation_family(mutation, *, group_by="class"):
    substitutions = mutation.split("_")
    if group_by == "region":
        positions = [int(substitution[2:-1]) for substitution in substitutions]
        classes = {residue_region(position) for position in positions}
    else:
        classes = {CLASS_BY_AMINO_ACID[substitution[-1]] for substitution in substitutions}
    return next(iter(classes)) if len(classes) == 1 else "mixed"
