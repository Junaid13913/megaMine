"""Compounds that the drug vocabulary recognises but that are not cancer therapies in a patient report
(amino acids, metabolites, nutrients, ions, lab reagents). Used only to filter patient (MAF) reports;
extraction itself is unchanged. The B6 analysis uses the same core list (benchmarks/b6_postprocess.py)."""

NON_THERAPEUTIC = {
    # amino acids
    "alanine", "arginine", "asparagine", "aspartic acid", "aspartate", "cysteine", "glutamine", "glutamic acid",
    "glutamate", "glycine", "histidine", "isoleucine", "leucine", "lysine", "methionine", "phenylalanine",
    "proline", "serine", "threonine", "tryptophan", "tyrosine", "valine",
    # nutrients, ions, solvents
    "glucose", "oxygen", "water", "sodium", "potassium", "calcium", "magnesium", "chloride", "sodium chloride",
    "vitamin e", "vitamin c", "vitamin d", "ascorbic acid", "folic acid", "iron", "zinc",
    # metabolites and reagents
    "triphosphate", "adenosine", "adenosine triphosphate", "atp", "glutathione", "nad", "nadh", "lactate",
    "pyruvate", "cholesterol", "albumin human", "albumin", "ethanol", "dimethyl sulfoxide", "dmso",
}


def is_non_therapeutic(drug) -> bool:
    return str(drug or "").strip().lower() in NON_THERAPEUTIC
