from Bio import SeqIO


def read_protein(file_path):
    record = SeqIO.read(file_path, "fasta")
    return str(record.seq)


def mutate_protein(sequence, position, original, replacement):
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"

    if len(original) != 1 or original not in amino_acids:
        raise ValueError("Invalid original amino acid")

    if len(replacement) != 1 or replacement not in amino_acids:
        raise ValueError("Invalid replacement amino acid")

    index = position - 1

    if position < 1 or position > len(sequence):
        raise ValueError("Invalid mutation position")

    if sequence[index] != original:
        raise ValueError("Original amino acid mismatch")

    mutated = sequence[:index] + replacement + sequence[index + 1:]

    return mutated


from pyteomics import parser


ENZYME_RULES = {
    "Trypsin": "trypsin",
    "Chymotrypsin": "chymotrypsin high specificity",
    "Glu-C": "glutamyl endopeptidase",
    "Lys-C": "lysc",
    "Asp-N": "asp-n"
}


def digest_protein(sequence, enzyme):
    if enzyme not in ENZYME_RULES:
        raise ValueError("Unknown enzyme")

    rule = ENZYME_RULES[enzyme]
    peptides = []

    for start, peptide in parser.icleave(
        sequence, rule, missed_cleavages=0
    ):
        record = {
            "start": start + 1,
            "end": start + len(peptide),
            "sequence": peptide,
            "length": len(peptide)
        }

        peptides.append(record)

    return peptides


def get_cleavage_sites(peptides):
    sites = set()

    for peptide in peptides[:-1]:
        sites.add(peptide["end"])

    return sites


from pyteomics import mass


def calculate_peptide_mass(sequence):
    return mass.calculate_mass(sequence=sequence)
