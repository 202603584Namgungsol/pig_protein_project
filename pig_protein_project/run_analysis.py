import csv

from cleavage_tools import read_protein
from cleavage_tools import mutate_protein
from cleavage_tools import digest_protein
from cleavage_tools import get_cleavage_sites
from cleavage_tools import calculate_peptide_mass
from cleavage_tools import ENZYME_RULES

normal = read_protein("data/pig_RYR1.fasta")
mutant = mutate_protein(normal, 615, "R", "C")

summary = []
details = []

for enzyme in ENZYME_RULES:
    for name, sequence in [("Normal", normal), ("R615C", mutant)]:

        peptides = digest_protein(sequence, enzyme)
        sites = get_cleavage_sites(peptides)

        total_length = 0
        total_mass = 0

        for peptide in peptides:
            peptide_mass = calculate_peptide_mass(
                peptide["sequence"]
            )

            total_length += peptide["length"]
            total_mass += peptide_mass

            details.append({
                "enzyme": enzyme,
                "protein": name,
                "start": peptide["start"],
                "end": peptide["end"],
                "sequence": peptide["sequence"],
                "length": peptide["length"],
                "mass_da": round(peptide_mass, 4)
            })

        summary.append({
            "enzyme": enzyme,
            "protein": name,
            "peptide_count": len(peptides),
            "cleavage_count": len(sites),
            "mean_length": round(total_length / len(peptides), 4),
            "mean_mass_da": round(total_mass / len(peptides), 4)
        })

with open("results/cleavage_summary.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=summary[0].keys())
    writer.writeheader()
    writer.writerows(summary)

with open("results/peptide_details.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=details[0].keys())
    writer.writeheader()
    writer.writerows(details)

print("Summary rows:", len(summary))
print("Peptide rows:", len(details))
print("CSV files saved successfully.")
