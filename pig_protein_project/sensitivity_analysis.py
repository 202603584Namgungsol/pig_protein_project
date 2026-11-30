import csv

from cleavage_tools import read_protein
from cleavage_tools import mutate_protein
from cleavage_tools import digest_protein
from cleavage_tools import get_cleavage_sites
from cleavage_tools import ENZYME_RULES

normal = read_protein("data/pig_RYR1.fasta")

with open("data/mutations.csv", "r") as f:
    mutations = list(csv.DictReader(f))

details = []
summary = []

for enzyme in ENZYME_RULES:
    normal_sites = get_cleavage_sites(
        digest_protein(normal, enzyme)
    )

    changed_count = 0
    total_count = 0

    for mutation in mutations:
        mutant = mutate_protein(
            normal,
            int(mutation["position"]),
            mutation["original"],
            mutation["replacement"]
        )

        mutant_sites = get_cleavage_sites(
            digest_protein(mutant, enzyme)
        )

        lost = sorted(normal_sites - mutant_sites)
        gained = sorted(mutant_sites - normal_sites)

        changed = normal_sites != mutant_sites

        details.append({
            "enzyme": enzyme,
            "mutation": mutation["mutation_id"],
            "type": mutation["type"],
            "lost_sites": lost,
            "new_sites": gained,
            "changed": changed
        })

        if mutation["type"] == "hypothetical":
            total_count += 1

            if changed:
                changed_count += 1

    sensitivity = changed_count / total_count * 100

    summary.append({
        "enzyme": enzyme,
        "changed_count": changed_count,
        "total_count": total_count,
        "sensitivity_percent": sensitivity
    })

    print(enzyme, changed_count, "/", total_count,
          "=", sensitivity, "%")

with open("results/mutation_details.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=details[0].keys())
    writer.writeheader()
    writer.writerows(details)

with open("results/sensitivity.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=summary[0].keys())
    writer.writeheader()
    writer.writerows(summary)

print("CSV files saved successfully.")
