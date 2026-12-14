import csv
from pathlib import Path
from cleavage_tools import (
    read_protein,
    mutate_protein,
    digest_protein,
    get_cleavage_sites,
    calculate_peptide_mass,
    ENZYME_RULES
)

genes = ["RYR1", "PRKAG3", "MSTN", "CAPN1"]
folder = Path("data/ensembl")
output = Path("results")
output.mkdir(exist_ok=True)

with open("data/validated_mutations.csv") as f:
    variants = list(csv.DictReader(f))

sequences = {
    gene: read_protein(folder / (gene + ".fasta"))
    for gene in genes
}

def summarize(peptides, sequence):
    assert "".join(p["sequence"] for p in peptides) == sequence

    count = len(peptides)
    mean_length = sum(p["length"] for p in peptides) / count
    mean_mass = sum(
        calculate_peptide_mass(p["sequence"])
        for p in peptides
    ) / count

    return count, mean_length, mean_mass

def local_peptide(peptides, position):
    return next(
        p for p in peptides
        if p["start"] <= position <= p["end"]
    )

rows = []

for gene in genes:
    print("Analyzing:", gene, flush=True)

    sequence = sequences[gene]
    gene_variants = [
        v for v in variants if v["gene"] == gene
    ]

    for enzyme in ENZYME_RULES:
        normal = digest_protein(sequence, enzyme)
        normal_sites = get_cleavage_sites(normal)

        n_count, n_length, n_mass = summarize(
            normal, sequence
        )

        for v in gene_variants:
            pos = int(v["position"])

            mutated = mutate_protein(
                sequence, pos,
                v["original"], v["replacement"]
            )

            assert len(sequence) == len(mutated)
            assert sum(
                a != b for a, b in zip(sequence, mutated)
            ) == 1

            altered = digest_protein(mutated, enzyme)
            altered_sites = get_cleavage_sites(altered)

            lost = normal_sites - altered_sites
            gained = altered_sites - normal_sites

            m_count, m_length, m_mass = summarize(
                altered, mutated
            )

            n_local = local_peptide(normal, pos)
            m_local = local_peptide(altered, pos)

            n_local_mass = calculate_peptide_mass(
                n_local["sequence"]
            )
            m_local_mass = calculate_peptide_mass(
                m_local["sequence"]
            )

            assert m_count - n_count == len(gained) - len(lost)

            rows.append({
                "gene": gene,
                "protein_id": v["protein_id"],
                "rs_ids": v["rs_ids"],
                "mutation": v["mutation_id"],
                "enzyme": enzyme,
                "changed": int(bool(lost or gained)),
                "lost_count": len(lost),
                "gained_count": len(gained),
                "lost_sites": ";".join(map(str, sorted(lost))),
                "gained_sites": ";".join(map(str, sorted(gained))),
                "normal_count": n_count,
                "mutant_count": m_count,
                "count_change": m_count - n_count,
                "normal_mean_length": round(n_length, 4),
                "mutant_mean_length": round(m_length, 4),
                "normal_mean_mass": round(n_mass, 4),
                "mutant_mean_mass": round(m_mass, 4),
                "normal_local_sequence": n_local["sequence"],
                "mutant_local_sequence": m_local["sequence"],
                "normal_local_length": n_local["length"],
                "mutant_local_length": m_local["length"],
                "local_length_change": m_local["length"] - n_local["length"],
                "normal_local_mass": round(n_local_mass, 4),
                "mutant_local_mass": round(m_local_mass, 4),
                "local_mass_change": round(m_local_mass - n_local_mass, 4)
            })

        print(enzyme, "completed:", len(gene_variants))

assert len(rows) == len(variants) * len(ENZYME_RULES)

with open(output / "extended_analysis.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

print("--------------------")
print("Total proteins:", len(genes))
print("Total variants:", len(variants))
print("Total enzymes:", len(ENZYME_RULES))
print("Total analysis rows:", len(rows))
print("All consistency checks passed.")
print("Analysis completed successfully.")
