import json
import csv
from pathlib import Path
from Bio import SeqIO

folder = Path("data/ensembl")
genes = ["RYR1", "PRKAG3", "MSTN", "CAPN1"]
amino_acids = "ACDEFGHIKLMNPQRSTVWY"

rows = {}

for gene in genes:
    with open(folder / (gene + "_lookup.json")) as f:
        info = json.load(f)

    canonical = info["canonical_transcript"].split(".")[0]

    record = SeqIO.read(folder / (gene + ".fasta"), "fasta")
    sequence = str(record.seq)

    with open(folder / (gene + "_vep.json")) as f:
        variants = json.load(f)

    before = len(rows)
    rejected = 0
    duplicates = 0

    for v in variants:
        for t in v.get("transcript_consequences", []):
            if t.get("transcript_id") != canonical:
                continue

            if "missense_variant" not in t.get("consequence_terms", []):
                continue

            aa = t.get("amino_acids", "").split("/")
            pos = t.get("protein_start")

            if (
                len(aa) != 2
                or any(len(a) != 1 or a not in amino_acids for a in aa)
                or aa[0] == aa[1]
                or not isinstance(pos, int)
                or pos != t.get("protein_end")
                or not 1 <= pos <= len(sequence)
                or sequence[pos-1] != aa[0]
                or not v.get("id")
            ):
                rejected += 1
                continue

            original, replacement = aa
            key = (gene, pos, original, replacement)

            if key in rows:
                rows[key]["rs_ids"].add(v["id"])
                duplicates += 1
                continue

            rows[key] = {
                "gene": gene,
                "transcript_id": canonical,
                "protein_id": record.id,
                "rs_ids": {v["id"]},
                "mutation_id": original + str(pos) + replacement,
                "position": pos,
                "original": original,
                "replacement": replacement,
                "source": "Ensembl VEP"
            }

    print("Gene:", gene)
    print("Validated variants:", len(rows) - before)
    print("Rejected:", rejected)
    print("Duplicates:", duplicates)
    print("--------------------")

fields = [
    "gene", "transcript_id", "protein_id",
    "rs_ids", "mutation_id", "position",
    "original", "replacement", "source"
]

with open("data/validated_mutations.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()

    for row in rows.values():
        row["rs_ids"] = ";".join(sorted(row["rs_ids"]))
        writer.writerow(row)

print("Total validated variants:", len(rows))
print("CSV saved successfully.")
