import json
from pathlib import Path
from urllib.request import Request, urlopen

folder = Path("data/ensembl")
genes = ["RYR1", "PRKAG3", "MSTN"]

for gene in genes:
    with open(folder / (gene + "_lookup.json")) as f:
        info = json.load(f)

    canonical = info["canonical_transcript"].split(".")[0]

    transcript = next(
        t for t in info["Transcript"]
        if t["id"] == canonical
    )

    protein_id = transcript["Translation"]["id"]

    request = Request(
        "https://rest.ensembl.org/sequence/id/"
        + protein_id + "?type=protein",
        headers={"Accept": "application/json"}
    )

    with urlopen(request, timeout=120) as response:
        data = json.load(response)

    sequence = data["seq"]

    with open(folder / (gene + ".fasta"), "w") as f:
        f.write(">" + protein_id + " " + gene + "\n")
        for i in range(0, len(sequence), 60):
            f.write(sequence[i:i+60] + "\n")

    print("Gene:", gene)
    print("Transcript:", canonical)
    print("Protein ID:", protein_id)
    print("Protein length:", len(sequence))
    print("Sequence saved.")
    print("--------------------")

print("All sequences downloaded.")
