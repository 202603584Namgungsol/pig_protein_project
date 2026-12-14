import json
import time
from pathlib import Path
from urllib.request import Request, urlopen

folder = Path("data/ensembl")
genes = ["RYR1", "PRKAG3", "MSTN"]

for gene in genes:
    print("\nProcessing:", gene, flush=True)

    with open(folder / (gene + "_missense.json")) as f:
        variants = json.load(f)

    with open(folder / (gene + "_lookup.json")) as f:
        info = json.load(f)

    canonical = info["canonical_transcript"].split(".")[0]

    print("Canonical transcript:", canonical)

    ids = list(dict.fromkeys(v["id"] for v in variants))
    results = []

    for i in range(0, len(ids), 20):
        batch = ids[i:i+20]

        request = Request(
            "https://rest.ensembl.org/vep/sus_scrofa/id",
            data=json.dumps({"ids": batch}).encode(),
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json"
            }
        )

        with urlopen(request, timeout=240) as response:
            data = json.load(response)

        results.extend(data)

        print("Processed:", min(i+20, len(ids)),
              "/", len(ids), flush=True)

        time.sleep(1)

    with open(folder / (gene + "_vep.json"), "w") as f:
        json.dump(results, f, indent=2)

    matched = set()

    for v in results:
        for t in v.get("transcript_consequences", []):
            if (
                t.get("transcript_id") == canonical
                and "missense_variant" in
                t.get("consequence_terms", [])
            ):
                matched.add(v.get("id"))

    print("Requested variants:", len(ids))
    print("Returned records:", len(results))
    print("Canonical missense IDs:", len(matched))

print("\nVEP collection completed.")
