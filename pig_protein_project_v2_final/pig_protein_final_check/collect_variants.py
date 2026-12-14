import json
import time
from pathlib import Path
from urllib.request import Request, urlopen

BASE = "https://rest.ensembl.org"
GENES = ["RYR1", "PRKAG3", "MSTN"]

folder = Path("data/ensembl")
folder.mkdir(parents=True, exist_ok=True)

def fetch(path):
    request = Request(
        BASE + path,
        headers={"Accept": "application/json"}
    )
    with urlopen(request, timeout=120) as response:
        return json.load(response)

total = 0

for gene in GENES:
    print("\nCollecting:", gene, flush=True)

    try:
        info = fetch(
            "/lookup/symbol/sus_scrofa/"
            + gene + "?expand=1"
        )

        gene_id = info["id"]

        variants = fetch(
            "/overlap/id/" + gene_id
            + "?feature=variation"
        )

        missense = [
            v for v in variants
            if v.get("consequence_type")
            == "missense_variant"
        ]

        for name, data in [
            ("lookup", info),
            ("variants", variants),
            ("missense", missense)
        ]:
            path = folder / (gene + "_" + name + ".json")
            with open(path, "w") as f:
                json.dump(data, f, indent=2)

        print("Gene ID:", gene_id)
        print("Total variants:", len(variants))
        print("Missense candidates:", len(missense))

        total += len(missense)

    except Exception as e:
        print("ERROR:", gene, str(e))

    time.sleep(1)

print("\nTotal missense candidates:", total)
