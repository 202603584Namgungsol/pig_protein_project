import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

output = Path("results")

with open(output / "extended_summary.csv") as f:
    summary = list(csv.DictReader(f))

with open(output / "extended_analysis.csv") as f:
    details = list(csv.DictReader(f))

enzymes = [
    "Trypsin", "Chymotrypsin",
    "Glu-C", "Lys-C", "Asp-N"
]

genes = ["RYR1", "PRKAG3", "MSTN", "CAPN1"]

lookup = {
    (r["gene"], r["enzyme"]): r
    for r in summary
}

def save(name):
    plt.tight_layout()
    plt.savefig(output / name, dpi=300)
    plt.close()
    print("Saved:", name)

# Graph 1
rates = [
    float(lookup[("ALL", e)]["change_rate_percent"])
    for e in enzymes
]

plt.figure(figsize=(9, 5))
bars = plt.bar(enzymes, rates, color="steelblue")

for bar, rate in zip(bars, rates):
    plt.text(
        bar.get_x() + bar.get_width()/2,
        rate + 0.5,
        f"{rate:.2f}%",
        ha="center"
    )

plt.ylabel("Cleavage pattern change rate (%)")
plt.title("Cleavage Pattern Changes Across 114 Variants")
plt.ylim(0, max(rates) + 6)
save("extended_change_rate.png")

# Graph 2
matrix = np.array([
    [
        float(lookup[(g, e)]["change_rate_percent"])
        for e in enzymes
    ]
    for g in genes
])

plt.figure(figsize=(10, 5))
plt.imshow(matrix, cmap="Blues", aspect="auto",
           vmin=0, vmax=50)

plt.colorbar(label="Change rate (%)")
plt.xticks(range(len(enzymes)), enzymes)

plt.yticks(
    range(len(genes)),
    ["RYR1 (n=69)", "PRKAG3 (n=19)",
     "MSTN (n=6)", "CAPN1 (n=20)"]
)

for i in range(len(genes)):
    for j in range(len(enzymes)):
        plt.text(
            j, i, f"{matrix[i,j]:.1f}%",
            ha="center", va="center",
            color="white" if matrix[i,j] > 25 else "black"
        )

plt.title("Protein-Specific Cleavage Pattern Changes")
save("extended_heatmap.png")

# Graph 3
lost = [
    int(lookup[("ALL", e)]["lost_sites_total"])
    for e in enzymes
]

gained = [
    int(lookup[("ALL", e)]["gained_sites_total"])
    for e in enzymes
]

x = np.arange(len(enzymes))

plt.figure(figsize=(9, 5))
plt.bar(x-0.18, lost, 0.36,
        label="Lost sites", color="indianred")
plt.bar(x+0.18, gained, 0.36,
        label="Gained sites", color="steelblue")

plt.xticks(x, enzymes)
plt.ylabel("Number of cleavage site changes")
plt.title("Loss and Gain of Cleavage Sites")
plt.legend()
save("extended_lost_gained.png")

# Graph 4
plt.figure(figsize=(10, 5))

for i, enzyme in enumerate(enzymes):
    changes = [
        int(r["local_length_change"])
        for r in details
        if r["enzyme"] == enzyme
        and int(r["changed"]) == 1
    ]

    plt.scatter(
        [i] * len(changes),
        changes,
        alpha=0.65,
        s=45
    )

plt.axhline(0, color="gray", linestyle="--")
plt.xticks(range(len(enzymes)), enzymes)
plt.ylabel("Local peptide length change (aa)")
plt.title("Local Peptide Length Changes")
save("extended_local_length.png")

print("All 4 extended graphs saved successfully.")
