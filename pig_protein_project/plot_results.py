import csv
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

with open("results/cleavage_summary.csv") as f:
    summary = list(csv.DictReader(f))

with open("results/peptide_details.csv") as f:
    details = list(csv.DictReader(f))

with open("results/sensitivity.csv") as f:
    sensitivity = list(csv.DictReader(f))

enzymes = []
normal_counts = []
mutant_counts = []
normal_lengths = []
mutant_lengths = []

for row in summary:
    if row["protein"] == "Normal":
        enzymes.append(row["enzyme"])
        normal_counts.append(int(row["peptide_count"]))
        normal_lengths.append(float(row["mean_length"]))
    else:
        mutant_counts.append(int(row["peptide_count"]))
        mutant_lengths.append(float(row["mean_length"]))

x = list(range(len(enzymes)))
left = []
right = []

for i in x:
    left.append(i - 0.2)
    right.append(i + 0.2)

plt.figure(figsize=(9, 5))
plt.bar(left, normal_counts, width=0.4, label="Normal")
plt.bar(right, mutant_counts, width=0.4, label="R615C")
plt.xticks(x, enzymes)
plt.ylabel("Peptide count")
plt.title("Peptide Count by Enzyme")
plt.legend()
plt.tight_layout()
plt.savefig("results/cleavage_plot.png", dpi=200)
plt.close()

plt.figure(figsize=(9, 5))
plt.bar(left, normal_lengths, width=0.4, label="Normal")
plt.bar(right, mutant_lengths, width=0.4, label="R615C")
plt.xticks(x, enzymes)
plt.ylabel("Mean peptide length (aa)")
plt.title("Mean Peptide Length by Enzyme")
plt.legend()
plt.tight_layout()
plt.savefig("results/length_plot.png", dpi=200)
plt.close()

normal_masses = []
mutant_masses = []

for enzyme in enzymes:
    normal_group = []
    mutant_group = []

    for row in details:
        if row["enzyme"] == enzyme:
            if row["protein"] == "Normal":
                normal_group.append(float(row["mass_da"]))
            else:
                mutant_group.append(float(row["mass_da"]))

    normal_masses.append(normal_group)
    mutant_masses.append(mutant_group)

plt.figure(figsize=(10, 6))

plt.boxplot(
    normal_masses,
    positions=left,
    widths=0.3,
    patch_artist=True,
    boxprops={"facecolor": "skyblue"},
    manage_ticks=False
)

plt.boxplot(
    mutant_masses,
    positions=right,
    widths=0.3,
    patch_artist=True,
    boxprops={"facecolor": "salmon"},
    manage_ticks=False
)

from matplotlib.patches import Patch

plt.legend(handles=[
    Patch(facecolor="skyblue", label="Normal"),
    Patch(facecolor="salmon", label="R615C")
])

plt.xticks(x, enzymes)
plt.ylabel("Peptide mass (Da)")
plt.yscale("log")
plt.title("Peptide Mass Distribution")
plt.tight_layout()
plt.savefig("results/mass_plot.png", dpi=200)
plt.close()

rates = []

for row in sensitivity:
    rates.append(float(row["sensitivity_percent"]))

plt.figure(figsize=(9, 5))
plt.bar(enzymes, rates)
plt.ylim(0, 100)
plt.ylabel("Cleavage pattern change (%)")
plt.title("Sensitivity Across 10 Hypothetical Mutations")

for i in range(len(rates)):
    plt.text(i, rates[i] + 2, str(rates[i]) + "%",
             ha="center")

plt.tight_layout()
plt.savefig("results/sensitivity_plot.png", dpi=200)
plt.close()

print("All 4 graphs saved successfully.")
