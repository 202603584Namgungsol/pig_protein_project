import csv
from collections import defaultdict

with open("results/extended_analysis.csv") as f:
    data = list(csv.DictReader(f))

groups = defaultdict(list)

for row in data:
    groups[("ALL", row["enzyme"])].append(row)
    groups[(row["gene"], row["enzyme"])].append(row)

results = []

for (gene, enzyme), rows in groups.items():
    total = len(rows)
    changed = sum(int(r["changed"]) for r in rows)
    lost = sum(int(r["lost_count"]) for r in rows)
    gained = sum(int(r["gained_count"]) for r in rows)

    rate = changed / total * 100

    results.append({
        "gene": gene,
        "enzyme": enzyme,
        "total_variants": total,
        "changed_variants": changed,
        "unchanged_variants": total - changed,
        "change_rate_percent": round(rate, 4),
        "lost_sites_total": lost,
        "gained_sites_total": gained
    })

    print(
        gene, enzyme,
        str(changed) + "/" + str(total),
        "=", round(rate, 2), "%",
        "| Lost:", lost,
        "| Gained:", gained
    )

assert len(data) == 570
assert len(results) == 25

with open("results/extended_summary.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(results[0]))
    writer.writeheader()
    writer.writerows(results)

print("Summary saved successfully.")
