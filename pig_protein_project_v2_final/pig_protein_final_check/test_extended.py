import csv
from collections import Counter
from cleavage_tools import ENZYME_RULES

with open("data/validated_mutations.csv") as f:
    variants = list(csv.DictReader(f))

with open("results/extended_analysis.csv") as f:
    results = list(csv.DictReader(f))

with open("results/extended_summary.csv") as f:
    summary = list(csv.DictReader(f))

assert len(variants) == 114
assert len(results) == 570
assert len(summary) == 25
print("Test 1: Data counts passed")

counts = Counter(v["gene"] for v in variants)
assert counts == {
    "RYR1": 69,
    "PRKAG3": 19,
    "MSTN": 6,
    "CAPN1": 20
}
print("Test 2: Protein counts passed")

expected = {
    (v["gene"], v["mutation_id"], e)
    for v in variants
    for e in ENZYME_RULES
}

actual = [
    (r["gene"], r["mutation"], r["enzyme"])
    for r in results
]

assert set(actual) == expected
assert len(actual) == len(set(actual))
print("Test 3: Analysis coverage passed")

for r in results:
    lost = int(r["lost_count"])
    gained = int(r["gained_count"])

    assert int(r["changed"]) == int(bool(lost or gained))
    assert int(r["count_change"]) == gained - lost
    assert int(r["mutant_count"]) - int(r["normal_count"]) == gained - lost

print("Test 4: Cleavage consistency passed")

for r in results:
    assert len(r["normal_local_sequence"]) == int(r["normal_local_length"])
    assert len(r["mutant_local_sequence"]) == int(r["mutant_local_length"])

    assert int(r["local_length_change"]) == (
        int(r["mutant_local_length"]) -
        int(r["normal_local_length"])
    )

print("Test 5: Local peptide consistency passed")

for s in summary:
    group = [
        r for r in results
        if r["enzyme"] == s["enzyme"]
        and (s["gene"] == "ALL" or r["gene"] == s["gene"])
    ]

    total = len(group)
    changed = sum(int(r["changed"]) for r in group)

    assert total == int(s["total_variants"])
    assert changed == int(s["changed_variants"])
    assert total - changed == int(s["unchanged_variants"])
    assert abs(changed / total * 100 -
               float(s["change_rate_percent"])) < 0.0001

print("Test 6: Summary calculation passed")
print("All 6 extended tests passed successfully.")
