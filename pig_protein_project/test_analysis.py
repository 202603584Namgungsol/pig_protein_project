from cleavage_tools import read_protein
from cleavage_tools import mutate_protein
from cleavage_tools import digest_protein
from cleavage_tools import get_cleavage_sites
from cleavage_tools import calculate_peptide_mass
from cleavage_tools import ENZYME_RULES

assert mutate_protein("AKRFE", 3, "R", "C") == "AKCFE"
print("Test 1: Mutation passed")

try:
    mutate_protein("AKRFE", 10, "R", "C")
except ValueError:
    print("Test 2: Invalid position passed")
else:
    raise AssertionError("Invalid position accepted")

try:
    mutate_protein("AKRFE", 3, "K", "C")
except ValueError:
    print("Test 3: Original mismatch passed")
else:
    raise AssertionError("Mismatch accepted")

peptides = digest_protein("AKRFE", "Trypsin")
assert len(peptides) == 3
assert get_cleavage_sites(peptides) == {2, 3}
print("Test 4: Trypsin cleavage passed")

peptides = digest_protein("AAAA", "Trypsin")
assert len(peptides) == 1
assert get_cleavage_sites(peptides) == set()
print("Test 5: No cleavage passed")

assert abs(calculate_peptide_mass("AK") - 217.1426) < 0.001
print("Test 6: Peptide mass passed")

normal = read_protein("data/pig_RYR1.fasta")
mutant = mutate_protein(normal, 615, "R", "C")

assert len(normal) == len(mutant) == 5035
assert normal[614] == "R"
assert mutant[614] == "C"

differences = 0

for i in range(len(normal)):
    if normal[i] != mutant[i]:
        differences += 1

assert differences == 1
print("Test 7: R615C mutation passed")

for enzyme in ENZYME_RULES:
    for sequence in [normal, mutant]:
        peptides = digest_protein(sequence, enzyme)

        reconstructed = ""

        for peptide in peptides:
            reconstructed += peptide["sequence"]

        assert reconstructed == sequence

print("Test 8: Sequence reconstruction passed")

normal_sites = get_cleavage_sites(
    digest_protein(normal, "Trypsin")
)

mutant_sites = get_cleavage_sites(
    digest_protein(mutant, "Trypsin")
)

assert normal_sites - mutant_sites == {615}
assert mutant_sites - normal_sites == set()

print("Test 9: R615C cleavage change passed")

print("All 9 tests passed successfully.")

for replacement in ["X", "CC", ""]:
    try:
        mutate_protein("AKRFE", 3, "R", replacement)
    except ValueError:
        pass
    else:
        raise AssertionError("Invalid replacement accepted")

print("Test 10: Invalid replacement passed")
print("All 10 tests passed successfully.")
