# Reproducing the compact dimension certificates

The [LP manuscript](../../arxiv/linear_programming_dimension_bounds/main.pdf)
uses one list of local inequalities for each compact or compact arithmetic
configuration. The [published certificate](disjoint_supports.json) identifies
750 classes by their selected inequalities and 167 by the local theorem
excluding them. The compact catalogue in dimensions 18–29 is shared by both
arguments. The combined catalogue adds the arithmetic cases in dimensions 16
and 17.

## Replay

Run these commands in order from the repository root with Python 3.11 or
later. The repository watchdog uses the macOS resource utilities `vm_stat`,
`sysctl` and `ps`. The first command creates its local lock directory in a
fresh checkout. Both checks use Python's standard library and the archived
files in this repository.

```sh
mkdir -p formal/.proof-batches
python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock -- scripts/check_lp_disjoint_witness.py
python3 -B scripts/run_bounded_scientific_5gb_20261122.py --parent-lock -- scripts/check_lp_revision_support_graph.py
```

The [first checker](../../scripts/check_lp_disjoint_witness.py) reads the saved
choices and the combined catalogue. For each selection it checks the names of
the local theorems, disjointness of the component supports and a sum of rational
lower bounds at least one. For each local exclusion it checks the cited theorem
against that class. It also reads the archived candidate to compare its 3,323
row multipliers with the saved choices. The two selections agree on 742 of
the 750 classes.

The [second checker](../../scripts/check_lp_revision_support_graph.py) computes
the largest disjoint sum in each class. It reconstructs the labelled primal
and dual rows and checks them against both archived matrices. It checks the
archived rational LP multipliers and compares the combined certificate it
generates byte for byte with the published file. The output gives 678 compact
classes and 72 additional arithmetic classes with disjoint sum at least one.
In 69 classes the largest disjoint sum is exactly one. The certificate SHA-256
is `5a8a96974434046a8f3717990f0b5f9a6c67bf7b7fe926cdd074644335e0e168`.
To save a second copy, append `--certificate PATH` to the second command and
give a fresh filename in an existing directory.

Both commands passed in a checkout containing the release files and the
tracked input archives. [Direct witness replay](../../results/lp_graph_v2_witness_replay_20261203.json) ·
[Catalogue reconstruction](../../results/lp_graph_v2_catalogue_reconstruction_20261203.json)

The archived catalogues specify the applicability hypotheses and cite the
local results. Both checks take those results and the exhaustiveness of the
catalogues as geometric inputs. Each archive's `verified.json` binds the
catalogue, both matrices and the original candidate to their SHA-256 hashes.
[Compact archive](../../results/existing_proof_compact17_energy_master01_20261118/)
· [Combined archive](../../results/existing_proof_arithmetic15_energy_master01_20261118/)
