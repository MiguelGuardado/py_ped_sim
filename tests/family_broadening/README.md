# Family broadening: complete ancestry

This folder documents and tests the **complete-ancestry** update to
`scripts/run_full_family_broadening.py`.

**[`family_broadening_ancestry.ipynb`](family_broadening_ancestry.ipynb)** runs the
broadening and shows that every member of the main family gets a full set of ancestors in
every generation, back to the oldest (NA) generation: 2 parents, 4 grandparents,
8 great-grandparents, and so on. It is committed with its outputs, so you can read the
results on GitHub without running it.

## The problem

Family broadening gives a pedigree's married-in **founders** (people with no parents)
ancestors by simulating a separate "satellite" family and attaching it at each founder. A
satellite member in the founder's generation (the *substitute*) is swapped for the founder,
so the founder takes over the substitute's parents and ancestors.

A satellite only carries **one** complete ancestral line, though. In every generation above
the substitute, the person who married into the satellite has no parents of their own. So
after one pass, a founder has 2 parents but only 2 of 4 grandparents with parents, 4 of 8
great-grandparents, and so on.

The previous release added a **pass 2** that attached satellites at the founders' parentless
*parents*. That closed the gap at the grandparent level, which is enough for three-generation
families like `test_data/test_fam`. Founders three or more generations below the NA roots
still had half their great-grandparents missing:

| Ancestors of the 16 founders born in 1940 (five-generation family, seed 49) | Pass 1 only | Previous release (pass 1 + 2) | New: completion rounds |
|---|---|---|---|
| parents | 100% | 100% | 100% |
| grandparents | 50% | 100% | 100% |
| great-grandparents | 25% | **50%** | **100%** |
| great-great-grandparents (NA roots) | 12.5% | **25%** | **100%** |
| main-family members with complete ancestry | 8 / 92 | 20 / 92 | **92 / 92** |

## The fix

1. **Completion rounds replace pass 2.** After pass 1, each round attaches a satellite at
   every parentless ancestor (with a real year) of the main family, and the rounds repeat
   until there are none left. Each round reaches at least one generation older and the
   years run out at the NA roots, so this always finishes. Only **ancestors** are extended.
   People who married into a satellite's side branches (an aunt's spouse, a cousin's spouse)
   are not ancestors of the main family and are left parentless on purpose. Extending them
   as well never finishes.
2. **Joins no longer leave orphans.** A join used to delete only the substitute's children,
   which left its grandchildren and their descendants as fragments disconnected from the
   pedigree. A join now removes the substitute's whole line below it (and those people's
   spouses), and drops anything not connected to the main family. The substitute's siblings,
   aunts, uncles and cousins are kept.
3. **Ancestry check.** Every run ends by printing whether all main-family members have complete
   ancestry, how many connected pieces the pedigree has, and how many individuals have a
   single parent.
4. **Faster joins.** Joins now run in memory instead of in a separate Python process per
   join, so the five-generation example takes about a minute instead of about 11.
5. **`--seed`.** `-s/--seed` makes a run reproducible: the same seed gives a byte-identical
   pedigree. `run_ped_sim.py` passes its `-s` through.

## Cost

The number of satellites needed depends only on how many founders there are and how far
below the NA roots they are: about 2^(k-1) for a founder k generations below. Family size
sets how many people each satellite adds:

| Five-generation family (94 people, 30 founders) | Satellites | Individuals |
|---|---|---|
| two children per couple (this notebook) | 170 | 10,846 |
| census sibship distribution (one run, approximate) | 170 | ~83,000 |

Most of those individuals are side-branch relatives. In the two-children run, only 620 of the
10,846 are ancestors of the main family.

## Running the notebook

From this folder, with Jupyter, matplotlib, networkx and pandas installed in your
py_ped_sim environment:

```bash
jupyter nbconvert --to notebook --execute --inplace family_broadening_ancestry.ipynb
# or open it in Jupyter / VS Code and run all cells
```

It takes about three minutes. Generated pedigrees go to `outputs/`, which is git-ignored. Every
check in the notebook is an `assert`, so the run stops with an error if anything regresses.

| File | Purpose |
|---|---|
| `family_broadening_ancestry.ipynb` | the proof of concept |
| `census_two_children.txt` | census with exactly two children per couple for 1850–1970, used for the five-generation example |

Part 1 uses `test_data/test_fam` and the repo's census file (`scripts/ipumps_sibship_dist.txt`).

## Running the broadening yourself

```bash
python run_ped_sim.py -t run_full_family_broadening -mf test_data/test_fam.nx -y 1850 1880 1910 -s 49 -o test_fam_fb
# or call the script directly (from the repo root; -c is required here)
python scripts/run_full_family_broadening.py -mf test_data/test_fam.nx -y 1850 1880 1910 \
    -c scripts/ipumps_sibship_dist.txt -s 49 -o test_fam_fb
```
