# Sardines on a Lattice I

**Rule classes and the dynamics of rule 3240** · Computational companion

The [protocol](../../docs/protocol.md) specifies the geometry, the canonical direction tables and independent family rankings. The code uses zero-based coordinates. Dark cells have value 1. In a *hole mask* a true entry instead marks an empty site in an occupied background.

## Evidence by result

| Result or question | Rebuild with | Data to inspect |
|---|---|---|
| All square classes and small families | [catalogue](../../sardines/catalogue.py) | [SQ8](../../catalogues/sq8.csv), [other families](../../catalogues/small.csv) |
| Front recurrence, 511 nonempty defect sets, 512 finite seeds, coalescing blocks | [plane](../../sardines/rule3240.py) | [counts](data/plane.json), [coordinates and 5 by 5 orbit](data/witnesses.json) |
| Minimum fixed sets, whole-state cycle detection, symbolic dynamics | [structure](experiments/structure.py), [cycles](../../sardines/cycles.py) | [checks](data/structure.json), [16-vertex graphs](data/constraint_graphs.json), [traces](data/symbolic_counts.csv) |
| Erasure recovery and independent sets | [erasures](experiments/erasures.py) | [exact integer counts](data/erasures.json) |
| Finite ring basins and witnesses for small periods | [line](../../sardines/line.py), [checks](experiments/line_checks.py) | [rings](data/rings.json), [period witnesses](data/period_witnesses.json) |
| Finite differences on a periodic tile and the single-column wave | [local checks](experiments/local_checks.py), [defects](../../sardines/defects.py) | [verification](data/local_checks.json) |
| Complete strip graphs of widths 5–20 | [structure](experiments/structure.py) | [summary](data/strips.csv), [longest cycles and histograms](data/strip_cycles.json) |
| Finite cores with exterior bits 11 and 01 | [core](experiments/core.py) | [graphs and transient witnesses](data/cores.json) |
| Period exclusions on the entire line | [periods](experiments/periods.py) | [all pruning rounds](data/period_exclusions.json) |
| One-site perturbations across 11 periodic tiles | [backgrounds](experiments/backgrounds.py) | [41 trajectories](data/perturbations.json) |
| Seeded torus observations | [witnesses](experiments/witnesses.py) | [nine initial bitmaps and extrema](data/random_tori.json) |
| One hole on the infinite plane | [growth](experiments/growth.py) | [all times](data/growth.csv), [first occupied 4 by 4 block](data/growth_check.json) |

Run `python reproduce.py` from the repository root for the first six rows. Add `--full` for every row. The runner regenerates files in a new directory, checks its inventory on full runs and compares JSON values and CSV text. The code uses assertions. Running with `-O` is rejected. The figures have a separate [renderer](../../make_figures.py). Only NumPy is required. The development run used Python 3.12 and NumPy 2.3.5.

## Reading the certificates

- **Windows and words.** For strip orbits, bit j of a stored integer is column j. To read a word use `''.join(str((x >> j) & 1) for j in range(n))`. The printed five-input truth table uses standard binary order. Rightward translations are positive modulo the width. The JSON graph vertices for the three spatial constraints are printed left to right.
- **Proof by finite computation.** For each pair (2,1), (5,1), (6,3), form all binary windows of length 4p+1. Keep a directed overlap edge when the centre returns at time p. Mark failures to return at q. Deleting sources and sinks preserves every bi-infinite path. No marked edge survives. Width 25 uses 33,554,432 candidate windows. The positive period-12 witness can be checked by direct transport without a solver.
- **Scope.** The exclusions hold for the column subsystem and the corresponding one-dimensional rule. Alternating rows on the plane have period 2. The growth table gives both W/t² and W/(2t+1)². The first ratio is undefined at time zero. The first *occupied* 4 by 4 block inside the causal box at step 499 is distinct from the witness for an *empty* 4 by 4 output.
- **Budgets.** Perturbation runs stop after 100 steps or once the difference set exceeds 2,000 sites. A cutoff leaves the long-term behaviour undecided. The nine random configurations use PCG64 with seed 20261111 in increasing side and probability order, then reflect each input horizontally into the canonical frame. Counts refer to steps 1801–2000 inclusive.
- **Dependencies.** The two-dimensional minimum-density classification uses [Qureshi and Costa, Corollaries 3.6 and 3.8](https://arxiv.org/abs/1512.05908). See also [Schmieding on shifts of finite type](https://s-schmieding.github.io/SDnotes.pdf) and [Brent on cycle finding](https://maths-people.anu.edu.au/~brent/pd/rpb051i.pdf).

The mathematical arguments belong in the paper. These files identify finite computations, explicit witnesses and numerical observations so they can be checked separately.
