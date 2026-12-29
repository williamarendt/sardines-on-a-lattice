# Sardines on a Lattice IV · The Geometry of a Shoal

Enyan Li · Paper IV · Review draft of 29 December 2026

Start with a single hole on an occupied plane. Compare 3240 with 3234. At tick 384 the two counts differ by 197, yet 248,481 sites disagree. The two rules have identical upper edges for every finite nonempty seed. Their interiors contain a triangle of opposite stripes at every tick from eleven onwards. Its area is asymptotic to one sixth of the enclosing square.

Open [geometry.html](../../geometry.html) locally in Chinese or English. Change the second rule to 720 to examine the **conjectured** region of agreement. The initial setting reproduces Figure 1. Select the comparison with 720 at the same tick for Figure 5. All pictures start from a single hole at the origin.

[Five open problems](questions.md) · [Series](../README.md) · [Rule numbering](../../docs/protocol.md)

## Paper and checks

| Sections | Result | Reproduction |
|---|---|---|
| 2–3 | Among 5,040 classes, 864 grow a straight edge from one hole, 36 extend any interval and 12 obey the full edge law of Paper I. Five initial holes distinguish the three possible laws among the 36. | [catalogue.py](catalogue.py) enumerates 40,320 oriented tables, then tests local assignments for eastward drift. The paper proves why two ticks suffice and why later gaps follow the first update. |
| 4–5 | Rules 3240 and 3234 have quadratically many holes. A direct induction proves opposite phases on the smaller triangle. | The proof of Proposition 5.2 is by hand. [model.py](model.py) implements the plane update without boundaries. |
| 6 | The larger triangle, the four-column correction and the exact middle-band width hold at all stated times. | [certificate.py](certificate.py) verifies the base case and the finite local induction by count intervals and enumeration. |
| 7 | The second row distinguishes 720 and 3240 exactly at even ticks from tick four. At least one of two successive late pictures has quadratically many disagreements. | The proofs are analytic. [experiments.py](experiments.py) also checks the row formula. |
| 8 | Full comparisons of six pairs through 384 and an additional test of 720 and 3240 through 1,536. | [experiments.py](experiments.py) and [wedge.cpp](wedge.cpp). The common triangle is an open problem. |

## Run from the repository root

Use Python 3.10 or later. Each command includes the checks above it. On Windows, `py` can replace `python`.

```sh
python -B papers/04/reproduce.py
python -B papers/04/reproduce.py --full
python -B papers/04/reproduce.py --long
```

The default command needs only the Python standard library. The full command also needs NumPy. It compares all twelve plane evolutions with an independent square torus calculation at every tick through 28, then uses a torus of side 771 through tick 384. The long command additionally needs a C++17 compiler named `g++` or `clang++` on PATH. It compiles in a temporary directory and compares every stored C++ bit for both rules with the sparse plane through tick 32 and the torus through tick 384. Each test also exercises a column cutoff. It then tests the common triangle through tick 1,536 and compares the output with the archived log. A mismatch stops the run.

To draw all five figures from scratch, install ReportLab and run the following commands. The default destination is `build/04/`. An alternative directory can be passed with `--out`.

```sh
python -m pip install numpy reportlab
python -B papers/04/figures.py
```

## Coordinates and verification

Rows increase south and columns east. An inverse word gives the counts for N, NE, E, SE, S, SW, W and NW in that order. On the plane a hole is an element of a set. In the torus, prefix program and browser a one denotes a **hole**. The partial pictures in Section 6 and the function `certificate.bit` use one for **occupied**, zero for a hole and −1 for an unrestricted site.

At tick t the distances from the right, bottom and top edges are j = 2t − c, k = t − r and i = t + r. The proved triangle satisfies j ≥ 2, i ≥ j + 4 and k ≥ 2j. Rule 3240 has holes at even j and 3234 at odd j. The current count of holes can fluctuate outside the triangle. Convergence of the fraction of holes remains open.

The verification uses the first eleven plane steps and a partial picture. The reductions in Section 6.2 turn the induction into 131 and 141 distinct input windows. Treating every unknown as an independent bit gives 4,658 and 8,386 completions. Every output is forced. The run to 384 is a separate numerical check.

## Archived data

| File | Contents |
|---|---|
| [catalogue.txt](data/catalogue.txt) | Counts after each filter and the twelve ranks with the full edge law. |
| [certificate.txt](data/certificate.txt) | Initial counts, zero and one targets, distinct input windows and completion counts. |
| [history.csv](data/history.csv) | Ticks 1 through 384, three hole counts, two symmetric differences, triangle area and two agreement tests. The geometric area is recorded even before tick eleven. |
| [pairs.csv](data/pairs.csv) | First distinct pictures and the six final comparisons. The additional 3240 versus 3234 comparison is in the history file. |
| [wedge.txt](data/wedge.txt) | Cumulative site-time pairs tested every 128 ticks through 1,536, with zero disagreements in the smaller triangle. |

The wide test uses 5 ≤ c < 2r and r ≤ t. It first fails at tick 14 at (3, 5). The narrower conjecture uses t ≤ c < 2r and r ≤ t. Its exact computation keeps a prefix in j, since a new site never reads a larger j. These tests use no periodic identification at the vertical cut.
