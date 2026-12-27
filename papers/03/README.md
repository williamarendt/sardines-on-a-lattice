# Sardines on a Lattice III · Nine Ticks in the Dark

Enyan Li · Paper III · December 2026

Start with one hole in an otherwise occupied square lattice. At every tick the listener hears the number of holes on the entire plane. For a bijection from the eight positive neighbour counts to compass directions, the ninth report always determines the rule up to square symmetry. The first eight leave six pairs tied.

Open [dark.html](../../dark.html) locally. The page starts after the first eight reports from rule 150. Compare the two surviving photographs, then take the ninth reading. For the exceptional branch of the shortest strategy, load rule 1417 and choose **At most five**. It listens at 3, 4, 5, 7 and 8. The interface works in Chinese and English, generates all 5,040 rows locally and accepts a prefix of your own.

[Open problems and starting data](questions.md) · [Series](../README.md) · [Rule numbering](../../docs/protocol.md)

## Results and checks

| Paper | Result | Reproduce with |
|---|---|---|
| §§2–3 | The exact safe torus side is 2T + 3 for T ≥ 2. Counts need nine ticks. One photograph at tick six resolves all orientations. | [model.py](model.py), [checks.py](checks.py), [catalogue.cpp](src/catalogue.cpp) |
| §4 | At tick nine the sharp costs for one, two and three batches are 7, 6 and 5. The four-reading lower bound uses just 19 rows. | [checks.py](checks.py) |
| §5 | Two readings require deadlines 100, 39 and 33 for a fixed schedule, a live observer and a recording. With one arbitrary substitution by tick 12 the fixed and live costs are 10 and 7. | [listen.cpp](src/listen.cpp), [noise.cpp](src/noise.cpp) |
| §6 | Exactly 73 triples identify all 40,320 labelled rules at the earliest deadline of eight. Eleven weighted patches give an explicit seed for identification at tick one. | [shapes.py](shapes.py), [triples.cpp](src/triples.cpp), [catalogue.cpp](src/catalogue.cpp) |
| §7 | Twelve reports recognise a bijection among arbitrary tables. Nondegenerate tables using at least seven ports need 18. The largest permanent ambiguity among all nondegenerate tables is 512. | [catalogue.cpp](src/catalogue.cpp) and the moving row construction in the paper |
| §8 | Two pairs give identical movies forever although the differing port is used. | [checks.py](checks.py) and the induction on clipped distances in the paper |

## Run the checks

From the repository root, use Python 3.10 or later with assertions enabled. The first and last commands need only the standard library. The full check compiles four small C++17 programs in a temporary directory. It defaults to g++ and six OpenMP threads. Set CXX to a compiler path and OMP_NUM_THREADS to the desired thread count, or append `--serial` to `--full` to build without OpenMP.

```sh
python -B papers/03/reproduce.py
python -B papers/03/reproduce.py --full
python -B papers/03/figures.py
```

The default run recomputes the nine-tick prefixes using finite sets, checks the image census, tests the strategies and rebuilds the two finite pattern dictionaries. The full run also reconstructs both shape lists up to isometry, verifies each negative certificate and tries every permutation on positive seeds. It checks all canonical single-hole rows through tick 100 and the unrestricted catalogue through tick 14, extending to 18 for tables using seven or eight directions. The two update algorithms in [evolution.hpp](src/evolution.hpp) use different coordinates and data structures. All comparisons use exact integers.

The figures command writes 14 TikZ inputs under `build/03/`. Pass an alternative output directory as its positional argument. The seam diagram on page four is drawn directly in the manuscript.

## Data conventions

Port digits 1 to 8 mean N, NE, E, SE, S, SW, W, NW. Rows increase south and columns increase east. An inverse word lists the count label at each port. A forward word lists port digits for counts 1 through 8. Repeated directions are always recorded in forward order. Class numbers refer to the one-based lexicographic order of canonical inverse words.

| File | Fields and interpretation |
|---|---|
| [counts.txt](data/counts.txt) | One row per class, inverse word followed by the counts at ticks 1 through 100. The initial count is omitted. |
| [listen.txt](data/listen.txt) | All optimal fixed schedules at the first feasible deadlines, live and recording minima, best numbers of correct guesses, total costs and prefix distances. |
| [noise.txt](data/noise.txt) | The six optimal fixed schedules for one corrupted report, the optimal live cost and a winning first tick. |
| [triples7.txt](data/triples7.txt) and [triples8.txt](data/triples8.txt) | Three row-column pairs, two distinct oriented inverse words giving equal reports and a search counter. Three trailing zeros denote a success. The search counter is incidental and plays no role in verification. |
| [successes.txt](data/successes.txt) | Three row-column pairs, optimal live cost and mask of individually removable columns. Bit zero stands for tick one. |
| [first.txt](data/first.txt) | Multiplicity and nine decimal row masks. Bit zero is the leftmost column. Place consecutive copies 13 columns apart. |
| [catalogue.txt](data/catalogue.txt) | First-tick construction, two-kernel comparison, numbers of blocks, largest sizes, multiplicities and bijections sharing their prefix with a nonbijection. |

The proof of permanent agreement uses the mathematical induction in the paper. A finite run alone establishes equality only for the tested times.
