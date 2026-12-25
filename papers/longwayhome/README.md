# The Long Way Home

An unnumbered companion to [Life in a Narrow Channel](../02/README.md) in the *Sardines on a Lattice* series. The rule is G on a labelled ring. Rotate a word left by moving its first bit to the end. The relative period q is the first positive return up to a rotation. With least spatial period w and left shift d, the least time period is q times w / gcd(w,d).

The [maximum-period table](data/maxima.txt) covers every ring size from 3 to 46. It gives the unrestricted maximum P(n). The tile construction gives a lower bound and attains the maximum for n = 27, 34, 41 and 45 in this range. Its sharp cubic bound applies to this family. The upper bound proved for all orbits is P(n) ≤ 10^(n/5).

## Run the checks

From the repository root use Python 3.10 or later with assertions enabled. The first command needs only the standard library. The other two also use g++ with C++17. The full census uses GNU C++ headers and should have at least 4 GB of available memory. The scripts work offline in a temporary directory. They compare new results with the stored tables and leave the tables unchanged.

```sh
python papers/longwayhome/reproduce.py
python papers/longwayhome/reproduce.py --bound
python papers/longwayhome/reproduce.py --full
```

- The default run checks the six local calculations and two short-ring exceptions. It compares first returns against the two-list formula for 14,230 pairs of lists, checks the sharp bound inside the family through 2,630 cells and directly verifies both examples at that length. It also recomputes the labelled 19-ring census, replays all 43,850 full-spatial-period representatives and checks the trace inequalities with Python integers.
- `--bound` also runs [small.cpp](experiments/small.cpp) and [bound.cpp](experiments/bound.cpp). The first program counts cycles on the full labelled graphs through 24 cells. The second prunes windows by recurrence in six directed graphs, compresses the graph of admitted prefixes, and compares powers 80 and 85 entrywise. Intermediate matrix additions and products have explicit range checks. The trace comparisons use [verify.py](experiments/verify.py).
- `--full` adds [filter.cpp](experiments/filter.cpp) and [rings.cpp](experiments/rings.cpp). The unfiltered run covers 3 through 29 cells and records basins. The filtered run covers 3 through 46. It retains every possible periodic 22-bit window, including windows that cross the seam. The two runs must agree on the complete set of full-spatial-period representatives through 29. Replaying stored examples alone does not establish exhaustiveness.

To regenerate the five LaTeX inputs for the four figures and the census table, run `python -B papers/longwayhome/figures.py`. The default output is `build/longwayhome/`. Use `--out` for another directory. To print all six local evolutions run `python papers/longwayhome/experiments/verify.py --trace`.

## Data

Fields are separated by whitespace. Printed ring words start at site zero. For nonprimitive words, d is reduced modulo w. Each filtered candidate count is an upper estimate for rotation classes on cycles.

| File | Fields or contents |
|---|---|
| [maxima.txt](data/maxima.txt) | n, candidate rotation classes, cycles modulo rotation, P(n), q and d of one maximizing orbit, maximum q, starting word |
| [primitive.txt](data/primitive.txt) | n, q, d, time period, gcd(n,d), starting word. One row per orbit modulo rotation with w = n |
| [unfiltered.txt](data/unfiltered.txt) | Same first eight columns as maxima.txt with all rotation classes included. The final columns give the longest transient and a witness |
| [basins.txt](data/basins.txt) | n, time period, number of labelled time cycles, total initial words with that eventual period |
| [labelled19.txt](data/labelled19.txt) | Time period, number of cycles, words on cycles, basin size including those words |
| [windows.txt](data/windows.txt) | Local calculation, time, window. A, B, zero, start, repeat and finish follow Table 1 in order |
| [small.txt](data/small.txt) | n, total labelled words on cycles R(n), longest time period P(n) |
| [bound.txt](data/bound.txt) | Window counts, prefix and class counts, component sizes and edge counts, traces from 1 to 85, maxima and minimum margins. The last row is the minimum entry of 999 B^80 − 100 B^85 |
