# Sardines on a Lattice II

**Life in a Narrow Channel** · Computational companion

Open [channel.html](../../channel.html) locally in a browser. Switch to English in the top right. Try **Cut the ring**, then **The interface**. Time runs down the diagram. Clicking any of the four small diagrams applies that boundary to the current initial row. The page is self-contained.

## Rules and coordinates

| Table | Count 1 | Count 2 | Series identifier |
|---|---|---|---|
| G | left | right | `SCA1[1;LN;E1;E1;B;C2;1]` |
| U | left | left | `SCA1[1;LN;E1;E1;F;C2;1]` |

At count zero the site is occupied next tick, regardless of its initial bit. Signals merge. On an interval all outside neighbours count as empty. An escaping signal disappears under A0, stays at its source under ST0 and takes the opposite step under R0C. For the two canonical tables only a leftward exit is possible. P denotes a ring. The HTML page also offers the two mirror images and exact finite windows of the line.

The [channel module](../../sardines/channel.py) reads tuples from left to right. Site 1 of the paper is the first tuple entry, bit 0 in packed states. The function `frontier` returns the one-based index J. A value of zero means there is no adjacent pair. A positive shift in the graph report denotes a **left** shift. Paper I's table of strip orbits measures shifts to the right.

## Reproduction

From the repository root use Python 3.10 or later with NumPy. The comparison checks are assertions, so run without optimization.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python papers/02/reproduce.py --independent
python papers/02/figures.py
```

The first runner for this paper writes to `build/02/` and compares six files against the originals below. Omit `--independent` to skip the additional four-row filter. The figure command writes the three source images to `build/02/figures/`. Each figure is generated from simulated states. The two graph schematics are drawn in the manuscript with TikZ. The repository's root-level `reproduce.py` continues to verify Paper I. The development check used Python 3.12 and NumPy 2.3.5.

| Result | Method | Data |
|---|---|---|
| Basins for G and U, and least time periods through 12 for G | [Exhaustive ring checks](experiments/checks.py) at sizes 3–19 | [rings.csv](data/rings.csv) |
| Order, pruning, cyclic components, return lengths and bridges | [Temporal strips and spatial overlap](experiments/strips.py) | [graphs.json](data/graphs.json), [edges.csv](data/edges.csv) |
| Labelled states with prescribed least time period | Integer traces through size 120 | [counts.csv](data/counts.csv) |
| Predecessors of five ones, prefix waiting times and the four graphs for the one-site convergence test | [Local checks](experiments/checks.py) | [local.json](data/local.json) |
| Every interval at sizes 2–22, including a maximizing word in each case | [Packed updates](../../sardines/channel.py) and [census](experiments/checks.py) | [walls.csv](data/walls.csv) |
| Opening example, individual basin sizes, interval tests, 175-site closure | [Regression tests](../../tests/test_channel.py) | [Exact figures](figures.py) |

## Checking the clock at twelve

The triple filter uses 13-bit inputs and 446 distinct triples of five-bit rows. The four-row filter uses 17-bit inputs and 1,334 quadruples, computed by explicit signal transport. The filters share the overlap and pruning code. At period twelve they generate 1,964,880 and 550,710 candidate stacks. Both produce the same final edge list. Checking the lists for small rings gives an additional test that uses no graph pruning.

In `edges.csv` each endpoint is one integer per four-column vertex. Read p groups of five bits, time zero first in the most significant group. The leftmost site in a group occupies its low bit. The highest bit of each group is zero. Keep endpoint values as integers or strings. Several are too large for JavaScript Number. Edges use the least time period in the first column.

The last record of `graphs.json` includes the twelve bridges and a representative `interface`. Its time-zero row repeats the 168-bit `left` word up to site −1, places the seven bits of `centre` starting at site 0 and repeats the 60-bit `right` word from site 7 onwards. This is an infinite row. The visible crop in the figure and demo takes 84 bits from each side. Closing that crop into a ring gives transient 841 and period 770.

For full-line demonstrations the browser adds 384 sites per side and discards two per side per tick. It never infers a period from a repeated finite window. Its finite-map repeat search stops at 4,096 steps. The proofs and exhaustive census use the Python computations above and have no such display limit.

## Can one site tell whether the line settles?

In Section 8 a flip is a change at a fixed spatial coordinate between two successive times. The last four records in [local.json](data/local.json) give the graph sizes and longest path scores with a prescribed central bit. All four graphs become acyclic on removing the zero-weight loops. The bounds apply on the infinite line and, by periodic lifting, on rings. The exact U criterion inspects the **time-one** row, since births can create adjacent pairs from a long initial gap.

## Research process

Enyan Li proposed the model and directed the investigation. ChatGPT, including Codex, contributed to the mathematics, implementation, experiments and exposition. These materials accompany a working manuscript.

