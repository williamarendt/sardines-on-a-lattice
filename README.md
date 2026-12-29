# Sardines on a Lattice

*The school moves. No individual fish needs to.*

**Sardine Cellular Automata (SCA)** use a local count to choose a direction. An occupied site sends a signal to one destination. Signals that meet merge. A site with no occupied neighbours is occupied at the next tick, whatever its current state. These simple rules let us ask when a group can travel, how a hole spreads and how different histories can lead to one pattern.

[中文说明](README.zh-CN.md) · [Rule numbering](docs/protocol.md) · [Paper I and its data](papers/01/README.md) · [Paper II and its data](papers/02/README.md) · [Paper III and its data](papers/03/README.md) · [Paper IV and its data](papers/04/README.md) · [The Long Way Home](papers/longwayhome/README.md) · [Research questions](docs/questions.md)

| Step 8 | Step 32 | Step 128 |
|:---:|:---:|:---:|
| ![Hole at step 8](figures/hole-8.png) | ![Hole at step 32](figures/hole-32.png) | ![Hole at step 128](figures/hole-128.png) |

**One missing cell on an occupied plane, rule 3240.** Dark cells are occupied. Pale cells and the highlighted top row are empty. Each panel shows its entire expanding box at a different scale. The top row has exactly 2t + 1 holes. Paper IV proves quadratic growth of the total number of holes. Convergence of the fraction of holes in the box remains open.

## Try it

Download the repository, extract it, and open [index.html](index.html) in a browser. It runs offline. Pick a pattern, press **Step** or **Play**, or draw on the grid. Try **Travelling strips** at rule 3240 and watch for the first return after seven steps. The explorer uses a finite torus.

For Paper II open [channel.html](channel.html) locally. Compare the same 19 cells on a ring and between three types of walls, or watch the two periodic tails meet on the infinite line. Select **English** to change languages.

For Paper III open [dark.html](dark.html). After eight reports, two rules remain. Compare their pictures and listen at tick nine. Try the five-reading strategy or enter your own counts. See the [six open problems](papers/03/questions.md).

For Paper IV open [geometry.html](geometry.html). Compare 3240 and 3234 at tick 384, then switch to 720. The gold outline marks a proved region of disagreement in the first comparison and a conjectured region of agreement in the second. See the [five open problems](papers/04/questions.md).

The [square catalogue](catalogues/sq8.csv) lists **5,040** classes of eight-direction bijections. **3240** is the rank of one class. Its inverse word is `21876543`. [Other enumerated families](catalogues/small.csv) have independent rankings.

| Count | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| Destination | Here | NE | N | NW | W | SW | S | SE | E |

## Reproduce the results

Run these commands at the repository root with Python 3.10 or later. On Windows, `py` can replace `python`.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python reproduce.py
python reproduce.py --full
```

The quick check covers the catalogues, local witnesses, finite rings, erasures and spatial constraints. The full check also rebuilds the large period graphs, the complete strip survey, background perturbations and the 1,024-step experiment. Allow about 2 GB of free memory for the largest graph. Each run compares fresh results under `build/` with the checked-in data. Run without Python optimization. To redraw the four exact lattice panels, run `python make_figures.py`.

For Paper II run `python papers/02/reproduce.py --independent` and `python papers/02/figures.py`. See the [verification notes](papers/02/README.md).

For Paper III run `python papers/03/reproduce.py`. Add `--full` for the C++17 census, sampling strategies and triple certificates. See the [verification notes](papers/03/README.md).

For Paper IV run `python papers/04/reproduce.py` for the catalogue and the stripe proof. Add `--full` for the twelve histories or `--long` to include the 1,536-tick conjecture test. See the [verification notes](papers/04/README.md).

For the unnumbered companion *The Long Way Home*, run `python papers/longwayhome/reproduce.py`. Add `--bound` to rebuild the upper bound or `--full` to include both orbit censuses. The [companion notes](papers/longwayhome/README.md) list the requirements.

## Series

| Paper | Scope | Computational material |
|---|---|---|
| I · Rule classes and the dynamics of rule 3240 | Numbering, common fixed points, deletion repair, finite defects, preimages, strip dynamics and temporal periods | [Methods, certificates and data](papers/01/README.md) |
| II · Life in a Narrow Channel | Fixed basins, least time periods, the 12-step interface and settling times under three walls | [Methods, graphs and data](papers/02/README.md) |
| III · Nine Ticks in the Dark | Identifying rules from hole counts, optimal listening, oriented triples and permanent ambiguity | [Methods and data](papers/03/README.md) · [Open problems](papers/03/questions.md) |
| IV · The Geometry of a Shoal | Upper edges, quadratic growth, opposite stripes and a common triangle conjecture | [Proof checks and data](papers/04/README.md) · [Open problems](papers/04/questions.md) |
| The Long Way Home | Long periods on rings, a cubic construction, a uniform upper bound and exact maxima through 46 cells | [Proof checks, witnesses and data](papers/longwayhome/README.md) |

Shared algorithms live in [sardines](sardines/). Paper-specific experiments and data live together under [papers](papers/). The [series guide](papers/README.md) describes how to add a paper without moving prior results.

## Research process 

The model and the initial research questions came from the human researcher. ChatGPT contributed substantially to mathematical exploration, proof drafts, implementation, experiments and exposition. The repository includes checks that readers can run independently. This is a working research collection. No novelty or peer-review claim is implied.

## Contributing

Sardines on a Lattice is an open-ended exploration of cellular automata by humans and AI. Contributions are welcome, from curious patterns and computational experiments to counterexamples, conjectures and mathematical proofs. Feel free to open an issue or submit a pull request.
