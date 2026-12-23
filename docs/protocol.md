# SCA1 · Rule identifiers

A **rule** is a choice of local table within a family. A **model** adds a domain and boundary. A **run** also supplies the initial configuration. A measurement needs both a time and an observable. Only the first layer receives a rank.

## Update

States are binary. Use 1 for occupied and 0 for empty. Count occupied neighbours as integers, excluding the centre, in the old state. Every zero-count cell is occupied at the next tick. At positive counts only occupied cells emit, each to the port selected by its count. Take the union of zero-count sites and arrival sites. Signals may cross, exchange positions or coalesce. No particle identifiers survive an update.

## Grammar and ranking

`SCA1[dimension;geometry;count;ports;table;group;rank]`

For example, `SCA1[2;SQ;M1;M1;B;D4;3240]` has short form `SCA1:SQ8:3240`. A numerical rank always needs a family. Every rank starts at 1. Leading zeros are immaterial. The table is the lexicographically least word in its orbit, and ranks sort those words in increasing order. Group elements permute spatial ports and, when applicable, cell types. The integer count labels never change.

- **B** uses a bijection. The entry at port i records the count that sends a signal there. Counts run from 1 through the degree.
- **BP** and **BI** concatenate the two triangular inverse words, A first. BP requires equal words in the opposite port frames. BI allows independent words.
- **F** records one-based destination indices in increasing order of counts. This release tabulates F for nearest neighbours on a line.
- **E1** means shared facets, **Er** the first r graph-distance shells. **M1** includes every noncentral offset of supremum norm one. **C18** omits cube corners. Counts and ports have separate fields so later families can use distinct templates.

| Key | Family fields before rank | Ordered ports | Classes |
|---|---|---|---:|
| LN2 | 1;LN;E1;E1;B;C2 | −1, +1 | 1 |
| LN2F | 1;LN;E1;E1;F;C2 | −1, +1 | 2 |
| LN4 | 1;LN;E2;E2;B;C2 | −2, −1, +1, +2 | 12 |
| SQ4 | 2;SQ;E1;E1;B;D4 | N E S W | 3 |
| SQ8 | 2;SQ;M1;M1;B;D4 | N NE E SE S SW W NW | 5,040 |
| TR3P | 2;TR;E1;E1;BP;D6 | A then B | 1 |
| TR3I | 2;TR;E1;E1;BI;D6 | A then B | 5 |
| HX6 | 2;HX;E1;E1;B;D6 | Six axial offsets below | 60 |
| CU6 | 3;CU;E1;E1;B;Oh | +x +y +z −x −y −z | 15 |
| CU18 | 3;CU;C18;C18;B;Oh | CU6 then edge offsets | 18! / 48 |
| CU26 | 3;CU;M1;M1;B;Oh | CU18 then corner offsets | 26! / 48 |

The two large cube families support orbit minimization and class counts. Their full lists and rank lookups are omitted. All remaining families are enumerated. Different families may share a local update.

### Spatial conventions

- Square rows increase southwards and columns eastwards. D4 has eight elements. On SQ8 a quarter-turn advances two ports. A 45-degree rotation does not preserve the square lattice. The canonical word places the least axial label at N and the smaller of the two flanking labels at NE.
- In triangular cells, A(i,j) sees B(i,j), B(i−1,j), B(i,j−1), in order. B(i,j) sees A(i,j), A(i+1,j), A(i,j+1). D6 permits simultaneous permutations of the three ports and exchange of A and B. The five BI orbit sizes are 6, 6, 6, 12 and 6.
- Hexagonal cells use axial offsets (1,0), (0,1), (−1,1), (−1,0), (0,−1), (1,−1) starting east, counterclockwise. D6 has twelve elements.
- Cube symmetries are the 48 signed coordinate permutations. Each appended group of offsets is sorted lexicographically. Store multi-digit labels as integer tuples.
- The line uses reflection and identity. An equivalent table in different coordinates requires the same transformation of initial states, boundaries and observations.

### Boundaries

| Code | Exterior used in counts | Treatment of escaping arrivals |
|---|---|---|
| NONE | Infinite lattice | No boundary |
| P | Periodic | Wrap each spatial coordinate |
| A0 | Empty | Discard |
| ST0 | Empty | Stay at source |
| R0C | Empty | Reverse each escaping component, keeping the others |

R0C is implemented for orthogonal unit steps and side lengths at least two. Periodic counts in the finite reference implementation retain port multiplicity. The specialized SQ8 torus routines require both sides at least five. Triangular arrays have shape (rows, columns, 2), with type A at index 0. NONE is implemented for selected finite differences in rule 3240.

## Examples in Python

```python
import numpy as np
from sardines.catalogue import identify, representative
from sardines.finite import step
from sardines.rule3240 import step_holes_set

assert identify("SQ8", (2,3,4,5,6,7,8,1)) == 3240
assert representative("SQ8", 3240) == (2,1,8,7,6,5,4,3)
a = np.tile([1,1,0,1,1,0,0], (6,1))
assert np.array_equal(step(a), np.roll(a, -1, axis=1))
assert len(step_holes_set({(0,0)})) == 4
```

When recording a new run, include the full rule string, orientation, shape, boundary, initial bitmap or finite difference set, time, observable and any search cutoff. A nominal random density alone cannot reproduce a trajectory.
