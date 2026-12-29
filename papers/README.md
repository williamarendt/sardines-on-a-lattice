# Research series

Each numbered directory is a stable home for the experiments, data and result index of one paper. [01](01/README.md) studies the framework and rule 3240. [02](02/README.md) studies one-dimensional channels, least periods and boundary effects. Its [interactive companion](../channel.html) works offline.

[03 · Nine Ticks in the Dark](03/README.md) studies identification from counts, sampling with and without errors, oriented triples and permanent ambiguity. Try the [offline listener](../dark.html) and see the [six open problems](03/questions.md).

[04 · The Geometry of a Shoal](04/README.md) classifies straight edges and proves quadratic growth from a single hole. Compare opposite stripes with the conjectured common triangle in the [offline explorer](../geometry.html). See the [five open problems](04/questions.md).

[The Long Way Home](longwayhome/README.md) is an unnumbered companion to Paper II. Its construction, upper bound and ring census can be checked independently. Unnumbered companions use descriptive directory names.

For a numbered paper, take the next two-digit directory, add its own README, experiments and data, then add one row to the root index. Move reusable algorithms into `sardines/` only when their conventions are documented and tested. Keep the old verification command working. Include open problems in each paper and link them from its index. State the known bounds and the assumptions under which they hold.

For a public release, record the paper version and the matching repository tag or commit in the paper index. Keep working manuscripts, editor files, local runs and third-party PDFs outside the release. A paper can link to its preprint without duplicating the manuscript here.
