# Open problems · Nine Ticks in the Dark

These six questions correspond to §10 of Paper III. Each assumes an infinite square lattice, one initial hole and a bijective direction table unless specified otherwise. Report times are known. For one hole the target is a class modulo square symmetry.

## 1. A single late report

Does any individual tick distinguish all 5,040 classes? No column through tick 100 separates them, while the pair (49, 100) does. The stronger claim that every sufficiently late column works is equivalent to every pair agreeing at only finitely many times.

Start with [counts.txt](data/counts.txt). The first field is an inverse word. Column t after that field is the report at tick t. Rule 3240 is alone at 41 and shares its answer with five other classes at 42.

## 2. Space in exchange for time

Let m(T) be the least number of initial holes needed to identify all 40,320 oriented tables by tick T. The known values are m(T) = 3 for T ≥ 8 and m(7) ≥ 4. Can four holes suffice by tick seven?

At the opposite end, 5,040 ≤ m(1) ≤ 287,972,739. Can fewer than a million holes suffice, and what changes if the holes must be connected? The eleven masks and weights of the current construction are in [first.txt](data/first.txt). A proposed improvement can be tested by computing one report per patch and taking a weighted sum for every permutation. The patch copies must have minimum Chebyshev distance greater than four.

## 3. A geometric explanation of nine

The six pairs still tied at eight are (150, 1350), (1137, 2370), (2263, 4888), (2266, 2368), (2324, 2423) and (2564, 3624). What bounds the duration of equal net losses once the pictures differ? Try distinguishing changes of direction that are masked by other arrivals from changes that alter the picture but preserve its size. Compare these pairs in the [offline viewer](../../dark.html).

## 4. Permanent ambiguity

Allow repeated ports, excluding tables with equal directions for counts seven and eight. How many distinct infinite count sequences occur? At tick 14 there are 1,830,350 prefixes and the family of 512 gives an upper bound of 1,834,561 on the eventual number. At what tick is the final partition attained? Does permanent equality of counts imply equality of pictures after one common change of axes?

The [catalogue](data/catalogue.txt) shows that five consecutive steps without a split do not certify stability. The [dictionary checks](checks.py) for two infinite agreements rely on the geometric proof in §8.

## 5. Reading with errors

One arbitrary wrong answer needs a deadline of at least 12. At that deadline, ten fixed readings or seven live readings suffice and both costs are sharp. How many batches attain seven? What are the earliest deadlines for smaller budgets? How many readings suffice by 19 when every answer may be off by one?

Adapt the two sets of candidates in [noise.cpp](src/noise.cpp). Use separate classes of remaining error allowances in the substitution model. For bounded numerical errors a candidate can survive several different answers to the same query.

## 6. More dimensions

For the cubic lattice with all 26 neighbours there are 26! / 48 classes. A single initial hole requires at least nine reports by the volume bound. Is any finite deadline sufficient? A negative example would consist of inequivalent bijections with equal reports at every tick.
