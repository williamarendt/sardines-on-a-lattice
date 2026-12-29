# Five questions about a single hole

[Paper IV](README.md) · [Interactive comparison](../../geometry.html) · [Numerical histories](data/history.csv)

Use one missing cell at the origin of the occupied plane unless a question changes the seed. Compare configurations in the same orientation, without translating them. The enclosing box at tick t is [−t,t] × [0,2t].

## 1. Does a common triangle persist?

Do rules 720 and 3240 agree at every site with t ≤ c < 2r and r ≤ t, for every tick? All 302,875,264 site-time pairs through tick 1,536 agree. Replacing the lower bound on c by 5 fails at tick 14 at (3,5). A proof must address signals crossing the sloping side. If the proposed triangle fails, find one of quadratic area that persists.

## 2. Can one picture replace two?

Let E(t) count sites at which 720 and 3240 disagree. Proposition 7.2 gives a lower limit of at least 1/21 for max(E(t), E(t+1)) divided by t². Is the lower limit for E(t)/t² itself positive? Investigate the other five pairs in [pairs.csv](data/pairs.csv) as well.

## 3. Where is the other side of the striped region?

Let j = 2t − c, i = t + r and k = t − r. For rules 3240 and 3234 the middle band has an exact terminal column, asymptotic to t/4. The boundary on the lower side has a correction of period four in j. On the upper side the proof uses i ≥ j + 4. Locate the first failure above the middle band and determine whether its slope is the same in both rules.

## 4. How empty is the sea?

For each of the twelve rules in [catalogue.txt](data/catalogue.txt), does the hole count divided by (2t+1)² converge? The lower limit is at least 1/12 for 3240 and 3234. Each rule contributes the same leading number of holes inside the proved triangle. Are their overall limits equal if they exist? Do any of the other ten rules have a positive lower limit?

## 5. What can be changed without moving the stripes?

Replace the single hole by a nonempty finite set. The upper edge law still holds. Determine when a translated region of the same opposite phases persists. Begin with two holes at varying horizontal and vertical separation, and test which features of the two outer columns are necessary.
