# Which stocks can three cheap sections actually cut?

A computer-assisted local classification for [Erdős 769](https://users.renyi.hu/~p_erdos/1974-27.pdf#page=3), contributed by Mikita Aharodni with OpenAI Codex assistance in research, implementation, writing and checks.

**Claim for review.** In a finite dissection of a unit cube into positive axis-parallel cubes with disjoint interiors, choose one interior plane perpendicular to each coordinate axis. Each plane avoids parallel tile faces and has cost at most 47, where a square of side $s$ costs $1/s$. Suppose at least one tile misses all three planes. The multiset of sides of the tiles cut by at least one plane, counting each tile once, is called the stock. **Exactly 92 stocks occur** when the total number of tiles is unrestricted.

This gives a necessary condition for 47 pieces. In each direction the integral of the section cost is the number of pieces. We can choose one cheap plane per axis, and their union meets at most 36 pieces by the bound below. A certificate for a stock can have a different total after completion. The classification leaves the [full exclusion of 47](https://github.com/Ivaj1/erdos-769-cube-dissection/blob/99c4acb3d12eba32b71342b92e3cd619e1116d11/SOLUTION.md) dependent on the later arguments and computations.

## What changes in the reduction

[Ivaj, seven sizes, §§1–3](https://github.com/Ivaj1/erdos-769-cube-dissection/blob/99c4acb3d12eba32b71342b92e3cd619e1116d11/seven-sizes/Manuscript.txt) gives 138 safe initial rows. [Eight sizes, §16](https://github.com/Ivaj1/erdos-769-cube-dissection/blob/99c4acb3d12eba32b71342b92e3cd619e1116d11/eight-sizes/Manuscript.txt) already matches ordered lines for layer schedules. The extra question here is whether all cubes cut by just one plane can be placed **simultaneously**. Their missing coordinates can be moved to the stock grid by the rounding argument below.

| Test | Stocks | Componentwise minimal within their own support |
| --- | ---: | ---: |
| Published initial rows | 138 | 73 |
| Ordered line matches with compatible cut positions and packing bounds | 100 | 57 |
| Simultaneous placement, with explicit witnesses | 92 | 51 |

All 18 sets of distinct lengths survive. For example, on grid 10 with sides 4, 3 and 2, the minimum stock size rises from 22 to 24. Across the 92 realizable stocks, 45 cross-area lower bounds improve. Keep the published inputs unchanged when reproducing earlier counts and hashes.

## Reproduction

Run in this directory with Python 3.10+ and assertions enabled. Only the standard library is needed. The first command generates all cases with no input files. The checks were run with CPython 3.14.2.

```sh
python3 -B check.py
python3 -B check.py --table
python3 -B check.py --show
python3 -B controls.py
```

After the summary, `--table` prints the 92 rows in the format of `tri.txt`, with the strengthened area bound. The columns are grid $q$, area in grid units and decreasing side/count pairs. With `--show` each certificate instead has grid $q$, three cut indices and a sequence of $(x,y,z,s)$ boxes given by lower corner and side. Cut index $j$ denotes $j+1/2$ in grid units. [The certificate check](packing.py) verifies the stock, containment, separation, missed volume, section areas and exact reciprocal costs directly.

For comparison from a checkout of [Ivaj's repository at 99c4acb](https://github.com/Ivaj1/erdos-769-cube-dissection/tree/99c4acb3d12eba32b71342b92e3cd619e1116d11), set `upstream` to its root. With this directory directly inside that repository, run

```sh
upstream=..
python3 -B check.py --compare "$upstream/seven-sizes/reference" --compare "$upstream/ten-plus"
python3 -B controls.py "$upstream/seven-sizes/reference/witnesses.json"
```

Both tables agree on all 17 square inventories and cover all 100 aligned stocks with conservative cross areas. There are strict improvements on 53 of those 100 rows, including the eight rows eliminated by simultaneous placement. [Controls](controls.py) recover 230 cheap triples with unused volume across the supplied examples, giving 14 stocks, and test the cross bounds at every layer. They also reject a missing cube, a duplicate, an escape and displaced cuts.

## 1. Generating every cheap square

For $m$ squares with sides $s_i$ and cost $W$, Hölder gives $m^3\le W^2\sum s_i^2=W^2$, hence $m\le13$. At 13, some generic line meets $h\le3$ squares since the mean is $\sum s_i\le\sqrt{13}$. No square fills the board, so $h=2$ or $3$. Their total length is 1, total cost at least $h^2$ and area at least $1/h$. Applying the same inequality to the other squares gives

$$
W\ge h^2+\sqrt{(13-h)^3/(1-1/h)}>47.
$$

Thus $m\le12$. Also, every generic line has $h^2\le47$, so $h\le6$.

**Band matrices.** Split the two axes at all square boundaries, into $k$ and $l$ open bands. Let $U,V$ have one row per square, with ones on its consecutive bands in the respective axis. Each band pair lies in exactly one square, hence $U^T V$ is all ones. Both matrices have full column rank. For example, if $Ux=0$, the prefix sums of $x$ agree at the ends of every square span. Each noninitial level is the right end of some square, by coverage immediately to its left. Following decreasing endpoints reaches the left wall.

If $Ux=Vy$ and $\sum x_i=0$, then $\lVert Ux\rVert^2=x^T U^T V y=0$, so $x=y=0$. Consequently $k+l\le m+1$. Exchanging axes if necessary, take $k\le l$, so $2\le k\le6$.

For its vector $w$ of widths, $Uw$ lists all sides and $U^T U w=\mathbf 1$ by transverse coverage. Write $M=U^TU$ and $G=M-\mathbf 1\mathbf 1^T$. Cauchy–Schwarz for the positive definite form $M$ gives $G\succeq 0$ with kernel exactly the span of $w$, since $w^T M w=1$. Every proper leading block is positive definite because $w$ has full support.

**Enumeration.** [sections.py](sections.py) scans bands from left to right. At each step choose nonincreasing counts $c_0,c_1,\ldots$ of squares starting here and reaching each remaining band. Adjacent differences, with a final zero appended, give the span multiplicities. At least one square starts and at least one ends at every internal level. At least two meet each outer wall. Reserve one start per later band, allow at most six live squares per band and forbid a full-width square.

The new rows add $c_{\max(i,j)}$ to entry $(i,j)$ on the remaining bands. The previous Schur complement can receive this block directly because the new rows vanish in earlier bands. Start with the negative all-ones matrix. After the addition, the first row is final. Its pivot must be positive before the last band and the row must have a negative entry to annihilate the positive remaining widths. If the current block is $P/d$, eliminating its first row and column gives entries

$$
(P_{00}P_{ij}-P_{i0}P_{0j})/(dP_{00}).
$$

The last scalar must vanish and fixes the last start count. Back-substitution with last width 1 gives all widths up to scale. Keep positive widths, clear denominators, take out the common gcd and test cost exactly. All computations use integers or fractions.

This gives 17 inventories. In each, a generic line expresses any square endpoint as a prefix sum of sides, so all placements lie on the inventory grid. Filling the leftmost lowest empty cell is exhaustive because a covering square cannot extend below that cell or leftward in its row. Trying every remaining fitting side yields 426 layouts, counting orientations separately.

## 2. Joining three layouts

[check.py](check.py) uses a common denominator for all layouts. In a layout on axes $x,y$, mark one open band of each axis. Record both ordered partitions through the marked cell. Label each by its sequence of lengths and the start coordinate of the interval containing the crossing. The labels fix the side and position of the central square along the respective axes.

Join layouts on $xy,yz,zx$ with identical labels on each common line and nonempty open intersections for the two marks on each axis. Reflect the axes independently to put the central cube's midpoint in the lower half of each axis, then permute axes to sort the three labels. Every layout orientation was generated and equality is allowed throughout these symmetry choices.

The stock is the three square inventories minus the three line inventories plus one central tile. Its volume must be less than one, and the two largest sides sum to at most one by separation. At most $\lfloor 1/s\rfloor^3$ sides can be at least $s$. Indeed, place $\lfloor1/s\rfloor$ points with equal gaps including the end gaps on each axis. All gaps are shorter than $s$, so the product grid stabs each such cube in its interior.

For a new plane normal to $x$, the already fixed squares contributed by the $xy$ and $zx$ layouts have area equal to the sum of their transverse squared sides minus the squared side on their common line. This is constant between successive breakpoints of both layouts and the line. Take the minimum over these intervals, all three directions and all aligned realizations of the stock. This gives a lower bound even when some alignments do not extend to packings.

## 3. Extending all three sections at once

Work in the primitive grid of the stock, with integer outer side $q$. Every section coordinate within its plane is integral by the prefix-sum argument. A cube meeting at least two planes has all its coordinates fixed by the common line matches. Two such cubes share a plane, so they are separated. A cube meeting only one plane has just one unknown lower coordinate $u$ normal to its plane.

**Rounding lemma.** Perturb the three cuts inside their open bands so none is integral and all incidences stay unchanged. For a cube of integer side $s$ meeting only the plane at $t\in(j,j+1)$, replace $u$ by

$$
u'=\min(j,\lceil u\rceil).
$$

Since $u<t<u+s$, we have $j+1-s\le u'\le j$. Also $u'$ is either the floor or the ceiling of $u$ and equals $u$ if integral. Thus it preserves every weak upper or lower bound with integer right side.

For any pair, take a separating axis of the original packing. The two coordinates along that axis cannot both be free, since then both cubes cross the same plane. With one free coordinate the separation is a weak bound with integer right side. Hence all separations and box bounds survive simultaneous rounding. Transverse coordinates of each singly cut cube stay fixed, so it still misses the other two planes. Moving every cut to its cell midpoint now preserves the three sections.

[packing.py](packing.py) tries every triple of grid cells in the intersected bands. For each free coordinate it tries the integers from $\max(0,j+1-s)$ through $\min(j,q-s)$, discarding collisions with fixed boxes. Recursively choose a smallest domain, try each option and remove intersecting choices elsewhere. Further placement searches for a stock stop only after a checked certificate has been found for it. The cross-area calculation still visits all aligned cases.

The eight aligned stocks with no placement are listed below. Counts follow the indicated decreasing side order.

| Grid | Sides | Excluded multiplicity vectors |
| ---: | --- | --- |
| 6 | 3, 2, 1 | (6, 2, 9), (6, 3, 7) |
| 7 | 4, 3, 2, 1 | (1, 5, 7, 7) |
| 9 | 4, 3, 2 | (2, 12, 9), (3, 9, 12), (3, 12, 7) |
| 10 | 4, 3, 2 | (8, 7, 8) |
| 11 | 5, 4, 3, 2 | (3, 5, 9, 7) |

Conversely, each accepted packing is on an integer grid. Fill every unoccupied unit cell by a unit cube. The three sections are already covered and no new cube meets them. This realizes each of the 92 stocks in a full dissection, completing the local classification.

The implementation was developed with the manuscripts and published counts available. This is an AI-assisted computational check, with no claim of formal verification, human peer review or priority for the general problem.
