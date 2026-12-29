# Rainbow $K_{2,4}$ near partitions into fifteen twin classes

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex · 29 December 2026

**Partial result for [Erdős–Tuza 811 in eight colors](https://github.com/1337isnot1337/solved-conjectures/issues/3074).**
A twin class has monochromatic internal edges. Each outside vertex sends a single
color into the class, which may depend on the outside vertex. A rainbow copy
has two poles and four other vertices with all eight cross edges differently
colored.

**Theorem.** There are constants $\delta>0$ and $d_0$ with the following
property. Let $d\ge d_0$ be even. In an eight-coloring of $K_{8d+1}$ let
every vertex have degree $d$ in each color. If recoloring at most $\delta d^2$
edges gives a partition into at most **fifteen** twin classes, then the
original coloring contains at least $\delta d^6$ rainbow copies of $K_{2,4}$.

The [two-full-class theorem](https://github.com/1337isnot1337/solved-conjectures/blob/27158282c228bb6dd2e0ee0bf11b16065a71d26a/research/erdos-tuza-rainbow-k24/two-full.md)
gave fourteen. A full class has size $d+o(d)$. The additional case has
just one such class in the limit. We use symmetry
to count how often a fixed row agrees with the other rows. This forces a
score of at least ten, while a finite check gives at most eight.
[An example below](#why-the-extra-case-matters) separates the two hypotheses.
There is no assumption here that a general counterexample must have a small
twin partition. The unrestricted question remains open in this work.

## From colorings to a finite table

If the theorem failed, taking $\delta=1/n$ and $d_0=n$ would give a
sequence with $d\to\infty$, $o(d^2)$ changes and $o(d^6)$ rainbow copies.
The modified coloring still has $o(d^6)$ copies, since each recolored
edge affects $O(d^4)$ choices. The sum over all vertices and colors of
the absolute degree errors from $d$ is at most four times the number of
changes.

The coloring between any two distinct classes is constant by the twin condition
at both ends. Pass to a subsequence fixing the number of classes and
their symmetric color table $L$, with internal colors on its diagonal
(arbitrary for singletons). Also take limits $w_i$ of all class sizes
divided by $d$. Delete classes of zero limiting weight. For each remaining
row $i$ and each color $c$,

```math
\sum_{j:L_{ij}=c}w_j=1.
```

Indeed, the color degrees are constant throughout class $i$, which has
$\Omega(d)$ vertices. Its per-vertex error in each color is $o(d)$.
The internal color loses only one neighbor per vertex.

For any two distinct rows $u,v$, put an undirected edge between different
colors $L_{uj},L_{vj}$ for every column $j$. A perfect matching on the
eight colors would give four distinct columns. Each pole and each column
can be realized in $\Omega(d)$ ways even after excluding previously chosen
vertices. This includes columns indexed by a pole class, where the diagonal
entry denotes an internal edge to a **different** vertex. The multiplicity
per copy is bounded. Hence no pair of rows has a perfect matching.

Each row partitions at most fifteen positive weights into eight nonempty
groups of weight one. A singleton group is necessary and its weight is one.
Conversely, a weight-one class occupies a singleton group in every row.
If there are two such classes, each has size $d+o(d)$, so the
two-full-class theorem applies to the original sequence with the very
same edits. This contradicts the assumed copy count.

There is therefore exactly one weight-one class. The other seven groups in
each row have at least two members each. We must have precisely fifteen
indices and each of those seven groups is a pair. This conclusion needs
no equality between the two weights in a pair.

## Counting agreements

Label the weight-one index 0 and its internal color 0. Number the other
indices so that row 0 is

```text
0 11 22 33 44 55 66 77
```

Write $P_g$ for the pair of positions $2g-1,2g$ and $J$ for the fourteen
indices from 1 to 14. For $i\in P_g$, row $i$ starts with $g$ and uses
each color except $g$ exactly twice on $J$. By symmetry column $i$ has
the same multiplicities. In particular every entry in columns $P_g$
on rows $J$ differs from $g$.

Say a row *splits* a pair if its entries there differ. Choose a row of
$J$ splitting as many pairs as possible. By relabeling colors and indices
we can take this row at position 1, with partner 2. Denote the row by $a$.
Put $I=J\setminus P_1$. For each $z\in J$ let $s_z$ be the indicator
that row $z$ splits $P_1$. For $i\in I$ let

```math
e_i=\#\{z\in J:L_{iz}=a_z\},\qquad h_i=1+s_i-e_i.
```

In column $z\in J$ there is exactly one other row of $J$ agreeing with
row 1. This row is 2 precisely when $s_z=0$, since
$L_{1z}=L_{z1}$ and $L_{2z}=L_{z2}$. Counting agreements with $I$ gives

```math
\sum_{i\in I} e_i=\sum_{z\in J}s_z,\qquad
\sum_{i\in I}h_i=12-s_1-s_2\ge 10.
```

Keep only rows with $h_i>0$. Their sum is still at least ten. Each kept
row either has no agreement with $a$ on $J$, or has exactly one and
splits $P_1$. This lets us test just a subset of the other rows, without
having to construct the entire table.

## The finite check

The primary [C++17 checker](fifteen.cpp) maximizes the sum over the
following relaxation.

1. For a row in $P_g$ start with $g$. Recursively place two copies of
   every color except $g$ on $J$, excluding $j$ in block $P_j$.
   First sort within each pair. Reject a perfect matching against row 0.
   Swapping within pairs preserves that test because row 0 is constant
   there. Restore every distinct orientation for use as a candidate.
2. For the distinguished row $a$, keep position 1 fixed. **Both orders**
   of positions 1 and 2 must be tried when they differ, since position 1
   is the diagonal. Sort only the other six pairs. Permute colors 2 through
   7, moving their pairs by the same permutation and sorting again inside
   each of the six pairs. Keep the lexicographically least row in each orbit.
   These operations are simultaneous index relabelings and color renamings.
   They preserve all constraints and the choice of a row with most splits.
3. For each $i\in I$ admit a candidate row $b$ from step 1 in the group
   of $i$ if $b_1=a_i$, it splits at most as many pairs as $a$, it has
   positive score and it has no perfect matching against $a$.
4. Choose candidates at distinct positions. At positions $i,k$, rows
   $b,c$ must satisfy $b_k=c_i$ and have no perfect matching together.
   In each column of $J$ any one color occurs at most twice among all
   chosen rows **including** $a$. The checker enforces this last condition
   with a counter for each column and color.

The matching test takes the first unused color and tries every unused
neighbor recursively. Removing the two endpoints accounts for exactly
one edge of any perfect matching. The empty set succeeds. For step 4,
`maximum` tries each possible first choice, retaining only later compatible
candidates for recursion and restoring the counters on return. The empty
choice scores zero. Every feasible subset occurs in increasing list order,
and column counts cannot decrease on adding rows. In particular the
positive-score rows of a putative table would survive every test.

| Pairs split by $a$ | Representatives | Candidates across them | Largest score sum |
| ---: | ---: | ---: | ---: |
| 0 | 4 | 522 | 6 |
| 1 | 0 | 0 | — |
| 2 | 6 | 1,425 | 8 |
| 3 | 12 | 4,508 | 6 |
| 4 | 8 | 6,765 | 5 |
| 5 | 10 | 11,198 | 4 |
| 6 | 7 | 3,382 | 5 |
| 7 | 5 | 5,583 | 8 |

The maximum is eight. This contradicts the lower bound ten and proves
the theorem. At sixteen indices a row could have eight pairs and no
singleton. The argument does not force the distinguished full class there.

## Why the extra case matters

There are exactly balanced examples covered by this theorem that cannot
be changed into examples with two disjoint twin classes of size $d+o(d)$
by $o(d^2)$ edits.

Take $d$ a positive multiple of 32. Begin with a class $F$ of size $d$
and fourteen classes $(i,b)$ of size $d/2$ for $1\le i\le 7$ and
$b=0,1$. Color $F$ internally 0 and its edges to $(i,b)$ by $i$.
For $(i,b),(j,t)$ use the following colors, including internal edges.

* For $b=t$ use the bitwise exclusive-or of $i,j$.
* Otherwise use $\pi((\pi(i)+\pi(j))\bmod 8)$, where $\pi$ interchanges
  3 and 4 and fixes the other labels.

Both operations have identity 0 and each row permutes the colors.
At a vertex of $(i,b)$ each half of the paired classes supplies
each color except $i$ once in blocks of size $d/2$, and $F$ supplies
color $i$. At $F$ the two blocks of each label together have size
$d$. Thus counting each vertex itself once in color 0 gives degree $d$
in every color. All fifteen rows are distinct. Within a label $i$, the two
translations differ because exclusive-or by $i$ has order two, whereas
the second translation has order greater than two unless $i=3$.
For $i=3$ the translations send 1 to 2 and 5 respectively. Different
labels are separated by the column of $F$.

To add a vertex $v$, for each unordered pair of classes $A,B$ of
nonzero cross color $c$, match $|A||B|/(8d)$ vertices of $A$ to as many
of $B$, taking all these matchings vertex-disjoint. The sizes are integral.
In $A$ each nonzero color requires $|A|/8$ vertices, so the choices fit.
Recolor the matched edges 0 and join their endpoints to $v$ in their old
color. Join all unused vertices to $v$ in color 0. Every old vertex
gains its missing incidence in color 0, and $v$ sees $d$ vertices in
each color by summing $|A|/8$ over all classes, including the unused
eighth for color 0. Restoring the matchings and putting $v$ in $F$ with its
prescribed edges costs $O(d)$ changes.

Any vertices in distinct original classes disagree on at least $d/2-2$
other vertices before repair, by distinctness of the rows. After repair
and any further $o(d^2)$ edits, all but $o(d)$ old vertices have had
only $o(d)$ incident changes, by averaging. Two such vertices from
different classes still cannot be twins. Thus any twin class of size
$d+o(d)$ must use $d-o(d)$ vertices of $F$, ruling out two disjoint
ones. This also precludes proximity to a partition into fourteen classes.

## Reproduction and scope

Run in this directory with a C++17 compiler and Python 3.10 or later.
Both implementations use only the standard library. The recorded run
used Apple Clang 21.0.0 and Python 3.14.2.

```sh
c++ -O3 -std=c++17 fifteen.cpp -o /tmp/k24-fifteen
/tmp/k24-fifteen
/tmp/k24-fifteen --detail > /tmp/k24-cpp
python3 -B replay_fifteen.py > /tmp/k24-python
LC_ALL=C sort /tmp/k24-cpp > /tmp/k24-left
tail -n +2 /tmp/k24-python | LC_ALL=C sort > /tmp/k24-right
diff -u /tmp/k24-left /tmp/k24-right
python3 -B fifteen_example.py
```

The [Python replay](replay_fifteen.py) derives its own row set. Double
column 0, group the columns by their row-0 color and connect that color
on the left to the candidate color on the right, with multiplicities.
Every vertex of this bipartite multigraph has degree two. Alternating
edges on each even cycle (including a double edge) gives two permutations.
Both send 0 to 1 after normalization and both are fixed-point-free.
A matching in either support persists in their union. Trying every
unordered pair of such permutations whose union passes the test therefore
covers the normalized rows. The replay lists all 105 perfect matchings
directly, marks whole orbits, and searches by position using bit sets
for the column counts.

Expect 8,730 unordered pair patterns for group 1, 175,936 oriented rows
per group, 52 distinguished rows and 33,383 candidates in total.
Each detail line gives the fifteen digits of the distinguished row,
the candidate count and the maximum. The diff should be empty.
[The example check](fifteen_example.py) verifies the table, the agreement
identity and the degree repair for $d=32,64,96$, then detects an intentional
single-edge error at each size.

As a control, suppressing the column limit of two in a test copy of the
C++ checker lets the search reach ten. Likewise, sorting the first pair
without trying its reverse loses representatives and trips the count check.
In separate instrumented runs we compared the sorted lists of all
1,231,552 oriented rows and all 33,383 candidates with their positions
and scores across the two implementations. Both lists matched exactly.

This is a computer-assisted proof submitted for review. Both implementations
are by the same collaboration. They share the mathematical reduction.
There is no external referee report or Lean proof.

## Sources and prior work checked on 29 December 2026

* [Erdős and Tuza](https://doi.org/10.1016/S0167-5060(08)70377-7), as
  restated in [Axenovich and Clemen, Question 1.1](https://arxiv.org/pdf/2209.13867#page=2),
  and the [Erdős 811 discussion](https://www.erdosproblems.com/forum/thread/811)
  give the problem and balance convention.
* [OpenAI Codex and Cinna Davis](https://github.com/1337isnot1337/solved-conjectures/blob/07c9cd155fb7265276ac1a6ab9ad186dc87de626/research/erdos-tuza-rainbow-k24/five-full.md)
  proved the five-full-class result in this campaign. The
  [two-full-class argument and checker](https://github.com/1337isnot1337/solved-conjectures/pull/3847)
  handle all limits here except the one-full-class case. The latter is
  where the agreement identity and the new enumeration enter.
* [Javi Lopez's biclique results](https://github.com/Javilop/erdos-811-bicliques/tree/08cff0ce5cff7bdc1be22a1a384b7f1fee1ff564)
  leave $K_{2,4}$ and $K_{3,4}$ outside that classification.
  The [ten-color bound](https://github.com/6l5uar/erdos-811/blob/d61fd665ac770863b90bb0aa588e5b93bca61bbe/lean/Erdos811/K2rSharp3rMinus2.lean),
  [quotient experiments](https://github.com/6l5uar/erdos-811/blob/d61fd665ac770863b90bb0aa588e5b93bca61bbe/research/v2_5/diagnostics/probe_k24_k25_quotient.py)
  and [general biclique estimates](https://github.com/6l5uar/erdos-811/blob/245b691ff13245694bdafa42fb8616d2347576b5/lean/Erdos811/KabMatchingLaw.lean)
  of `6l5uar` do not give this eight-color partition statement.

A bounded search of the two branches, issues and pull requests, nearby
GitHub projects, formal statements and indexed literature found no prior
proof of this fifteen-class assertion. This does not establish priority.
