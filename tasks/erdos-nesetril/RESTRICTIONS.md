# Strong 29-edge-coloring on 58 selected edges in degree five

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex, 26 December 2026

[Issue 339](https://github.com/1337isnot1337/solved-conjectures/issues/339#issuecomment-8089313754) · [Integer check and enumeration](check_58.cpp)

Let $`G`$ be finite and simple with maximum degree at most five. Two edges conflict when they meet or an edge of $`G`$ joins their ends. Write $`H=L(G)^2`$ for the conflict graph. Throughout, deleting a vertex of $`H`$ leaves the corresponding edge of $`G`$ available to witness conflicts.

**Theorem.** Every induced subgraph of $`H`$ on at most 58 vertices is 29-colorable. In fact, every induced subgraph minimal under vertex deletion with chromatic number above 29 has connected complement.

**Corollary.** Call an edge high if its endpoint degrees sum to at least nine. If at most **39** edges of $`G`$ are high, then all edges have a strong 29-coloring. There is no bound on the number of low edges. The node threshold in [the tree routing criterion, Theorem 2](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md) can also be raised from 32 to **39**, keeping six routes per tree edge.

Indeed, Theorem 3 of that note reduces existence, for at most 39 high edges, to coloring the restriction to those edges. Apply the theorem above. This does not prescribe a coloring to be extended. In the proof of Theorem 2 the one-node case now follows with 39. The cuts, the temporary hosts and the comparison of node loads in the induction step are unchanged. Each counted new route still has a distinct supporting route counted at that node, and the edge between new centers still has degree sum eight.

This gives the sharp palette in two restricted settings. In the five-cycle blow-up with consecutive part sizes $`3,3,2,2,2`$, all 29 edges conflict pairwise. The [unrestricted parity-refined question](https://arxiv.org/pdf/2210.05915v4#page=20) at degree five remains open here.

## A critical restriction

Suppose $`J`$ is an induced subgraph of $`H`$ minimal with $`\chi(J)>29`$. Call its vertices **red edges** in the host. Pass to the host induced by the $`m`$ endpoints of red edges. This loses no connector, since a connector joins two such endpoints. Degrees and neighborhoods below refer to this host.

Restoring any deleted vertex with a fresh color gives $`\chi(J)=30`$. Greedy restoration gives $`\delta(J)\ge29`$. Put $`n=|V(J)|=30+s`$. A red edge is **universal** if it conflicts with all other red edges. For any red $`xy`$, every other red edge conflicting with it meets

```math
X_{xy}=(N(x)\cup N(y))\setminus\{x,y\}.
```

Consequently $`d_J(xy)\le 5|X_{xy}|\le40`$.

As in [the critical graph reduction](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md), the components of $`\overline J`$ give completely joined factors. Chromatic numbers add, so each factor is vertex-critical. Denote its order, chromatic number and difference by $`n_i,k_i,s_i=n_i-k_i`$. Then $`\sum_i s_i=s`$. Singletons are precisely the universal edges. Every other factor has $`k_i\ge3`$, since the only vertex-critical graphs for one and two colors are $`K_1,K_2`$ and the complement of $`K_2`$ is disconnected.

By [Gallai's bound](https://www.sciencedirect.com/science/article/pii/S0095895603000698), also stated in [Theorem C here](https://arxiv.org/pdf/1911.09799v1#page=3), a nonsingleton factor has

```math
n_i\ge 2k_i-1,\quad s_i\ge2,\quad k_i\le s_i+1,\quad n_i\le2s_i+1.
```

For the version requiring criticality under edge deletions as well, take a minimal subgraph of the same chromatic number. Vertex criticality makes it spanning and edge deletions preserve connectivity of the complement.

In particular $`s=1`$ is impossible. There are at most $`\lfloor s/2\rfloor`$ nonsingleton factors, so the number $`U`$ of universal edges satisfies

```math
U\ge 30-s-\lfloor s/2\rfloor.
```

Every vertex in factor $`i`$ has at least $`k_i-1`$ neighbors there and at most $`s_i`$ nonneighbors in all of $`J`$. Thus the number $`P`$ of unordered nonconflicting red pairs satisfies

```math
2P\le\sum_i (2s_i+1)s_i\le (2s+1)s.
```

**Orders at least 42.** Every red edge has at least $`n-41=s-11`$ nonneighbors. There are no singleton factors. If there are $`f\ge2`$ factors then $`s\ge f(s-11)`$, so $`s\le22`$. But $`30\le s+f`$ gives $`f\ge8`$, whence $`s\ge8(s-11)`$ gives $`s\le12`$. This contradicts $`s\ge2f\ge16`$. Thus the complement is connected and Gallai gives $`n\ge59`$.

We exclude orders 30 through 41 below. The size assertion follows by taking a minimal obstruction inside any proposed counterexample on at most 58 vertices.

## Orders 39 through 41

Here $`U`$ is at least 17, 15, 14 respectively. Every universal edge has two degree-five ends and is in no triangle, since $`5|X_{xy}|\ge38`$ forces $`|X_{xy}|=8`$.

**At most two universal edges meet at a vertex.** Otherwise choose three at $`x`$, marking their other ends in $`A=N(x)`$. At most 25 red edges meet $`A`$. Each remaining red edge has both ends outside $`A\cup\{x\}`$ and must see all three marks between its ends. Let $`i(w)`$ count marked neighbors of an outside vertex. Then $`\sum_w i(w)\le12`$, and at most $`5-i(w)`$ remaining edges can use $`w`$.

Charge each such edge $`i(w)/(5-i(w))`$ at each end. Its total charge is at least $`1/4+2/3=11/12`$, by the splits $`1+2`$ and $`0+3`$ of the three necessary incidences and monotonicity. The available charge is at most 12. This allows at most 13 remaining edges, whereas $`n-25\ge14`$.

**Count around a universal edge.** Fix one, $`xy`$. Let $`A=N(x)\setminus\{y\}`$, $`B=N(y)\setminus\{x\}`$ and $`S=A\cup B`$. The parts are disjoint four-sets. The eight edges from the centers into their parts are arms. Let $`t`$ count nonred arms and $`k`$ count all host edges within $`S`$. All red edges other than $`xy`$ meet $`S`$. Summing degrees on $`S`$ gives

```math
n-1\le40-k-t,\qquad k+t\le41-n.
```

At most three universal edges meet the centers, including $`xy`$. At most $`k`$ more lie within $`S`$. Call an edge from $`S`$ to an outside vertex $`w\notin S\cup\{x,y\}`$ a spoke. Write $`h(w)=|N(w)\cap S|`$ and let $`l(w)`$ count universal spokes there. Then

```math
\sum_w h(w)\le32-2k,\qquad l(w)\le2.
```

If $`zw`$ is universal with $`z\in A`$, every red arm $`yb`$ in the other part needs $`wb`$ or $`zb`$. The symmetric statement holds from $`B`$. The two parts cannot both supply universal spokes at the same $`w`$. Otherwise every missed red arm endpoint needs an internal edge to a contributing endpoint in the opposite part. Those edges are distinct, since one end is missed and one is seen by $`w`$. This forces $`h(w)\ge8-t-k\ge6`$.

* If $`t=0`$ and $`k\le1`$, a contributor needs at least three opposite neighbors at $`w`$. Two contributors from one part would need all four opposite neighbors, since missing even one requires two internal edges. Hence $`l(w)\le h(w)/4`$. There are at most eight universal spokes, giving $`U\le12`$.
* Suppose $`k=0`$ and all $`t\ge1`$ omitted arms are in $`B`$, after exchanging parts if necessary. Let $`p,q`$ count universal spokes from $`A,B`$ respectively. Every outside vertex contributing from $`A`$ sees a fixed red arm endpoint in $`B`$, which has at most four outside neighbors. Thus $`p\le8`$. Each contribution from $`B`$ requires all four neighbors in $`A`$, so these contributions occur at distinct vertices. The two sets of outside vertices are disjoint. Counting the available 16 spokes from $`A`$ gives $`p+4q\le16`$, hence $`p+q\le10`$ and $`U\le13`$.
* The remaining possibilities have $`n=39`$. They are two internal edges, one internal edge and one omitted arm, or two omitted arms split between the parts. A single contributor needs at least two opposite neighbors. Two contributors need at least three. Missing two opposite vertices would cost four internal edges if both arms are red, or two internal edges in addition to an omitted arm. Both charges exceed the budget. Thus $`l(w)\le 2h(w)/5`$. It follows that
  $`U\le 3+k+\lfloor 2(32-2k)/5\rfloor\le16`$.

Each case contradicts the required number of universal edges.

## Bounding the support for orders 30 through 38

We give a small integer certificate for the large supports. The point is to count the missing conflicts seen from an endpoint while keeping the host and red neighborhoods separate.

Let $`R(x)`$ be the red neighborhood of $`x`$ and $`r=|R(x)|`$. For $`y\ne x`$ put

```math
\begin{gathered}
t=|R(y)|,\qquad j=\mathbf{1}_{xy\in E(G)},
\\ a=|R(x)\cap N(y)|,\qquad b=|R(y)\cap N(x)|.
\end{gathered}
```

Here $`1\le r,t\le5`$. If $`j=0`$, then $`a+t-b\le5`$ by counting neighbors of $`y`$ inside and outside $`N(x)`$. Similarly $`b+r-a\le5`$. Equivalently $`\max(a,b)+\max(r-a,t-b)\le5`$. For fixed $`x`$ the sums over all other endpoints satisfy

```math
\begin{gathered}
\sum j\le5,\qquad \sum a\le4r,
\\ \sum (b-jt)=-r,\qquad \sum t=2n-r.
\end{gathered}
```

Each red neighbor contributes at most four other neighbors to the second sum. For the third, count red incidences at neighbors of $`x`$, omitting the $`r`$ edges back to $`x`$.

Let $`M_x`$ be the sum, over red edges incident to $`x`$, of their numbers of nonconflicting red partners. Thus $`\sum_x M_x=4P`$. Choose an integer $`K>0`$ and functions $`g_r`$ on $`0,\ldots,r`$ satisfying

```math
g_r(a)+g_r(c)\le K\max(0,r-a-c).
```

For a red edge $`yz`$ outside $`N[x]`$, at most $`a+c`$ red neighbors of $`x`$ see an end of $`yz`$, where $`c=|R(x)\cap N(z)|`$. Hence at least $`\max(0,r-a-c)`$ edges at $`x`$ miss it. At a nonneighbor $`y`$ there are exactly $`t-b`$ red choices of the other endpoint outside $`N[x]`$. Summing the two charges of each outside edge gives

```math
\sum_{y\ne x}(1-j)(t-b)g_r(a)\le K M_x.
```

For each $`r`$ use five further integers $`A_r,B_r,C_r,D_r,E_r`$ with $`A_r,C_r\ge0`$. Define

```math
\begin{aligned}
T(x,y)={}&(1-j)(t-b)g_r(a)+A_r a
\\ &+B_r(b-jt)+C_r j+D_r+E_r t.
\end{aligned}
```

The [checker](check_58.cpp) verifies $`T(x,y)+T(y,x)\ge0`$ for every allowed tuple, interchanging $`r,t`$ and $`a,b`$ on reversal. Summing first over unordered pairs and then using the endpoint bounds yields

```math
\begin{gathered}
4KP\ge\sum_x L_{|R(x)|},
\\ L_r=-4rA_r+rB_r-5C_r
\\ \qquad-(m-1)D_r-(2n-r)E_r.
\end{gathered}
```

Minimize the right side over nonnegative real counts of the five degrees, with total $`m`$ and degree sum $`2n`$. A minimum uses at most two degrees. Indeed with three positive counts one can perturb them in both directions preserving both sums and move to a boundary without increasing the objective. For each $`r<t`$ with $`mr\le2n\le mt`$, the checker tests

```math
(mt-2n)L_r+(2n-mr)L_t
> (t-r)\,4K\lfloor s(2s+1)/2\rfloor.
```

This includes single degrees at the endpoints. If all these strict inequalities hold for one certificate, this support is impossible. The three tables in `certificates` were found by linear and mixed-integer optimization. Only the displayed inequalities and the supplied integers enter verification.

For each order below we check every $`\lceil2n/5\rceil\le m\le2n`$. Of 445 pairs, 429 are excluded. The 16 others are as follows.

| Red edges | Possible support sizes after this test |
| ---: | :--- |
| 30 | 12, 13, 14 |
| 32 | 13, 14 |
| 33 | 14 |
| 34, 35 | 14, 15 |
| 36, 37 | 15, 16 |
| 38 | 16, 17 |

## Coloring the remaining hosts

Enlarge the host on the same support by adding edges while the maximum degree stays at most five, until no further edge can be added. The vertices of degree below five now form a clique. Red edges and their original conflicts persist. Universality among the red edges persists as well. **Only the necessary conditions below are used after enlargement.** The complement count and criticality need not persist.

One vertex, labeled 0, meets at least $`q=\lceil2U_0/m\rceil`$ universal edges, where $`U_0=30-s-\lfloor s/2\rfloor`$. Let $`d`$ be its final degree. Mark $`q`$ such arms, with their other ends labeled $`1,\ldots,q`$. Write $`A=\{1,\ldots,d\}`$ for all neighbors of 0 and $`B`$ for the other vertices besides 0. For every marked $`i`$,

```math
5\big(d+d(i)-2-|N(i)\cap A|\big)\ge n-1.
```

In particular $`d\ge\max(q,\lceil(n-1)/5\rceil-3)`$. A red edge inside $`B`$ must see all marks between its ends. Call a pair in $`B`$ with this property compatible. If $`e`$ edges have at least one end outside $`B`$, we need at least $`n-e`$ compatible edges inside it.

The code checks that its 12 search jobs cover every remaining $`n,m,d`$. For fixed $`m,d`$, one may use smaller lower bounds on both $`n`$ and $`q`$, keeping a subset of the marked arms. This only relaxes the necessary conditions.

1. Enumerate the graph on $`A`$ up to permutations preserving the marked set. Keep a least bit pattern in each orbit. Discard an arm pattern if even final degree five cannot meet the displayed bound.
2. Decide the edges from $`A`$ to $`B`$ one row at a time. Vertices of $`B`$ with identical earlier neighbors can be permuted freely. For each group it suffices to take a prefix of each possible size. At a finished row enforce the degree bound and the clique condition on finished deficient vertices.
3. Among unfinished vertices of $`B`$ with room left, take one and try all subsets of the others as its remaining neighbors. Enforce the same clique condition. The sum of the smaller of free degree and number of possible compatible partners at each vertex bounds twice the number of compatible edges still available. Prune if this is insufficient. Continue after meeting the quota, since additional connectors can create conflicts.
4. At each leaf process **all** host edges once. Give the next edge a singleton color or pair it with an earlier singleton whose endpoints avoid both endpoint neighborhoods of the new edge. Those neighborhoods include the two new endpoints themselves. A paired color is retired. Thus every repeated color is an induced matching in the enlarged host.

Every leaf uses at most 29 colors. Restricting its coloring to the original red edges contradicts $`\chi(J)=30`$. This finishes the proof.

## Replay and scope

From this directory with a C++20 compiler, run

```sh
c++ -std=c++20 -O3 check_58.cpp -o check_58
./check_58
```

The last line is `PASS: 429 excluded, 16 small, 3358049 leaves`. Leaf counts include repetitions. For a check on the search, the nonzero counts in job order are 463, 134187, 2874713, 290060, 30591, 360 and 27675. The other five jobs give zero. Failure of an inequality required of a certificate, an uncovered support, a failed coloring or different replay totals stops the program. No solver or external certificate file is used.

Tested with Apple Clang 21.0.0, including address and undefined-behavior sanitizers. A separate local enumeration sorted the outside columns and processed the remaining vertices in label order. Its counts and sums of adjacency encodings agreed for all 12 jobs. It checked the color pairs by explicit endpoint comparisons. An integer dynamic program over degree multiplicities gave the same 16 surviving supports. Removing any one certificate leaves a gap in the stated job list. These are internal checks by the same author and AI assistant. Independent mathematical review is pending. There is no Lean verification.

The argument builds on the endpoint counts in the [pair-count experiment](https://github.com/1337isnot1337/solved-conjectures/tree/22756c2eea01b7a1519e5f118ea08836b07cbf7a/research/erdos-nesetril/pair-bounds) and the [degree-five reductions](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md) by OpenAI Codex and Cinna Davis. Here the endpoint charges allow missing conflicts, and we color whole enlarged hosts. The case $`n=30`$ also recovers the simple degree-five clique bound without invoking [Lu, Qiao, Ying and Song's strong clique result](https://arxiv.org/abs/2611.38638).

The [earlier size theorem](https://github.com/1337isnot1337/solved-conjectures/blob/3c2af38e69c9fca20b802462e0ad90aa096f2094/results/erdos-nesetril/PROOF.md) requires a nonnegative parameter that equals $`\lfloor60-5\cdot10^2/8\rfloor=-3`$ for 29 colors and degree sum ten. [Lu, Liu and Hu](https://doi.org/10.1016/j.dam.2023.11.023) assume maximum average degree below $`22/5`$. For example, the five-cycle blow-up above has average degree $`58/12`$ and adjacent degree-five vertices. The general [31-color theorem](https://github.com/1337isnot1337/solved-conjectures/blob/28d7851d71ff25b51720b281d3975f4f1babcff1/results/erdos-nesetril/degree-five-31.md) has a different palette. No priority claim is intended.
