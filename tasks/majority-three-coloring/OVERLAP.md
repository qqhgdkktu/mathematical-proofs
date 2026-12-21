# Majority three-coloring at degree 73 with bounded intersections

Consider a finite loopless digraph on $n$ vertices with 73 distinct out-neighbors and 73 distinct in-neighbors at each vertex. Opposite arcs are allowed. Write $N_v$ for the out-neighbors of $v$ and $H_v$ for $N_v$ together with $v$. Use three common labeled colors. A vertex is good if at most 36 out-neighbors match its color.

**Theorem.** There are at least $2.9434^n$ colorings in which every vertex is good if either of the following conditions holds.

1. For all distinct $v,w$, the sets $H_v,H_w$ meet in at most five vertices.
2. For all distinct $v,w$, the sets $N_v,N_w$ meet in at most four vertices.

There is also a separate [block theorem](#a-different-sufficient-condition-for-large-intersections) allowing arbitrary intersections. It gives at least $1.8^n$ colorings if one partition into groups of at most three puts each out-neighborhood in at most 47 groups.

**Without any structural condition**, there exists an initial coloring in which each bad vertex can individually change to an alternative, become good and keep every initially good vertex good. The same initial coloring works for every choice of the one vertex to repair. We can require at most $n/492$ bad vertices. A construction below shows why this property of a coloring alone does not ensure a successful repair confined to its bad vertices.

This is a partial result on [Question 4](https://arxiv.org/abs/1608.03040) and [issue #2572](https://github.com/1337isnot1337/solved-conjectures/issues/2572). The unrestricted simultaneous conclusion remains open here. The proof uses the common palette throughout.

## Which failures must be avoided

Give every vertex an independent uniform color and an independent uniform priority in the unit interval. Almost surely all priorities are distinct. All tests below refer to the **initial** colors. A row of label $a$ at $v$ requires $v$ to have color $a$ and at least $s$ of a specified set of $m$ out-neighbors to have color $a$. Call those neighbors the trials. A full row has $(m,s)=(73,37)$ and tests all out-neighbors. It certifies that its center is bad.

We forbid the following events, keeping each choice of vertices and each allowed assignment of row labels separate.

- **D.** A vertex is bad and some alternative color occurs at least 31 times among its out-neighbors. We can keep the labels in this event unspecified.
- **U.** For a vertex $v$, seven distinct members of $N_v$ are bad. Use seven full rows, one at each of these members. There is no test on $v$ itself.
- **T.** Fix a full row at $x$ of label $a$. Write $b,c$ for the next two colors in cyclic order after $a$. Choose distinct predecessors $y,z$ of $x$ with labels $b,c$, respectively. Choose $r$ helpers in $N_y$ other than $x$ and $t$ helpers in $N_z$ other than $x$, with $0\le r,t\le5$. Write $A,B$ for the two sets. All $3+r+t$ centers must be distinct. Each helper has a full row and lower priority than $x$. The labels in $A$ are $a$ or $c$, and those in $B$ are $a$ or $b$. At $y$ use a guard row with trials $`N_y\setminus(\{x\}\cup A)`$ and parameters $(72-r,36-r)$. At $z$ use the analogous guard row with $t,B$. Denote this event type by $T_{rt}$.

**Repair.** Process bad vertices in increasing priority order. Change each once to an alternative that preserves all initially good vertices, choosing the first in cyclic order in case of a tie. Every changed vertex has at most 30 initial matches to either alternative by exclusion of D and gains at most six by exclusion of U. So it will be good at the end.

If both alternatives fail at a step $x$, two initially good predecessors $y,z$ of colors $b,c$ currently have exactly 36 matches each. Use as $A,B$ the earlier movers into the corresponding colors in their neighborhoods. The sets are disjoint because each mover has a unique new color. They exclude $x,y,z$. Each has size at most five since $x$ is also bad and U is absent. The other current matches are initial matches. This gives exactly the rows and order inequalities in a forbidden T event. Hence the repair succeeds.

For a **single** repair starting from the initial coloring there are no earlier movers. Excluding D and $T_{00}$ alone suffices at every bad vertex.

## Adding one active vertex

For a subset $W$ of vertices keep the colors in $W$ and replace all other colors by a blank that matches no label, even at centers. Priorities remain sampled. For D require the center to have a color. For each fixed outcome, all certificates are increasing under activation. Let $P(W)$ be the probability of avoiding them. The support $S_e$ of event $e$ consists of its centers and trials, including all sites whose priorities are used. Let $\beta_e(u,W)$ be the unconditional probability that $e$ holds on $W$ but fails on $`W\setminus\{u\}`$. Put $Z=1003/1000$.

It is enough to prove the following inequality for every $u\in W$.

```math
\sum_{e:\,u\in S_e}\beta_e(u,W)Z^{|S_e|}\le Z-1.
```

Indeed $P(\varnothing)=1$. Inductively we obtain $`P(W)\ge P(W\setminus\{u\})/Z`$. A loss upon adding $u$ implies a newly true event $e$ and avoidance on $W\setminus S_e$. The latter uses only random data outside $S_e$, so the probabilities multiply. Applying the induction hypothesis to smaller sets gives

```math
P(W\setminus S_e)\le Z^{|S_e|-1}P(W\setminus\{u\}).
```

The sum of losses is therefore at most $`(1-1/Z)P(W\setminus\{u\})`$. This proof also works with just D and $T_{00}$.

## One color at a time

For a fixed certificate, group the rows by label. The joint probability of their tests is at most the product of the three group probabilities. Indeed, each group is increasing in the indicators of its own color. At a single site, with all other sites fixed, each function is a nonnegative baseline plus a nonnegative increment times its color indicator. Only one increment can occur, whereas the product of the means includes all cross terms. Average over this site and iterate, since the partial means remain increasing. This also applies if a specific site must hit the group's color. The priority part of T contributes independently $1/(1+r+t)$.

Let $p(m,s)$ denote the probability of at least $s$ successes in $m$ independent trials of probability $1/3$, using the usual conventions outside the range. Let $b(m,i)$ be the corresponding mass at $i$. An empty group contributes one. A single row contributes at most $p(m,s)/3$.

Use $(K,e)=(5,1)$ under the closed intersection hypothesis and $(K,e)=(4,0)$ under the open one. Consider $g\ge2$ rows of one color. There is at most one guard in this group. In each row mark every trial that is a group center or a trial of another row of the group. For each other row this accounts for at most $K+1-e$ sites by the pairwise bound, since only the open version needs a separate place for the other center. Reserve one more place in case a particular trial must be marked for the activation estimate. Pad to exactly $d=(K+1-e)(g-1)+1$ marked trials per row. This is feasible because $g\le11$ and $m\ge67$. The unmarked trials are private within the group.

Use tilts $\lambda$ for $g=2,\ldots,11$ respectively as follows.

```math
\begin{gathered}
2,\ 1.94,\ 1.90,\ 1.86,\ 1.82,
\\ 1.76,\ 1.72,\ 1.68,\ 1.64,\ 1.60.
\end{gathered}
```

Define the factors

```math
\begin{gathered}
M=(2+\lambda)/3,\qquad R=(2+\lambda^2)/(3M^2),
\\ E(m,s)=M^d\max_{0\le j\le d}
 \frac{p(m-d,s-j)}{\lambda^j}.
\end{gathered}
```

We may activate all sites for upper bounds on increasing events. With $j$ marked hits, the conditional private tail is bounded by $E(m,s)\lambda^j/M^d$. Thus a noncenter marked in $j$ rows contributes a factor at most $R^{\binom j2}$, using the finite checks

```math
\frac{2+\lambda^j}{3M^j}\le R^{\binom j2}
\qquad (1\le j\le g).
```

A group center $i$ has to hit, with probability $1/3$. If it is tested by $d_i$ other rows in the group it contributes an additional $(\lambda/M)^{d_i}$. The pairwise intersection budget is $K\binom g2$. A noncenter tested $j$ times uses $\binom j2$ units. A center tested $d_i$ times uses $\binom{d_i+e}2$ units, since the closed hypothesis includes its own row. Deleted guard trials can only save budget. This gives the pointwise group bound

```math
\begin{gathered}
3^{-g}R^{K\binom g2}
 \prod_{\text{rows}} E(m,s)\prod_{i=1}^g f(d_i),
\\ f(j)=(\lambda/M)^j R^{-\binom{j+e}2}.
\end{gathered}
```

## The price of a newly true event

For an event containing $u$ as a center charge the entire bound to that center. Otherwise some group has to gain a hit at $u$ and become satisfied. Sum over the possible groups.

For $g\ge2$ charge $0.52$ times the pointwise product bound per trial occurrence of $u$ in that group. Two or more occurrences already cover the entire bound. For one occurrence, mark $u$ and require its success. Its factor changes from one to $\lambda/(2+\lambda)\le0.52$. This uses the increasing-event product inequality above.

For $g=1$ the charge per trial is $0.28$. To see this, suppose the singleton label is red. Its center and $u$ must both be red, and precisely $s-1$ of its other $\ell$ active trials must be red. Conditional on the forced colors, the probability of all other groups is nonincreasing in this red count. Use a uniform random ordering of those trials, make the first specified number red and use independent uniform nonred colors elsewhere. Increasing the count can only remove hits from other groups. Thus the conditional probability at $s-1$ is at most its unconditioned average over the count divided by $1-p(\ell,s)$. Releasing the two forced red sites can only help the other groups. Apply the product inequality to those groups. Relative to the full product bound, the resulting coefficient is at most

```math
\frac{b(\ell,s-1)}
 {3(1-p(\ell,s))p(m,s)}\le0.28.
```

This is checked for all seven row types and $s-1\le\ell\lt m$. Smaller $\ell$ cannot give a new event. D will be charged at full cost.

## Counting placements at a fixed site

Temporarily order the helper slots and divide by the factorials of their sizes. All bounds below count placements for **one** specified row at a time. When the activation site is both a center and a trial it is enough to charge the center. For upper bounds we can retain extra nonnegative trial charges.

For U the count per center role at a prescribed site is $N_0=\binom{73}7$. Choose its parent in 73 ways, then the remaining six slots without replacement and divide by $7!$. For a trial incidence first choose one of the 73 predecessors of the site as the center. The count is then at most $73N_0$.

For T put

```math
N_{rt}=73\cdot72\binom{72}r\binom{72}t.
```

This bounds the number for each prescribed center role. At fixed $x$, choose $y,z$ and then the two sets. At fixed $y$ choose $x$ and then $z$ in 73 and 72 ways. For a prescribed helper of $A$ choose $y$ in 73 ways, $x$ among its 72 other successors and $z$ among 72 remaining predecessors of $x$. The other $r-1$ ordered slots on that side come from 71 candidates, giving the same bound after division. The other side is symmetric.

A trial incidence in any full row costs at most $73N_{rt}$. For a trial of the guard $y$, choose $y$ among 73 predecessors of the site, then $x$ in 72 ways and $z$ in 72 ways. Choose $A$ among the 71 remaining successors of $y$. This gives $(72-r)N_{rt}$ since $72\binom{71}r=(72-r)\binom{72}r$. The second guard gives $(72-t)N_{rt}$. These counts may overcount invalid coincidences. They allow us to charge a row of group size $g$ and length $m$ by

```math
C(g,m)=1+m\begin{cases}
0.28 & g=1,
\\ 0.52 & g\ge2.
\end{cases}
```

## Averaging the center factors

Taking the largest possible $f$ for every center wastes the restriction on how many centers can test one another. We next average the product over the placements just counted. We give invalid placements weight zero throughout. We never condition a uniform placement on global validity.

Fix an incidence type, row labels and the core choices. In U these choices fix the parent and the center of the charged row. In T they fix $x,y,z$ and the charged helper if there is one. Sample all remaining slots uniformly without replacement within each pool, independently between the two pools. When the charged trial is in a guard, its site is excluded from that guard's pool. In each color group expose extra arbitrary slots first so the number already fixed there is $b=\min(g,1)$ for U and $b=\min(g,2)$ for T. This always suffices because the three T core colors differ. Discard invalid prefixes. Write $h=g-b$ for the number of free slots in the group.

For a free slot $j$, the demand that another already exposed center $i$ of its color tests it requires that its chosen vertex lie in $N_i$ as well as in the parent's out-neighborhood. The source $i$ differs from the parent. In U it is itself a child of the parent. In T the parent has a different color from its own helpers. Thus at most $K$ choices work. In U at least $73-6=67$ candidates remain. In T the pool starts with at least 71 choices and at most four others from it precede this slot. These counts refer to draws before discarding coincidences. The conditional probability of meeting the demand and remaining valid is at most $q=K/67$.

Write

```math
\begin{gathered}
L=\max_{0\le j\lt g}f(j),
\\ \mu=\max_{1\le j\lt g}\frac{f(j)-1}{j}.
\end{gathered}
```

Here $f(0)=1$ and $\mu\ge0$. Bound the exposed factors by $L^b$ and expand the product of $1+\mu d_i$ over free slots. For a term with $k$ targets, write each $d_i$ as a sum of indicators over the $g-1$ other roles in its group. Each selected indicator requires a directed arc from its source to the target, with possible further restrictions from deleted guard trials. Dropping these further restrictions only enlarges the bound. The resulting directed graph on roles has indegrees at most one. If it has $c$ directed cycles, drop one edge of each cycle, then expose the remaining forest from roots to leaves. Each retained demand costs at most $q$, so the term is bounded using $q^{k-c}$. This also works for the union of demands from different groups. The role sets are disjoint, and the bound of 67 remaining candidates holds in any exposure order. There is no independence assumption on the groups' placements.

For a fixed set of $k$ targets the sum of these bounds over source choices is

```math
F(g,k)=q^k\sum_{j=0}^k
  \binom kj D_j(g-1)^{k-j}.
```

Indeed expand $q^{-c}=(1+(q^{-1}-1))^c$ by selecting a subset of cycles. Their $j$ vertices lie among the targets and form a permutation with no fixed points. Other targets choose sources freely. The weighted permutation counts satisfy $D_0=1$, $D_1=0$ and, by the cycle containing the first element,

```math
D_j=(q^{-1}-1)\sum_{i=2}^j
 \binom{j-1}{i-1}(i-1)!\,D_{j-i}.
```

Consequently in the group bound replace $\prod_i f(d_i)$ by

```math
L^b\min\left(L^h,\,
 \sum_{k=0}^h\binom hk\mu^k F(g,k)\right).
```

This replacement bounds the **average of the product** when used for all groups together. For each group choose the better of the uniform bound and the expansion before applying the joint forest argument. All remaining factors depend only on row types, labels and the chosen incidence role.

## Final comparison

Denote the averaged full-row group bound by $G_j(g)$ with anchor allowance $j=1$ for U and $j=2$ for T. Write $G_2(g;r)$ when one full row is replaced by the guard of parameters $(72-r,36-r)$. Use the empty and singleton values given earlier. The normalized load is the sum in the activation inequality divided by $Z-1$. We spell out its upper bounds, using the sum of row sizes including centers as an upper bound on the support size.

For D choose the center or one of its 73 predecessors as the row. Condition on its label and sum over two alternatives. The contribution is at most

```math
\frac{74Z^{74}}{Z-1}\frac{2}{3^{73}}
 \sum_{i=37}^{73}\sum_{j=31}^{73-i}
 \binom{73}i\binom{73-i}j.
```

For U sum over triples $(g_1,g_2,g_3)$ of nonnegative sizes totaling seven. Each term is

```math
\begin{gathered}
\frac{N_0 Z^{518}}{Z-1}\binom7{g_1}\binom{7-g_1}{g_2}
\\ {}\cdot\left(\prod_{\ell=1}^3 G_1(g_\ell)\right)
 \left(\sum_{\ell=1}^3 g_\ell C(g_\ell,73)\right).
\end{gathered}
```

For $T_{rt}$ let $i,j$ count helpers of color $a$ in $A,B$ respectively. Define the group sizes

```math
\begin{gathered}
u=1+i+j,\quad v=1+t-j,\quad w=1+r-i,
\\ J(g,r)=C(g,72-r)+(g-1)C(g,73).
\end{gathered}
```

Sum over $0\le i\le r$ and $0\le j\le t$. With three choices for $a$, the contribution per term is

```math
\begin{gathered}
\frac{3N_{rt}Z^{220+73(r+t)}}{(1+r+t)(Z-1)}
 \binom ri\binom tj
\\ {}\cdot G_2(u)G_2(v;r)G_2(w;t)
\\ {}\cdot\big(uC(u,73)+J(v,r)+J(w,t)\big).
\end{gathered}
```

The support exponent counts 74 sites for the first row, $73-r$ and $73-t$ for the guards and 74 for each helper. The table gives upper bounds rounded up separately, including the total.

| Event | Closed bound 5 | Open bound 4 |
|---|---:|---:|
| D | 0.000402591 | 0.000402591 |
| U | 0.063792801 | 0.026562692 |
| Initial block | 0.249684132 | 0.249684132 |
| All later blocks | 0.590948246 | 0.654839951 |
| **Total** | **0.904827769** | **0.931489364** |

Both totals are below one. This proves positive avoidance probability, hence existence after repair. With only D and $T_{00}$ the normalized load is below $0.251$ without any intersection condition, since the three rows in $T_{00}$ have distinct labels.

## Counting the resulting colorings

Let $\mathcal A$ denote avoidance on the whole vertex set $V$ and let $B$ count initially bad vertices. For either event system the induction gives $\Pr(\mathcal A)\ge Z^{-n}$. A bad vertex $v$ depends only on colors on $H_v$. Avoidance implies avoidance on $V\setminus H_v$, which is independent of that bad event. By 74 applications of the ratio bound,

```math
\begin{gathered}
\Pr(v\text{ bad}\mid\mathcal A)
 \le p(73,37)Z^{74}\lt 1/492,
\\ \mathbb E[B\mid\mathcal A]\le n/492.
\end{gathered}
```

This proves the asserted bound on the number of bad vertices for individual repair.

Under either intersection hypothesis use the full system and set $\rho=1/1000$. By convexity,

```math
\mathbb E[\mathbf1_{\mathcal A}\rho^B]
 \ge Z^{-n}\rho^{n/492}.
```

For any fixed priorities and final coloring, each changed set of size $j$ has at most $2^j$ possible initial colorings leading to that output. Indeed precisely the initially bad vertices change, once each, and each had one of the other two colors. The total weighted preimage size is at most $(1+2\rho)^n$. Sum over valid outputs and average over priorities. Their number is at least

```math
\left(\frac{3\rho^{1/492}}{Z(1+2\rho)}\right)^n
 \ge 2.9434^n.
```

The final comparison is checked by taking the 492nd power.

## Why individual repairs may conflict

Here is a 73-regular example with only two initial bad vertices. Its coloring avoids D, U and $T_{00}$. Even the bound $n/492$ on the number of bad vertices can be met by taking two disjoint copies of the graph and using a fully good coloring on the second.

Start with a 5-regular digraph on 13 core vertices, listed by their five outgoing neighbors in order from vertex 0 to vertex 12.

```text
 0    1  2  3  4  5
 1    0  2  3  4  5
 2    6  8  9 11 12
 3    5  6  8  9 12
 4    2  3  7  8 10
 5    1  4  6 11 12
 6    0  1  7  9 10
 7    2  5  6  8  9
 8    3  4  7 10 12
 9    0  1  7 10 11
10    0  6  7 11 12
11    2  4  5  9 10
12    0  1  3  8 11
```

Color vertices 0 through 5 with 0, vertices 6 through 8 with 1 and the rest with 2. Denote these labels by $a_v$. For each $v$ add a private set of 68 satellites indexed modulo 68. Make the satellites and $v$ a complete bidirected graph. Color satellite $i$ with $a_v$ plus the $`i`$th entry of the periodic sequence $0,0,1,2$ starting at index zero, modulo three. For every core arc $v\to w$ add a matching directed from the satellites of $v$ to those of $w$. Use the identity on indices for distinct core colors and shift the index by two for equal core colors. No added matching arc initially matches in color.

Every vertex has 68 arcs each way within its private clique and five each way outside, so both degrees are 73. Satellites have at most 34 initial matches. The core match counts, in order, are

```math
39,39,34,35,36,36,35,36,35,36,36,36,35.
```

The two bad centers have 17 neighbors of each other color. Changing either alone to 1 removes that violation without introducing any other. In particular there is no initial blocker for color 1. But vertex 9 sees both and has 36 matches to color 2, so neither can move to 2. Vertex 6 sees both and has 35 matches to color 1, so they cannot both move to 1. Leaving either unchanged retains at least 38 matches there. Thus no change confined to the bad set works. Changing both to 1 and also vertex 6 to 0 works, as verified in [the construction checker](obstruction.py).

The obstruction concerns the starting coloring. A different start can lead to a successful repair on the same graph.

## Comparison with previous hypotheses

The [December 17 report](https://github.com/1337isnot1337/solved-conjectures/issues/2572#issuecomment-7794638896) bounds the **number** of other rows meeting a given 72-site test set at least twice. We bound the **size** of each pairwise intersection. The following family illustrates the difference.

Take $L\ge3$ cyclic layers, each a copy of $\mathbb F_{73}^2$. From $v$ in one layer draw arcs to $v+S_t$ in the next for $S_t=(t,t^3)$ and all $t$ in the field. Both degrees are 73. The graph is strongly connected because $S_1,S_2$ have determinant 6 and zero steps can pad any walk to the required layer.

For a prescribed nonzero difference $S_t-S_w$, its first coordinate fixes $t-w$, which cannot vanish. The second coordinate now gives a quadratic in $w$ with nonzero leading coefficient. Hence two distinct same-layer neighborhoods meet at most twice. Closed neighborhoods in different layers meet at most once.

At the origin, omit the outgoing target $S_0$. For every unordered pair of distinct nonzero $t,w$ with $t\ne-w$, the nonzero vertex $S_t+S_w$ in the original layer sees both $S_t,S_w$ in the next layer by taking steps $S_{-w},S_{-t}$. The bound of two on intersections makes these vertices distinct for different pairs. This gives $\binom{72}2-36=2520$ repeated contacts. Their pairs overlap extensively even after deleting one contact. Two orders of any two different steps also give distinct walks of length two with the same endpoints, outside the [short-walk hypothesis](https://github.com/1337isnot1337/solved-conjectures/blob/8569eeb5347e05c1021bdbd5d21914141ff3ddcd/research/majority-three-coloring/REGULAR-WALKS.md).

With $L\ge73$, a nonempty block having at most six outside successors per vertex must meet every layer in at least 67 vertices, so it has at least 4,891 vertices. This also separates the hypotheses from the seven small-block bounds in [PR #2705](https://github.com/1337isnot1337/solved-conjectures/pull/2705). The layer family itself is easily colored by properly coloring the layer cycle. It illustrates the scope of the sufficient conditions and makes no priority claim.

## A different sufficient condition for large intersections

The same activation argument works in the opposite direction when many out-neighbors can be grouped together. This time a random choice colors a whole block. The use of random permutations of triples is also present in the [tournament argument](https://github.com/1337isnot1337/solved-conjectures/blob/8569eeb5347e05c1021bdbd5d21914141ff3ddcd/research/majority-three-coloring/README.md#order-and-triples).

**Block theorem.** Suppose there is one partition of the vertices into blocks of size at most three such that each out-neighborhood meets at most **47 blocks**. Then at least $1.8^n$ majority colorings exist. There is no upper bound on pairwise intersections other than the degree.

More generally, for each vertex let $a,b,k$ count blocks containing exactly one, two or three of its out-neighbors. Thus $a+2b+3k=73$. It is enough that each vertex has $k\ge10$ or that its $b$ is at least the following entry for its $k$.

```text
k    0  1  2  3  4  5  6  7  8  9
b≥  26 23 20 18 15 13 10  8  5  2
```

The 47-block criterion implies $2k+b\ge26$, which suffices by the table. Another sufficient condition is that at least 49 of each vertex's successors lie in some 24 blocks of the same partition. The choice of those 24 blocks may vary. Indeed this forces $k\ge1$ and $2k+b\ge25$. For example, take any disjoint family of 73-element sets such that every out-neighborhood meets one of the sets in at least 50 vertices. Partition each set into 24 triples and one singleton. Leave all other vertices as singletons. At least 49 of the 50 vertices are in the 24 triples.

**Proof.** Independently color each block by a uniform injection into the three colors. At an active center count one deterministic match for each of its $k$ complete triples, whether active or not. Ignore out-neighbors in its own block because they cannot match. Count other matches only from active blocks. Forbid having at least 37 counted matches. There are no events at inactive centers. This is increasing under activation and gives the true violation test at full activation. A row is supported on at most $1+a+b$ blocks because complete triples have a deterministic contribution.

Write $X_{ij}$ for the sum of independent binomials of parameters $(i,1/3)$ and $(j,2/3)$. Conditional on a center color, the count beyond the deterministic $k$ has this distribution for the numbers $i,j$ of active external single and double hits. Write $r=37-k$ and use

```math
\begin{gathered}
p=\Pr(X_{ab}\ge r),
\\ w=\max_{\substack{0\le i\le a,\ 0\le j\le b
\\ i+j\lt a+b}}\Pr(X_{ij}=r-1).
\end{gathered}
```

The maximum of an empty set is zero. When activating a block, at most three centers in it can give new events, each with probability at most its $p$. At an external active center, a block hit in $l=1,2$ sites can trigger a violation only from exactly $r-1$ random matches. The probability is at most $lw/3$ since the block is independent and hits the center color with probability $l/3$. Summed over the external centers, the multiplicities $l$ total at most $3\cdot73$ by indegree.

Apply the earlier activation inequality to blocks with $Z'=45/44$. For each allowed profile set $F=(Z')^{1+a+b}/(Z'-1)$. The exact comparisons over the table give

```math
\begin{gathered}
3\max(pF)\lt0.029367,
\\ 73\max(wF)\lt0.966057.
\end{gathered}
```

The sum is below one, proving avoidance probability at least $(Z')^{-m}$ for $m$ blocks. A block of size $j=1,2,3$ has $3,6,6$ equally likely injections respectively. In each case its number of choices divided by $Z'$ exceeds $1.8^j$. Multiplication proves the counting statement. [The block checker](check_groups.py) verifies all 341 allowed profiles by both a recurrence and direct convolution.

## A remaining gap between the criteria

With the same tilts, charges and priority rule, increasing the closed cap from five to six gives a normalized upper bound between 3.612 and 3.613. Increasing the open cap from four to five gives a bound between 1.712 and 1.713. These figures measure the failure of these particular estimates. They do not rule out a sharper calculation.

We give a graph outside both the pairwise tests and the block theorem, including its more general table. On the cyclic group of order $2\cdot3^{68}+2$, take the outgoing steps

```math
\{1,\ldots,7\}\ \cup\ \{3^j:3\le j\le68\}.
```

There are 73 steps. Every nonzero difference of steps occurs at most six times, with equality for 1. Indeed, positive differences within the first seven have this bound. A positive difference with larger term $3^j$ lies between $2\cdot3^{j-1}$ and $3^j$ with the upper endpoint excluded. The ranges are disjoint, and the difference determines the smaller term. The modulus separates positive and negative differences. Thus two out-neighborhoods can have six common vertices, and every pair of vertices has at most six common predecessors.

Any partition into blocks of size at most three has at most $n$ unordered pairs internal to blocks. Counting these pairs in all out-neighborhoods gives

```math
\sum_v (b_v+3k_v)\le6n.
```

But the table would require at least $26n$. Hence no such partition satisfies the theorem. This example separates the two methods from a proof for all graphs. The graph itself has a simple coloring by parity. The modulus is even and only three of the 73 steps are even.

## Reproducible checks and scope

Run with Python 3.9 or later and assertions enabled, from the folder containing this note.

```sh
python3 check_overlap.py
python3 crosscheck.py
python3 obstruction.py
python3 test_repair.py
python3 check_groups.py
```

- [The main checker](check_overlap.py) uses rational arithmetic for the singleton coefficients, tilt bounds, sums and counting constant.
- [The cross-check](crosscheck.py) uses forward probability recurrences, the rooted forest formula with a recurrence counting permutations by their exact number of cycles, and direct enumeration of helper labels. It checks the layer differences too.
- [The small cases](test_repair.py) exercise every order and permitted alternative from reachable states on selected colorings, including two explicit blocked examples. They test the implications used in repair. The mathematical argument supplies the general proof.

This note builds on the priority method in [REGULAR-WALKS](https://github.com/1337isnot1337/solved-conjectures/blob/8569eeb5347e05c1021bdbd5d21914141ff3ddcd/research/majority-three-coloring/REGULAR-WALKS.md), activation and pivotal estimates in [REGULAR-77](https://github.com/1337isnot1337/solved-conjectures/blob/8569eeb5347e05c1021bdbd5d21914141ff3ddcd/research/majority-three-coloring/REGULAR-77.md) and the separate-color comparison and repair in [PR #2705](https://github.com/1337isnot1337/solved-conjectures/pull/2705). The [December 21 report](https://github.com/1337isnot1337/solved-conjectures/issues/2572#issuecomment-7894307188) treats degree 74 without an overlap condition and describes a different partial-coloring approach at 73. This is a written proof developed with OpenAI Codex. There is no Lean formalization or independent referee report.
