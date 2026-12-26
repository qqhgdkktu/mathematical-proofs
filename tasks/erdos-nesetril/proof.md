# Strong edge coloring in degrees seven through fifteen

**Research candidate for [issue 339](https://github.com/1337isnot1337/solved-conjectures/issues/339).**
For each row, every finite simple graph of maximum degree at most $d$
has a partition of its edges into at most $K$ induced matchings.
The last three columns describe the finite proof below. A case specifies
both the number of red edges $n$ and the number $m$ of distinct endpoints.

| $d$ | $K$ | $n$ inclusive | Cases | Certificates |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 68 | 36–41 | 399 | 3 |
| 8 | 90 | 46–50 | 423 | 1 |
| 9 | 115 | 56–60 | 518 | 1 |
| 10 | 142 | 66–76 | 1,412 | 8 |
| 11 | 173 | 78–89 | 1,828 | 7 |
| 12 | 207 | 92–101 | 1,775 | 3 |
| 13 | 244 | 108–114 | 1,438 | 1 |
| 14 | 284 | 124–128 | 1,173 | 1 |
| 15 | 326 | 138–150 | 3,502 | 4 |

The palettes, pair types and LP search are due to OpenAI Codex and
[Cinna Davis](https://itsdavis.com/) in the
[original experiment](https://github.com/1337isnot1337/solved-conjectures/tree/22756c2eea01b7a1519e5f118ea08836b07cbf7a/research/erdos-nesetril/pair-bounds).
Here we prove the counting inequalities, including the case of several
triangles on one edge, and give a separate integer check. The argument
uses the reciprocal strong clique theorem cited below. All nine bounds
exceed the proposed sharp values $d^2+\lfloor d/2\rfloor^2$.
[Erdős 149](https://www.erdosproblems.com/149) remains open in this range.

## From coloring to a small clique with little loss

Double the graph and join corresponding vertices of degree below $d$.
After at most $d$ rounds we have a simple $d$-regular graph $G$.
A coloring of its edges restricts to the original graph. In $H=L(G)^2$
two edges conflict if they meet or an edge joins their endpoint sets.
A proper coloring of $H$ is exactly a strong edge coloring of $G$.

Put $D=2d(d-1)$ and $C=D-K$. For an edge $e=xu$ define

```math
\begin{gathered}
 X_e=(N(x)\cup N(u))\setminus\{x,u\}
 \\ t_e=|N(x)\cap N(u)|,\qquad
 \ell_e=d\,t_e+|E(G[X_e])|.
\end{gathered}
```

The closed neighborhood of $e$ in $H$ consists of the edges meeting
$N(x)\cup N(u)$. This set of vertices has size $2d-t_e$. Its internal
edges number $2d-1+|E(G[X_e])|$. Sum degrees, subtract the internal
edges once, then remove $e$ to obtain $d_H(e)=D-\ell_e$.

Set

```math
\begin{gathered}
 A=\lfloor 3K/2\rfloor-1/3-D
 \\ B=d^2/2+2d-1,\qquad T=2+\frac{2(K\bmod 2)}{D}.
\end{gathered}
```

We have $0\lt A\lt B$ and $K\le D$. By the coloring criterion proved
at the end, failure of $K$-colorability gives a clique $Q$ of $H$
with every $d_H(e)\ge K$ and

```math
 W=\sum_{e\in Q}\frac{1}{A+\ell_e}>T.
```

Let $n=|Q|$. Color its edges red and all other edges blue. Write
$L=\sum_{e\in Q}\ell_e$. Each loss is in $[0,C]$.
[Peng and Wu, Theorem 4, pp. 4–5](https://zenodo.org/records/25143307/files/main.pdf#page=5)
applies to any positive Ore-degree bound, here $2d$. Their parameter
$n$ is our $d$, and their denominator is
$5d^2/2-d_H(e)-1=B+\ell_e$. Thus
$\sum_{e\in Q}1/(B+\ell_e)\le1$. The large-degree coloring theorem
in that paper is not needed.

The chord of $1/(A+t)$ on $[0,C]$ gives the first inequality below.
For the second use the chord of $u/(1-(B-A)u)$ on
$[1/(B+C),1/B]$ at $u=1/(B+\ell_e)$ and sum. Both functions
are convex on the indicated intervals.

```math
 W\le\frac nA-\frac{L}{A(A+C)},\qquad
 W\le\frac{B(B+C)-(B-A)n}{A(A+C)}.
```

Consequently it suffices to exclude

```math
\begin{gathered}
 TA\lt n\lt\frac{B(B+C)-TA(A+C)}{B-A}
 \\ L\le U=\lceil(A+C)(n-TA)\rceil-1.
\end{gathered}
```

Both endpoints for $n$ are strict, even when integral. In every row
the smallest admissible $n$ is at most $B$. At that size the
numerical assignment of zero losses satisfies the reciprocal bound
but gives $W>T$. We need information about which losses can occur
together in a graph.

## Counting pairs of active vertices

Let $R_x$ be the red neighbors of $x$ and $r_x=|R_x|$. A vertex
is active if $r_x>0$. There are $m$ active vertices, so
$\lceil 2n/d\rceil\le m\le 2n$. For distinct active $x,y$ put
$r=r_x$, $s=r_y$, and let $j,k$ indicate adjacency and red adjacency
respectively. Define

```math
\begin{gathered}
 a=|R_x\cap N(y)|,\quad b=|R_y\cap N(x)|
 \\ z=|R_x\cap R_y|,\quad c=a+b-z.
\end{gathered}
```

Here $c$ counts common neighbors reached by a red edge from at least
one side. There are $p=r-k-a$ private red neighbors of $x$ other than
$y$ missing $y$, and $t=s-k-b$ on the other side. Thus

```math
 \max(a,b)\le c\le\min(a+b,d-j-\max(p,t)).
```

For red $xy$, we also have $dc\le C$. For nonadjacent $x,y$ the two
private sets must be completely joined. Otherwise two red edges fail
to conflict. If $pt>0$, this gives $\max(p,t)\lt d$. At a private
red edge $xu$ the other $p-1$ private neighbors of $x$ and all $t$
private neighbors of $y$ lie in $X_{xu}$. Their cross edges give
$(p-1)t\le C$. Interchanging sides gives $(t-1)p\le C$.
These are all the filters in `pair_types`. Extra unrealizable types
can only weaken the certificate.

In sums at fixed $x$, let $y$ range over the other active vertices.
The following expressions are at most zero. A star denotes equality.

```math
\begin{array}{ll}
 \text{red}^{*} & \sum k-r
 \\ \text{blue} & \sum(j-k)-(d-r)
 \\ \text{first} & \sum a-r(d-1)
 \\ \text{second}^{*} & \sum(b-js)+r
 \\ \text{both}^{*} & \sum(z-ks)+r
 \\ \text{common} & \sum c-d(d-1)
 \\ \text{mass}^{*} & \sum s-(2n-r)
 \\ \text{count}^{*} & \sum 1-(m-1)
\end{array}
```

The first two rows count neighbors. The next four count walks of
length two without immediate return. A red first step gives at most
$r(d-1)$ walks, and any first step gives at most $d(d-1)$. A red
second step always ends at an active vertex. Counting these walks
through the middle vertex gives $\sum js-r$, or $\sum ks-r$ if both
steps are red. The last two rows count red incidences and vertices.

For integers $0\le h\lt r/2$, the `cover` rows are

```math
 \sum_{y:\,j=0}(s-b)
   \big(\mathbf 1_{a\le h}-\mathbf 1_{a\ge r-h}\big)\le0 .
```

Indeed $s-b$ counts red edges from $y$ entirely outside the closed
neighborhood of $x$. For each such edge the two endpoint values of
$a$ sum to at least $r$, since every red edge at $x$ needs a
connector to one of the endpoints. Every low end has a high partner.

## Two charges at the same vertex

Put $M=\lfloor C/d\rfloor$ and $L_x=\sum_{u\in R_x}\ell_{xu}$.
We have $L_x\le rC$ and $\sum_x L_x=2L$. Use the following two rows.

```math
\begin{aligned}
 F_x&=\sum_y a\big(2(c-1)+(2d+1-M)j\big)\le2L_x,
 \\ E_x&=\sum_y (rj-k+a)s-r(n-1),\qquad 0\le E_x\le L_x.
\end{aligned}
```

**Four-cycles and repeated opposite edges.** Fix the red edge $xu$
at $x$. Each choice of $y$ with $u\in R_x\cap N(y)$ and each of
the other $c-1$ counted common neighbors $v$ gives the cycle
$xuyvx$. The opposite edge $yv$ lies in $G[X_{xu}]$. With $xu$
oriented as fixed, the only other use of this opposite edge swaps
$y$ and $v$. Both must then be common neighbors of $x,u$. Thus
the number of extra uses is at most
$\binom{t_{xu}}2\le (M-1)t_{xu}/2$.
There are at most $t_{xu}$ choices with $j=1$. Since $2d+1-M$
is positive, twice the cycle count plus the triangle charge is at most

```math
 2|E(G[X_{xu}])|+t_{xu}(t_{xu}-1)+(2d+1-M)t_{xu}
 \le 2\ell_{xu}.
```

Summing over $u$ gives exactly the factor $a$ on the left. Restricting
to active $y$ can only discard charges. This proves the first row.

**A tight check.** Take seven disjoint copies of a four-clique with
vertices numbered one through four within each copy. For each number
add four new vertices, each adjacent to all seven vertices of that
number and to no others. This is 7-regular. Color just the six edges
of one four-clique red. Each has two common neighbors and one opposite
edge, hence loss 15, within the cutoff 16. At each active vertex
$F_x=3\cdot2(2+13)=90=2L_x$. Giving each triangle the full doubled
charge 14 would give 96 and invalidate the inequality.

**Red incidences.** Put $B_x=\sum_{v\in N(x)}r_v$. Every red edge
meets $N(x)\cup N(u)$ when $xu$ is red. Counting red incidences
there and removing the $r+r_u-1$ internal red edges at $x,u$ gives

```math
\begin{gathered}
 B_x+B_u-r-r_u-n+1
 \\ =|Q\cap E(G[X_{xu}])|+\sum_{v\in N(x)\cap N(u)}r_v.
\end{gathered}
```

This lies between zero and $\ell_{xu}$. Sum over $u\in R_x$ and
use $\sum_{u\in R_x}B_u=r^2+\sum_y as$. This proves the second row.

## Combining the rows

Each line of [certificates.jsonl](certificates.jsonl) is one proof
for degree `d`. It has a nonnegative integer `rate` denoted by $\mu$.
For $r=1,\ldots,d$ the corresponding entry in `rows` contains the eight
multipliers in the displayed order above, followed by `cost` $\alpha_r$,
`excess` $\beta_r$ and the `cover` multipliers in increasing order of $h$.
Only the starred rows and $\beta_r$ may have negative multipliers.
After computing the cutoffs, the check uses only integers.

At each vertex add the eight rows and the cover rows with their
multipliers. Also add

```math
 \alpha_r F_x+\beta_r E_x-rC\max(0,2\alpha_r+\max(0,\beta_r)-\mu).
```

This last expression is at most $\mu L_x$ by the two charges and
$L_x\le rC$. Consequently the total over vertices is at most
$2\mu U$. This eliminates the auxiliary loss variables.

One more nonpositive expression uses `paths`. A record $[r,s,h,v]$
has $v\ge0$ and $1\le h\lt s$. Let $P_{rs}$ count unoriented red
two-edge paths with both ends of red degree $r$ and center of red
degree $s$. If $M_{rs}$ counts ordered red steps from degree $r$
to degree $s$ and $v_s$ is the number of active vertices of degree
$s$, add $v$ times

```math
 h M_{rs}-\binom{h+1}{2}v_s-P_{rs}\le0 .
```

A center with $i$ red neighbors of degree $r$ contributes
$\binom i2\ge hi-\binom{h+1}2$, since $(i-h)(i-h-1)\ge0$.
Let $w_r$ be the maximum over $s$ of the sum of all prices $v$
at $r,s$. Replacing the combined negative path terms for this $r$
by $-w_r\sum_s P_{rs}$ can only decrease the expression.
The sum counts $z$ over **unordered** pairs with both degrees $r$,
each common red neighbor being one center.

Collect the resulting expression by single vertices and unordered
pairs. In [verify_pairs.py](verify_pairs.py), `vertex` gives the
constant part $V_r$ at a vertex. The function `side` gives the
summand for one orientation, including the ordered red steps.
The function `pair` adds both orientations and subtracts $w_r z$
once for equal degrees. Let $p_0$ be its minimum over the enumerated
types. The actual sum is at least

```math
 \binom m2 p_0+
 \max\left(m\min_r V_r,\ 2n\min_r\frac{V_r}{r}\right),
```

since $\sum v_r=m$ and $\sum r v_r=2n$. Either minimum may be negative.
The checker requires this lower bound to be **strictly greater** than
$2\mu U$ for some certificate for each $(d,n,m)$ in the ranges above. It uses
cross multiplication for the second minimum. No rounding tolerance
or optimization status enters this comparison.

Run `python3 -I -B verify_pairs.py` in this directory. The supplied
29 certificates cover all 12,468 cases over 74 choices of $(d,n)$.
This rules out the violating clique and proves the stated bounds subject to the
criterion below and the cited reciprocal theorem.

## Coloring criterion for both parities

Here are details to make clear which part of the earlier arguments is
used. We follow the switching construction of
[Liu, Wang and Shao, Section 2](https://arxiv.org/pdf/2612.33441v1#page=3)
and the visit counts in [critical partitions](https://github.com/1337isnot1337/solved-conjectures/blob/e70420af041dca208b001b0a60f1c6cf6231ee58/research/erdos-nesetril/critical-partitions.md),
[the reserved color argument](https://github.com/1337isnot1337/solved-conjectures/blob/e70420af041dca208b001b0a60f1c6cf6231ee58/research/erdos-nesetril/degree-five-31.md) and
[the degree-six note](https://github.com/1337isnot1337/solved-conjectures/blob/e70420af041dca208b001b0a60f1c6cf6231ee58/research/erdos-nesetril/degree-six.md). No degree-five or degree-six
enumeration is required.

Write $K=2q+\epsilon$ with $`\epsilon\in\{0,1\}`$ and
$\sigma=3q+\epsilon-1/3>D$. Suppose a graph $H$ of maximum degree
at most $D$ is not $K$-colorable, where $K\le D$ and $q\ge1$.
We show that some clique on vertices of degrees $d_x\ge K$ has
$\sum_x 1/(\sigma-d_x)>2+2\epsilon/D$, using degrees in $H$.

Otherwise take a vertex-minimal induced counterexample to
$K$-colorability inside $H$. Its minimum degree is at least $K$.
Put $\tau=\epsilon/(D+1)$ and $w_x=(1-\tau)/(\sigma-d_x)$.
Then $w_x\ge\tau$ and every clique in the counterexample has total
weight at most two.

Omit a vertex and partition the rest into $q$ bipartite parts, plus
an independent set $I$ if $\epsilon=1$. Pairing colors gives such a
partition. Over all omissions and partitions maximize the number of
odd-order components of the bipartite parts, then minimize the total
number of internal edges in those parts. Take the induced subgraph on each part. The omitted vertex $x$ has at least two neighbors in each
bipartite part. With exactly two, inserting it must create an odd
cycle, so both neighbors lie in one component. The enlarged component
is an induced odd cycle. Indeed, if it had a vertex of degree at least
three, take a nearest such vertex to $x$. Every cycle through $x$
passes through it by following the degree-two chain. Omitting it
instead restores bipartiteness, reduces the edge count and cannot
decrease the odd count by parity of the unchanged order. This violates
optimality. Hence we can switch the omission to any other vertex on
the cycle. When $I$ is present, $x$ has a neighbor there, and a
unique such neighbor also allows a switch by exchange.

Label each initial even-order path component and each initial member
of $I$ separately. Make a tree rooted at the first omission. Each
vertex node retains a partition omitting it. Record a visit to every
label permitting a switch there. Only on the first visit to a label
attach it as a child of the visitor, then attach as its children all
vertices currently carrying it. For each child switch from the
visitor's partition, transferring the label to the resulting path
or singleton. Other components stay unchanged. An unvisited label
still has its initial vertices, so children are new and the tree is
finite. In any retained partition every vertex node except the
omission lies on a visited path label or a visited singleton label.

For a visited path label write its first cycle as $t_0,\ldots,t_k$
in cyclic order, starting at its first visitor. Every retained version
of this path omits one cycle vertex, since a branch switches this
label at most once and only from the first visitor. Group visitors
by this missing index into classes $D_i$. For $i>0$ the class lies
in the subtree of child $t_i$.

Consecutive classes together form a clique, with cyclic indices.
Suppose distinct nonadjacent $x\in D_i$ and $z\in D_i\cup D_{i+1}$
exist. In the partition omitting $x$, switch to omit $t_{i+1}$.
On the original cycle with $t_i,t_{i+1}$ removed, $z$ sees exactly
one end, by its own visit. Of the original cycle vertices, only
$t_i,t_{i+1}$ could be $z$, since its own path excludes just one
vertex. Adjacency to $x$ rules out $t_{i+1}$.
Thus $z$ was off the path at $x$ and had a neighbor on it, so it was
outside the selected part. On the switched path it also misses $x$.
In the selected part it sees at most one
vertex on each other component, since it saw none at its own visit
and each other labeled path differs by at most one vertex. Every
component it meets has even order. Moving $z$ into the part therefore
keeps it bipartite and creates one odd component. Its departure from
a labeled even path creates another odd component, or from $I$ costs
nothing. This contradicts optimality.

Let $W'$ be the total visitor weight at this label, $M_i$ the vertex
weight in the subtree of child $t_i$ and $f(u)=\min(1,u)$. Then

```math
 3\max(0,W'-k)\le\sum_{i=1}^k f(M_i)-f\left(\sum_{i=1}^k M_i\right).
```

For $k=2$ all visitors form a clique. Otherwise suppose $e=W'-k>0$.
Summing consecutive bounds gives $e\le1$. Pairing the classes after
omitting any one gives that class weight at least $e$, hence at most
$2-e$ by adjacency. If any $M_i\ge1$, the other $k-1\ge3$ capped
weights contribute at least $3e$. Otherwise the sum of child weights
is at least $W'-(2-e)\ge2+2e$. Subtracting at most
one suffices in both cases.

Singleton labels give zero on the right. Summing these right sides
over labels gives at most the sum of vertex weights, since at each
vertex its capped subtree weight is at most its own weight plus the
capped weights of its child subtrees. Let $U'$ be the vertex nodes
and $m'$ the number of visited singleton labels. There are
$|U'|-1-m'$ children of path labels. Their total visit weight is
therefore at most $|U'|-1-m'+\sum_{x\in U'}w_x/3$.

Let $J$ be the singleton visitors. When $I$ is present these visitors
all lie in the closed neighborhoods of the $m'$ initial members
whose labels were visited. Indeed a visitor outside those members
was initially the root or on an even path. It must see the initial
$I$, or the root could be inserted or the path vertex moved there
to increase the odd count. An unvisited member never moves and would
be its unique neighbor during the visit, forcing a visit to that
member's label. Thus $\tau |J|\le m'$, also true without $I$.

A bipartite part giving no visit at $x$ contains at least three neighbors.
Thus $x$ makes at least $3q+2\epsilon-d_x-\mathbf 1_{x\in J}$
path visits. Multiplying by $w_x$ gives at least
$1+w_x/3-\tau\mathbf 1_{x\in J}$, since $w_x\ge\tau$.
Summing exceeds the upper bound by at least one, a contradiction.
This proves the criterion.
