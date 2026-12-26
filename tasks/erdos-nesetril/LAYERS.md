# Strong edge coloring in degree five after deleting induced matchings

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex, 26 December 2026

[Issue 339](https://github.com/1337isnot1337/solved-conjectures/issues/339#issuecomment-8095811322) · [Earlier restriction lemma](RESTRICTIONS.md) · [Enumerator](enumerate_layers.cpp) · [Local checks](check_layers.py)

**Research candidate.** The unrestricted 29-color problem remains open here. The argument includes a finite computation. Independent review is pending.

Let $`G`$ be finite and simple with maximum degree at most five. In $`H=L(G)^2`$ two distinct edges of $`G`$ conflict if they meet or an edge joins their endpoints. Even when coloring a selection, keep all connectors of the original host. A color class is an induced matching in that host. Call a graph $`k`$-critical here if it has chromatic number $`k`$ and deleting any vertex lowers it.

## Results

**Theorem.** Suppose a selection of edges needs more than 29 colors. Remove any $`i`$ induced matchings from that selection, with $`0\le i\le3`$. What remains contains a $`(30-i)`$-critical induced subgraph with connected complement and at least the following number of vertices. For $`i\le2`$ this subgraph also contains an independent triple.

| Matchings removed | Chromatic number of the witness | Minimum order |
| --- | --- | --- |
| 0 | 30 | 62 |
| 1 | 29 | 59 |
| 2 | 28 | 56 |
| 3 | 27 | 53 |

Thus 29 colors suffice in each of the following situations.

* At most **61 selected edges**, or a selection that can be reduced to at most 58, 55 or 52 edges by deleting one, two or three induced matchings, respectively.
* Two induced matchings together meet every induced matching of size three in the selection. This follows from the independent triple in the third row and has no size hypothesis.
* For the **whole graph**, at most **42 high edges**, where high means the endpoint degrees sum to at least nine. Also, the node threshold in [Davis and Codex, Theorem 2](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md) may be raised to 42 with the same edge load of six.

These are existence statements. Colors on the removed matchings are not prescribed. The 29 edges of the five-cycle blow-up with consecutive part sizes $`3,3,2,2,2`$ conflict pairwise, so the palette cannot be reduced even under the size hypothesis.

## From a coloring obstruction to a loss bound

Fix a 30-critical induced subgraph $`J`$ of the original selection, obtained by minimality. Restoring one vertex with a fresh color gives the exact chromatic number. Throughout the proof a subgraph of $`H`$ has host edges as its vertices.

Intersect the prescribed matchings with $`J`$ and process them in order. Extend what remains of each to a maximal independent set of the current graph, then remove that set. Every survivor sees at least one vertex in each removed set. The residual chromatic number is at least $`30-i`$, by coloring the removed sets with fresh colors. Take a minimal induced subgraph $`F`$ still needing at least $`k=30-i`$ colors. It is $`k`$-critical. In particular $`\delta(F)\ge k-1`$ by greedy restoration.

We use only that $`F\subseteq J`$ is induced and $`k`$-critical, and that $`i`$ disjoint independent sets of $`J-F`$ each meet the neighborhood of every vertex of $`F`$. These properties persist with $`i`$ increased by one if we remove a maximal independent set of $`F`$ and pass to a $`(k-1)`$-critical induced subgraph of the remainder.

For the local arguments embed the host as an induced subgraph of a 5-regular graph. Take two copies and join corresponding vertices of degree below five, repeating at most five times. No conflicts on old edges change. Write $`H^*`$ for the enlarged conflict graph. In this regular host put

```math
X_e=(N(x)\cup N(y))\setminus\{x,y\},\qquad e=xy,
```

```math
\ell(e)=5|N(x)\cap N(y)|+|E(X_e)|.
```

Here $`E(X_e)`$ denotes internal edges. Conflicts with $`e`$ are precisely edges meeting $`X_e`$. Counting incidences there gives

```math
d_F(e)+i\le d_{H^*}(e)=40-\ell(e).
```

In particular every vertex of $`J`$ has loss at most 11, using $`\delta(J)\ge29`$. On a partially exposed host we use the same formula for loss. Adding edges only increases it.

## Local facts

For a clique $`Q`$ of host edges of loss at most $`c`$, write $`q=|Q|`$. A common neighbor below means an edge outside $`Q`$ conflicting with every member and having loss at most 11. The following finite facts are proved in [the enumeration section](#finite-verification).

1. For $`0\le c\le9`$, put $`s=11-c`$ and $`b=27-s-\lfloor s/2\rfloor`$. Any clique of size exactly $`b`$ has fewer than $`27+s-b`$ common neighbors.
2. For $`0\le c\le10`$ one has $`q\le c+16`$. Equality requires $`c\in\{7,8,10\}`$. At 7 and 10 there is an edge $`ab\in Q`$ with both endpoints of degree five already in an exposed subgraph $`P`$ on the endpoints of $`Q`$, and
   $`\sum_{v\in N_P(a)\cup N_P(b)}(5-d_P(v))\lt55-2q`$.
3. At $`c=8,q=24`$ the marked edges themselves have the following form. There are disjoint sets $`A,B,C,D,E`$ of sizes $`2,2,3,2,2`$. The edges are all pairs between the consecutive parts of the cycle $`A,C,B,E,D,A`$. Thus $`A\cup B`$ is full, the other seven vertices have marked degree four, and all twelve edges between $`A\cup B`$ and $`C`$ already have loss eight.
4. Any clique of 27 edges of loss at most 11 spans a support of 13 vertices with at least 32 host edges inside it.

The last case is impossible inside $`J`$. Indeed the support has room for at most one crossing. If there is a crossing $`xy`$ with $`y`$ outside, all edges incident with $`y`$ form a clique separating the internal edges from all remaining exterior edges in $`H^*`$. With no crossing use the empty separator. A vertex-critical graph cannot have vertices on both sides of a clique separator, since colorings of the two proper parts can be permuted to agree on the clique. Hence $`J`$ has at most $`32+5`$ vertices, contrary to [the 58-edge theorem](RESTRICTIONS.md). Here and below this is our only use of the earlier 58-edge result.

## Connected complement at all four stages

Suppose $`\overline F`$ is disconnected. Its components induce factors joined completely to each other in $`F`$. Their chromatic numbers add, so each factor is vertex-critical. Write $`|F|=k+s`$. Let $`u`$ count singleton factors, the universal vertices, and let the other $`t`$ factors have orders $`k_j+s_j`$ and chromatic numbers $`k_j`$. Thus $`\sum s_j=s`$.

Each $`k_j\ge3`$, since the only 2-critical graph is a single edge with disconnected complement. By [Gallai's bound](https://www.sciencedirect.com/science/article/pii/S0095895603000698), also in [Theorem C](https://arxiv.org/pdf/1911.09799v1#page=3), we have $`s_j\ge k_j-1\ge2`$. For a statement requiring edge criticality too, take a minimal subgraph of the same chromatic number. It spans by vertex criticality, and the complement stays connected.

If $`u=0`$, then $`t\ge2`$. A vertex of factor $`j`$ has at most $`s_j`$ nonneighbors by its internal minimum degree. Thus $`k+s-1-s_j+i\le40`$, giving $`s-s_j\le11`$. Summing gives $`(t-1)s\le11t`$. For two factors this implies $`k\le s+2\le24`$. For at least three, $`s\le16`$ and $`k\le s+t\le24`$. Both contradict $`k\ge27`$.

If $`u>0`$, a universal vertex has loss at most $`11-s`$, so $`s\le11`$. At $`s=0`$ the entire graph is a clique of size at least 27 in $`J`$, already excluded. Excess one is impossible. Otherwise

```math
u=k-\sum k_j\ge27-s-\lfloor s/2\rfloor=b.
```

Choose any $`b`$ universal vertices. They have at least $`k+s-b\ge27+s-b`$ common neighbors, contradicting local fact 1 with $`c=11-s`$.

Hence the complement is connected. Gallai now gives $`|F|\ge2k-1`$, in particular at least 53 at the last stage.

## Why a triple survives

Suppose $`i\le2`$ and $`F`$ has no independent triple. Put $`n=|F|`$, choose $`x`$ of minimum degree in $`F`$, and take its nonneighbors $`Q`$ excluding itself. They form a clique of size $`q=n-1-\delta(F)`$. All edges of $`F`$ have loss bounded by

```math
c=40-i-\delta(F)\le11,\quad
q-c=n-41+i\ge18-i.
```

At $`c=11`$ this needs a clique of at least 27 in $`J`$. Otherwise local fact 2 leaves only $`i=2,n=55,q=c+16`$. Write $`W`$ for the endpoints of $`Q`$. The two endpoints of the host edge $`x`$ neither belong to nor have neighbors in $`W`$. Thus the only edges of $`F`$ internal to $`W`$ are precisely $`Q`$.

For $`c=7,10`$ take the saturated edge $`ab`$ of fact 2. Beyond the other $`q-1`$ marked edges it can only see crossings at vertices in $`N_P(a)\cup N_P(b)`$. The available space gives strictly fewer than $`55-2q`$ of these. Its degree is therefore less than $`54-q=\delta(F)`$.

It remains to consider fact 3. Here $`\delta(F)=30`$. Call the twelve edges between $`A\cup B`$ and $`C`$ tight. Each has degree exactly 32 in $`H^*`$ and 30 in $`F`$, because it sees both removed sets. In particular it has exactly one neighbor from each set and no other neighbor outside $`F`$. No tight loss can increase.

For each tight edge, its 24 nonneighbors in $`F`$ form another clique of the same type by fact 3. It is disjoint from $`Q`$ as an edge set. It cannot use any vertex of $`W`$, since each already has at least four marked incidences and would need four more. Consequently any crossing in $`F`$ at $`W`$ must see **every** tight edge.

The seven spare incidences in $`W`$ all lead outside. Indeed an extra edge within or touching $`C`$ inside $`W`$ would give a tight edge a new common neighbor. An edge within $`D`$ increases the internal count in $`X_{ac}`$ for $`a\in A,c\in C`$, and similarly for $`E`$ using $`B`$. All $`D,E`$ pairs are already present.

Take a crossing $`dz`$ at $`d\in D`$. To see a tight edge $`bc`$ with $`b\in B,c\in C`$ would require $`zc`$, since $`b`$ is full and misses $`d`$. But then $`dz`$ is an extra edge within $`X_{ac}`$ for $`a\in A`$. This is impossible. Hence both crossings at $`D`$ are outside $`F`$, and likewise both at $`E`$. The two at $`D`$ both see the same tight edge $`ac`$, so they occupy different removed sets. Each crossing at $`E`$ must also be in a removed set, yet conflicts with both crossings at $`D`$. This contradiction proves the triple assertion.

Starting at any row, extend such a triple to a maximal independent set in the witness and pass to the next critical witness as above. The orders increase by at least three per row read backwards from 53. This proves the theorem, including the claim for arbitrary prescribed deletions.

## Counting high edges

Return to the original host and call the other edges low. Let $`M`$ count all high edges and $`L`$ be the conflict graph on the low edges retained in $`J`$. We use the local deficit and the charging argument in [Davis and Codex, proof of Theorem 3](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md#proof-of-theorem-3).

For a retained low edge $`e`$, at least 29 conflicts require six distinct vertices in $`X_e`$. Thus the endpoint degrees are $`(5,3)`$ or $`(4,4)`$. Counting conflicts gives

```math
\sum_{v\in X_e}(5-d_G(v))+|E(G[X_e])|\le1.
```

In particular each degree-five vertex is on at most one retained low edge. At degree four the retained low edges form isolated edges or paths of length two, since each such edge has at most one further degree-four neighbor at its two ends together and no common neighbor. As in that charging argument, assign four high incidences to each retained low edge. For type $`(5,3)`$ use the four others at the five-end. For an isolated $`(4,4)`$ edge at least five high incidences are available at its two ends. On a two-edge path give each edge the three outer incidences and one of the two middle incidences. None are reused. Therefore

```math
|L|\le\lfloor M/2\rfloor,\qquad |J|\le M+|L|.
```

We claim $`\Delta(L)\le7`$ and $`L`$ has no four-clique. For the degree bound count low incidences at the six vertices in $`X_e`$. At most one is at degree four and can contribute up to two, the others at most one each.

For the clique bound call the five-end of a retained $`(5,3)`$ edge its center and the three-end its tip. Its center has no other neighbor of degree three and its tip has no other neighbor of degree three. Two such edges conflict precisely by equal tips or adjacent centers.

* Four such edges cannot form a clique. If all tips differ, the four centers form a clique, giving three edges in one $`X_e`$. Otherwise take a group of $`r=2`$ or $`3`$ with the same tip. For any one of them the other $`r-1`$ centers in the group and the $`4-r`$ outside centers are in $`X_e`$. The edges between these two sets already number at least two.
* A retained $`(4,4)`$ edge $`f`$ sees at most one other edge of this type in $`L`$. All such edges must touch the single possible degree-four vertex in $`X_f`$. If two meet there and neither is the link to the end of $`f`$, that vertex has three degree-four neighbors. If one is the link, that link has a further degree-four neighbor at each end. Both cases violate the deficit bound.
* Any retained $`(5,3)`$ edge seeing $`f`$ does so through its center adjacent to an end of $`f`$, since $`X_f`$ has no degree-three vertex. Three such centers in a four-clique span at most one edge in $`X_f`$. At least two pairs must therefore share a tip, so all three have the same tip. Two see the same end of $`f`$. For one of these two low edges, its $`X_e`$ contains that degree-four end and the other center joined to it. This costs two units.
* Finally, if two edges of each type form a clique, the two $`(4,4)`$ edges must share the unique degree-four neighbor of the first center, and both centers must see that shared vertex. In $`X_f`$ the second $`(4,4)`$ edge uses the only deficit, so the two centers cannot be adjacent. They share a tip and give the same contradiction as before.

In any induced subgraph of $`L`$ on $`m`$ vertices take a maximum independent set of size $`a`$. Its closed neighborhoods cover the graph, with at most $`8a`$ incidences. Vertices covered only by one particular member form a clique, or two of them could replace it. Hence at most $`3a`$ vertices are covered just once. It follows that $`2m-3a\le8a`$, or $`a\ge\lceil2m/11\rceil`$.

If $`M\le42`$, then $`62\le|J|\le63`$. At order 62 there are at least 20 low vertices. Choose disjoint independent sets of sizes 4, 3, 3 successively in the remaining low graph, using the bound at 20, 16, 13. At order 63 there are at least 21, giving sizes 4, 4, 3 at 21, 17, 13. Either way at most 52 vertices remain, contradicting the last row of the theorem.

The tree assertion uses the same induction as in [the proof of Theorem 2](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md#proof-of-theorem-2). Only the one-node case needs the new bound. The temporary graphs on each side still preserve the node counts and edge loads.

## Finite verification

The search specializes [the local enumeration for 31 colors](https://github.com/1337isnot1337/solved-conjectures/blob/a97a349fa7bf8fed876078a388e25ec43ed6bb3c/research/erdos-nesetril/degree-five-31.md#enumerating-the-heavy-cliques) of OpenAI Codex and Cinna Davis. We keep unit weight for each marked edge, a hard loss cap $`c`$, and a minimum size $`b`$. The two final rows use $`b=26,27`$ instead of the join formula. No 31-color conclusion is used.

### Coverage

Mark the edges of a target clique and let $`r_v`$ be the marked degree at a host vertex. Choose a marked edge $`vi`$ maximizing $`r_v+r_i`$. Let $`D_v`$ be the marked edges not at $`v`$ but meeting $`N(v)`$, and define $`D_i`$ similarly. Their union is the clique minus $`vi`$. Orient $`vi`$ so that

```math
1+2|D_v|-|D_v\cap D_i|\ge q.
```

This is possible because the two orientations average to $`q`$. In $`D_v`$, an edge has coefficient one if it avoids $`i`$ but meets $`N(i)`$, and two otherwise.

1. **Expose the neighborhood.** Number $`v`$ as 5 and its neighbors as 0 through 4. Enumerate the graphs on those five up to permutation. For a vertex outside these six, its signature is its set of neighbors among 0 through 4. For each signature of size at least two try every multiplicity allowed by the remaining degrees. Singletons fill the unused slots. Retain the lexicographically largest multiplicity vector under the automorphisms of the five-vertex graph. This gives 34 graphs, 828,395 patterns and 66,074 representatives per cap.
2. **Choose the local edges.** Branch on the at most 20 candidates for $`D_v`$. Among columns with equal signature, order the vectors of marked incidences lexicographically, largest first with row zero first. Equal signatures have equal initial degree and the code orders these columns by index and their incidences by row. While earlier rows agree, we may reject a one in a column if the previous equal-signature column has a zero in that row. The entire adjacency of the five neighbors is known. Missing conflicts between chosen edges must be supplied by joining their two outside ends. Check that the necessary distinct connectors fit even when trying just one undecided edge. Loss can only increase. All orientation coefficients are fixed and positive, so including all live choices gives an upper bound on the score. Prune if no eligible orientation reaches $`b`$.
3. **Choose the spokes.** For a surviving $`i`$, let $`a_j`$ count the chosen incidences at neighbor $`j`$. Try every set $`T`$ of marked spokes containing $`i`$. For $`j\in T`$, $`r_j=a_j+1`$ so $`a_j\le a_i`$. No marked edge may exceed the endpoint sum $`m=|T|+a_i+1`$. Check losses and this bound throughout.
4. **Complete the clique.** Remaining marked pairs are outside the six and their signatures must together cover $`T`$. Each such pair meets an outside neighbor of $`i`$. There are at most four of these, each with at most four free host incidences. Thus at most 16 new vertices of empty signature are needed. Order them by smallest marked partner index, breaking ties arbitrarily. This partner has nonempty signature. Trying ordered pairs in lexicographic order and introducing fresh vertices consecutively then covers every case. An existing connector may itself be marked. At each missing conflict branch on all possible connectors between outside ends of the two edges. Extra host edges unnecessary to these conflicts may be omitted.
5. **Capacity tests.** At an outside vertex $`x`$, with current marked degrees denoted by $`r`$, allow at most $`5-r_x`$ further marks. For each local marked edge $`jx`$ also cap this by $`m-r_j-r_x`$. If the signature of $`x`$ misses a member of $`T`$, count possible partner vertices of nonempty signature and cap by that number too. Check the pair's degree, loss and signature constraints before counting it. For each $`j\in T`$ the sum of these capacities over its outside neighbors bounds the number of further pairs, even if some are counted twice. During extension the looser sum of remaining marked slots over outside neighbors of $`i`$ suffices. Emit every model reaching the threshold and continue extending it.

At every step a target realization permits a choice among the branches, possibly after relabeling. Forced connectors and any other exposed edges are present in that realization. The printed model need not specify the entire induced host on the support. All the upper bounds allow further edges.

### Checking the models

The Python pass checks simplicity, degrees, marked edges, conflicts and losses. It retains only the marked endpoints and the host edges exposed between them, giving $`P`$. For the common-neighbor bound at $`q=b`$ it tries each other pair on the support, each support vertex with a fresh partner, and two fresh vertices. It adds the proposed edge if needed. For the first missed mark it tries all four connecting pairs that fit, repeating until every mark is seen. Reject if the loss caps fail. For a genuine neighbor, a successful branch uses only edges of the realization. In particular forgetting other incidences of a fresh endpoint is safe.

No pair of fresh vertices succeeds. Each feasible internal pair contributes one, and each support vertex with a feasible fresh partner contributes its entire remaining capacity. Counting these possibilities separately can only overestimate the simultaneous number. For the equality cases the code checks the displayed incidence inequality or the full adjacency description directly. For the last row it checks order 13 and 32 exposed edges on the support.

| Loss cap | Minimum size | Records | Largest size seen | Common bound at minimum | Needed for a join |
| --- | --- | --- | --- | --- | --- |
| 0 | 11 | 0 | — | — | 27 |
| 1 | 12 | 0 | — | — | 25 |
| 2 | 14 | 12 | 14 | 0 | 22 |
| 3 | 15 | 85 | 16 | 1 | 20 |
| 4 | 17 | 252 | 17 | 0 | 17 |
| 5 | 18 | 7,762 | 20 | 6 | 15 |
| 6 | 20 | 2,355 | 21 | 1 | 12 |
| 7 | 21 | 3,541 | 23 | 4 | 10 |
| 8 | 23 | 730 | 24 | 2 | 7 |
| 9 | 24 | 159 | 24 | 4 | 5 |
| 10 | 26 | 45 | 26 | — | — |
| 11 | 27 | 177 | 28 | — | — |

The three equality counts for $`q=c+16`$ at caps 7, 8 and 10 are 48, 38 and 45. Counts include repetitions. The first ten thresholds are all at most $`c+16`$, so smaller unseen cliques cannot affect fact 2.

### Replay

Run from the directory of this note with C++20 and Python 3.10 or later. No third-party Python packages are needed.

```sh
c++ -std=c++20 -O3 check_58.cpp -o check_58
./check_58
c++ -std=c++20 -O3 enumerate_layers.cpp -o enumerate_layers
python3 check_layers.py ./enumerate_layers
```

The first run checks the earlier small-order input. The final lines should be `PASS: 429 excluded, 16 small, 3358049 leaves` and `PASS 15118 local models with repetitions`. The programs check the finite steps. The critical graph, deletion, coverage and counting arguments require mathematical review.

Internal checks with Apple Clang 21.0.0 and CPython 3.14.2 included an address and undefined-behavior sanitizer build. Reversing the neighbor-graph representative convention and the local degree order while omitting the partner-count pruning reproduced the table. A separate local calculation enumerating covers of missed marks before assigning connectors agreed for all 12,364 records used for the common bounds. These variants share parts of the search and are not an independent proof.

## Relation to previous work and the remaining gap

The target is the odd-degree refinement in [Cranston, Conjecture 28](https://arxiv.org/pdf/2210.05915v4#page=20). The weaker [Erdős 149](https://www.erdosproblems.com/149) palette gives 31 here. The repository's [31-color theorem](https://github.com/1337isnot1337/solved-conjectures/blob/a97a349fa7bf8fed876078a388e25ec43ed6bb3c/research/erdos-nesetril/degree-five-31.md) uses a reserved color. An attempt to tighten clique weights alone encounters even the nine edges incident to the two ends of an edge in a locally tree-like 5-regular graph. All nine conflict and can all have zero loss. For example, complete a sufficiently deep finite 5-regular tree neighborhood by the doubling construction above. A uniform weight above $`2/9`$ at zero loss already violates a sum bound of two on this clique.

The [earlier size theorem](https://github.com/1337isnot1337/solved-conjectures/blob/3c2af38e69c9fca20b802462e0ad90aa096f2094/results/erdos-nesetril/PROOF.md) includes a one-matching condition for even degrees. Here we reverse the choice of a reserved class. We start from arbitrary deletions, extend them maximally and use the degree they consume in a surviving critical graph. Forcing many common neighbors of a low-loss clique rules out a disconnected complement even after three deletions.

The prior-work check through 26 December 2026 also covered the two repository branches, issue 339, related PRs, and searches for strong chromatic index, critical restrictions, induced matchings and maximum degree five. [Hu, Kong and Xue](https://arxiv.org/abs/2611.25381) cover Ore-degree at most nine. [Liu, Wang and Shao](https://arxiv.org/abs/2612.33441) address degree four and [Cheng and Wang](https://arxiv.org/abs/2612.29989) large degree. [Lu, Qiao, Ying and Song](https://arxiv.org/abs/2611.38638) bound clique size. These results have different hypotheses or conclusions. We found no prior statement giving the four deletion bounds here. This bounded search does not establish priority.

A general 5-regular host can have arbitrarily many high edges. The proof gives no reason for three matchings to leave at most 52 edges or for two to hit all induced matchings of size three in such a host. Thus it leaves the general 29-color question open.
