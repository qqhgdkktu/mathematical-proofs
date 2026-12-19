# Wild sets for three-point teams with exceptional colours

Research note for [issue 155](https://github.com/1337isnot1337/solved-conjectures/issues/155) and [Dawkins, Nappo, Tong and Zimbizi, Conjecture 6.1](https://arxiv.org/abs/2610.22142). These are sufficient conditions on a colouring. **All seven unrestricted orders remain open in this note.**

## Results

Fix a minimum proper edge colouring of $K_{3t}$, with $t=5,7,9$ or $11$. Partition the vertices into $t$ teams of three. Each colour misses one vertex. Its team is the home team. Extend the partner involution of the colour by fixing this vertex.

A colour **respects the teams** if its partner involution permutes whole teams. Its home team is then fixed and the other teams are paired. Indeed, any fixed team of odd size must contain a fixed vertex. With teams indexed by $\mathbb Z/t\mathbb Z$, call a colour **compatible** if it respects the teams and acts on their indices as $i\mapsto 2h-i$, where $h$ is its home. The actual bijections between teams are arbitrary. One indexing must work simultaneously for the required colours.

**Theorem 1.** Each row suffices for wild number $2t$. The last column counts distinct winning partitions into triples for a fixed choice of teams and indexing.

| Order | Required colours | Wild edges | At least |
| --- | --- | ---: | ---: |
| 15 | 12 respecting the teams | 10 | 144 |
| 15 | 11 compatible | 10 | 196 |
| 21 | 16 compatible | 14 | 5,451 |
| 27 | 23 compatible | 18 | 193,914 |
| 33 | 28 compatible | 22 | 60,091,680 |
| 27 | All respect the teams, at least 19 compatible | 18 | 273,618 |
| 33 | All respect the teams, at least 25 compatible | 22 | 19,198,944 |

The first five rows impose no additional condition on the other colours. For example, an arbitrary proper reassignment of the edges of five named colours of a compatible $K_{33}$ colouring still gives the sharp value. The winning partition may depend on the reassignment.

**Theorem 2.** On nine teams, prescribe any near-one-factorization of $K_9$. Let $f_h$ be the partner involution of the matching missing team $h$, extended by $f_h(h)=h$. Suppose at least 25 of the 27 colours respect the teams and act as $f_h$ for their own home $h$. Then the wild number is 18. If all 27 follow this rule, at least 236,196 winning partitions work simultaneously for all choices of the within-team and between-team bijections realizing this quotient. With two exceptions there are at least five winning partitions.

**Even orders.** Every assertion transfers to the next even order if any vertex deletion meets its hypotheses. This gives the stated values at 22, 28 and 34 under the corresponding conditions. Order 16 is already known without conditions.

## Reduction and circles

By edge capacity, an odd minimum colouring consists of near-perfect matchings, with a different missing vertex for each. An even one consists of perfect matchings. Here one can also see attainment of the minimum palette by the usual round-robin construction on odd residues, with a new vertex joined in the missing colours for the even extension.

A winning partition is one in which no nonempty proper union of parts is invariant under any partner involution. Take two edges of a tree on each part. Adding any one colour connects the graph, since otherwise a component gives such a union. Conversely, an invariant union prevents connectivity for these trees. A colour-connecting set on the odd graph has no isolated vertex, by its missing colour, and no two-vertex component, by the colour of the edge joining that pair. This gives at least $3t-t=2t$ edges. On the even graph at most one isolated vertex is possible, since two would be cut off by their mutual colour. The same argument bounds the number of components by $t+1$, giving the same lower bound. After a successful deletion the extra vertex is a leaf in each colour test.

Use the circle construction of [Boruszewski on five teams](https://github.com/NOELOO6/wild-number/blob/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k15/five-teams.md) and [on seven teams](https://github.com/NOELOO6/wild-number/blob/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k21/three-point-teams/README.md). Choose a directed cycle $\pi$ of all teams, mark one point in each, and move each mark from $i$ to the triple based at $\pi(i)$. Two residents stay in each team. A resulting partition determines the marks and the directed cycle, by identifying the resident pair in each triple.

For a set of triples with indicator $s$ on the teams, the occupancy at team $i$ is

```math
v_i=2s_i+s_{\pi(i)}.
```

If a colour respects the teams with involution $f$, a closed union has equal occupancies on each pair of $f$. Since both bits can be read from $v_i$, the sets $S$ and $\pi^{-1}S$ are both invariant under $f$. Equivalently $S$ is invariant under both $f$ and $\pi f\pi^{-1}$. Thus whenever the graph formed by those two matchings is connected, **every** marking succeeds for this colour. Call such a circle good for $f$. Inverting the circle preserves goodness by conjugation.

Except in the first row, retain only circles good for every reflection $f_h(i)=2h-i$. The first row uses every circle. The C++ check lists directed cycles starting at team zero. To test connectivity, start at the missed team of the first matching and follow the two matchings alternately, starting with the second. Their union consists of the path between the two distinct missed teams and possibly alternating cycles. The path visits all teams exactly in the connected case.

## Counting cuts for exceptions

Declare exactly $k$ exceptions, padding with regular colours if needed. In the first row the regular colours are team-respecting, elsewhere in this section they are compatible. Let $j_c$ count edges of colour $c$ internal to some team. There are exactly $3t$ internal edges and every regular colour uses one. Consequently

```math
\sum_{c\ \mathrm{exceptional}}j_c=k .
```

This identity prices a concentration of internal edges in one exceptional colour against the other exceptions.

In the compatible rows, let $H$ be the set of homes of the exceptions. Every edge between teams $i,l$ has nominal home $(i+l)/2$ modulo $t$, including $i=l$. If this home lies outside $H$, its three regular colours exhaust the nine edges of this team pair, or the three internal edges for a single team. Hence every exceptional edge has nominal home in $H$. This argument does not require that the colouring arose by modifying a compatible one.

For one exceptional colour translate its home to zero. Enlarge $H$ to size $k$ if necessary and include zero. Multiplication by a unit preserves the permitted circles and the midpoint rule, so one mask per orbit suffices. In the first row simply take all teams as the mask. Project a matching to an unordered multiset of team pairs, including loops. The degrees, counting loops twice, are two at zero and three elsewhere. The check lists all such multisets supported on the mask, without imposing compatibility between different exceptional colours. It fills the least team with remaining degree and visits its partners in nondecreasing order. This visits every possible multiset. The endpoint numbers of the original edges inside a team will not be needed.

For a fixed colour, any disconnection has a nonempty closed side avoiding the missing vertex. Such a side has an even number of triples. Conversely an even closed side cannot contain the missing vertex. Enumerate these sides using all nonzero even-weight $s$. For each occupancy vector $v$, add

```math
3^{|\{i:v_i\in\{0,3\}\}|}
```

to a table $P(v)$ for each occurrence over the retained circles and sides. Given a specific subset of the colour's matching edges having incidence vector $v$, the marking is free in the empty and full teams. In a team with occupancy one the selected vertex must be the mark. With occupancy two the omitted vertex must be the mark. These are all the restrictions. The number of failed layouts for the colour is therefore at most

```math
Q=\sum_{F\subseteq M}P(\deg F),
```

where $M$ is its projected matching **with edge occurrences distinguished**. This counts a layout more than once if it has several closed sides. The empty subset has zero price. The implementation splits the edges into two lists and combines subset sums. Since $2|F|$ is divisible by three, only opposite cardinality residues modulo three contribute. Incidence vectors add without carries in base four. The multiplicity of a team pair is at most three, so the binomial weight of a nonempty proper selection from a run of $q$ equal pairs is $q$.

[The integer checker](team_prices.cpp) verifies $Q\le A+B(j_c-1)$ separately on every profile. Here are the maxima by $j_c$, starting at zero. Trailing impossible entries are omitted.

| Teams | Exceptions | Directed circles | Profiles | $A$ | $B$ | Maxima |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 5 | 3 | 24 | 269 | 1032 | 276 | 756, 936, 1206, 1584, 1728, 1368 |
| 5 | 4 | 4 | 68 | 194 | 55 | 138, 192, 249, 276, 246 |
| 7 | 5 | 48 | 5969 | 19905 | 3705 | 16200, 18252, 21168, 25530, 31020, 30672 |
| 9 | 4 | 198 | 12956 | 925830 | 150174 | 775656, 925830, 1076004, 946050, 922188 |
| 11 | 5 | 1440 | 2482033 | 39000000 | 4500000 | 34309170, 37471329, 38596905, 44155044, 52092396, 53895384 |

The combined loss from exceptions is at most $kA$. Subtract this from the number of directed circles times $3^t$. In the first row also subtract $12\cdot216$ for the twelve regular colours, using the next calculation. This proves the first five rows.

## When every colour respects the teams

For a fixed such colour, call a team pair active when its two marks are partners. Each pair is active with probability $1/3$ independently under uniform marking. An even side $S$ and its image $\pi S$ must both be unions of team pairs if they are to encode a closed side. The home team is omitted by parity. In the occupancy formula use $\pi S$ as the set of selected triples, so its preimage is $S$. Pairs in the symmetric difference require matched marks, since either both teams contribute their marks or both contribute the complements of their marks. This condition is also sufficient. Pairs outside the difference are simultaneously full or empty.

For each circle the checker enumerates all nonempty unions $S$ of the pairs and records every activity mask containing the required difference, counting each mask only once. With $b=(t-1)/2$ pairs, a mask of size $a$ represents $3^{t-b}2^{b-a}$ markings. By translation fix the missed team to zero and maximize the resulting count over all pairings of the other teams. The maximum is 216 for all circles on five teams, and 452,952 and 29,486,592 for the retained circles on nine and eleven teams. Subtracting eight times the latter maxima proves the last two rows.

## Arbitrary quotients on nine teams

For Theorem 2, call a circle good if it is good for all nine prescribed involutions. [The Python check](nine_teams.py) lists the 20,160 circles up to inversion. In standard circle coordinates it tests each of the 945 near-matchings directly by graph traversal, obtaining 432 good ones. Transporting these matchings along each circle gives a bitset of good circles for each labelled near-matching.

If both exceptions have the same home, the other eight homes exhaust their prescribed team pairs. The remaining edges join only the paired teams of the last matching or lie inside its home. Both remaining colours therefore also realize that matching. This includes the case of at most one exception by choosing the second from the same home.

Otherwise label the exceptional homes 0 and 1. Normalize the matching missing 0 to $12,34,56,78$ by relabelling, keeping 1 as the first endpoint. Here $ij$ denotes the edge between teams $i$ and $j$. For the matching missing 1, keep one representative under permuting and flipping the last three pairs of the first. Complete by choosing one matching missing each successive team, disjoint in edges from everything already selected. These nine matchings have 36 edges in total and hence exhaust the team pairs. Intersect their bitsets. The minimum and maximum good counts below refer to the resulting bitset sizes over completions.

For any fixed first two matchings the residual edges comprise three copies of each of their eight team pairs and one loop at each of 0 and 1. Split those multiplicities in all possible ways, keeping degree two at 0 and three elsewhere in the first colour. The other colour automatically has the complementary degree profile. For each retained orientation of a good circle apply the preceding subset count to each of the two multisets. Keep the circle only if **every** split gives combined loss strictly below $3^9$. This part tests the chosen orientation directly, without assuming that reversal preserves either exceptional colour test.

| Second matching | Splits | Completions | Minimum good | Maximum good | Minimum kept |
| --- | ---: | ---: | ---: | ---: | ---: |
| 02,35,47,68 | 8 | 168384 | 6 | 432 | 6 |
| 03,24,57,68 | 8 | 168384 | 6 | 100 | 6 |
| 03,25,47,68 | 2 | 173008 | 6 | 204 | 5 |

The 509,776 completions are normalized search leaves. Isomorphic systems can occur more than once. Without exceptions, both directions and all marks work for each good circle, giving $2\cdot6\cdot3^9=236196$. With two exceptions at least one marking works on each of at least five kept circles. This proves Theorem 2.

## A limitation of the reduction

For each colour form a rooted triple from its missed vertex and each ordinary edge of that colour. Let $D$ be the number of labels in excess of one per distinct rooted triple. If $r$ colours respect a partition into $t$ teams, then $D\ge r-t$. Indeed, each respecting colour labels its own home triple. Across $t$ home triples at most $t$ of these labels can be first occurrences. For instance, the two order-15 rows require $D\ge 7$ and $D\ge 6$ respectively.

This is a genuine restriction. In a deletion of a perfect one-factorization, two labels on the same triple would give an alternating square through the deleted vertex, contradicting Hamiltonicity of the pair. Thus $D=0$ in that class. Such order-15 deletions are [covered separately by Boruszewski](https://github.com/NOELOO6/wild-number/tree/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k16/perfect-redraw). They show why one cannot assume the team hypotheses in a general argument.

## Scope and replay

See [Boruszewski's preprint](https://doi.org/10.5281/zenodo.24764105) for wider context. His [five-team proof](https://github.com/NOELOO6/wild-number/blob/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k15/five-teams.md) allows two exceptions. His [seven-team proof](https://github.com/NOELOO6/wild-number/blob/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k21/three-point-teams/README.md) already handles every fully team-respecting colouring there. His [three-team theorem](https://github.com/NOELOO6/wild-number/tree/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/three-teams) uses three teams of varying size. His [cyclic order-27 theorem](https://github.com/NOELOO6/wild-number/tree/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k27) assumes an automorphism of the full colouring. Here the cyclic rule constrains only the pairs of teams. Each paired block can use its own bijection subject to proper colouring.

The open step is to treat arbitrary colourings that need not have any of these team structures. This is a computer-assisted argument with source for both finite checks. No independent referee or formal verification is claimed.

Run from this directory with a C++20 compiler and Python 3.10 or later. No downloaded data are used.

```sh
c++ -O3 -std=c++20 team_prices.cpp -o /tmp/wild-team-prices
/tmp/wild-team-prices
python3 nine_teams.py
```
