# Twenty strong edge colors at Ore-degree eight

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex, 29 December 2026

[Issue 339](https://github.com/1337isnot1337/solved-conjectures/issues/339) · [Clique checker](check_ore_eight.cpp) · [Counting check](check_ore_eight_counts.py) · [Ore-degree nine](https://github.com/qqhgdkktu/solved-conjectures/blob/3ff7bb899b3161e177926bbea404486e5225fd35/research/erdos-nesetril/ORE.md)

**Theorem (research candidate).** Let $`G`$ be a finite loopless multigraph with $`d_G(x)+d_G(y)\le8`$ for every edge $`xy`$, counting multiplicity. Then $`G`$ admits a **strong edge coloring with at most 20 colors**. Distinct edges at distance one or two in the line graph must receive different colors, including parallel copies. This bound is sharp.

This gives the $`B(8)=20`$ case of the [Chen–Huang–Yu–Zhou conjecture](https://doi.org/10.1016/j.disc.2019.111779) as stated in [Hu, Kong and Xue, Conjecture 1.2](https://arxiv.org/pdf/2611.25381v1#page=2). For simple graphs [Chen, Chen, Zhao and Zhou](https://doi.org/10.1007/s10878-020-00582-4) proved 21. [Wang](https://arxiv.org/abs/2602.03862) obtained 20 under a maximum average degree hypothesis. [Liu, Wang and Shao](https://arxiv.org/pdf/2612.33441v1#page=2) obtained 20 for maximum degree four. Here degrees above four are allowed. The proof uses their coloring criterion and a finite computation.

## Sharpness and parallel edges

Replace each vertex of a five-cycle by an independent pair and each cycle edge by a complete bipartite graph between the corresponding pairs. The graph is 4-regular. Any two edges share an endpoint or have endpoints joined by an edge, so all 20 edges require different colors.

If an edge $`e=xy`$ has a parallel copy, deleting $`e`$ preserves both the degree bound and all conflicts among the remaining edges. Put $`a=d_G(x)`$ and $`b=d_G(y)`$. At most $`a+b-3`$ other edges meet $`x`$ or $`y`$. Each of at most $`a-2`$ other neighbors of $`x`$ contributes at most $`7-a`$ further conflicts, and likewise at $`y`$. The total is at most

```math
a+b-3+(a-2)(7-a)+(b-2)(7-b)
=1+(a-2)(8-a)+(b-2)(8-b)\le17,
```

since $`a,b\ge2`$ and $`a+b\le8`$. Thus a color is available for $`e`$ after coloring the smaller graph. Induction reduces us to **simple** graphs.

## A clique with large conflict degrees

Set $`H=L(G)^2`$. Two edges conflict when they meet or an edge of $`G`$ joins their endpoints. This is adjacency in $`H`$, so a proper coloring of $`H`$ gives a strong edge coloring of $`G`$. For $`e=xy`$ again write $`a=d_G(x)`$ and $`b=d_G(y)`$, and let $`X_e=(N_G(x)\cup N_G(y))\setminus\{x,y\}`$. The conflicting edges are exactly the edges incident with $`X_e`$. Therefore

```math
d_H(e)=\sum_{z\in X_e}d_G(z)-|E(G[X_e])|
\le (a-1)(8-a)+(b-1)(8-b)\le24.
```

Each neighbor on the $`x`$ side has degree at most $`8-a`$, and likewise at $`y`$. For $`d_H(e)\ge20`$ the possible endpoint degree pairs up to order are $`(3,3),(3,4),(3,5),(4,4)`$. Their respective upper bounds are $`20,22,22,24`$.

Let $`Q`$ be a nonempty clique of $`H`$ all of whose vertices have degree at least 20 in the full $`H`$. Call the corresponding edges in $`G`$ red. We prove

```math
S(Q)=\sum_{e\in Q}(d_H(e)-14)\le108.
```

By [Liu, Wang and Shao, Corollary 1](https://arxiv.org/pdf/2612.33441v1#page=2), even 109 suffices to conclude $`\chi(H)\le20`$. Alternatively the [criterion of Davis and Codex](https://github.com/1337isnot1337/solved-conjectures/blob/2386ddde5c3a7c58cdcc1ae3d0836ddea4cc32de/research/erdos-nesetril/critical-partitions.md#a-coloring-criterion) applies with $`K=20`$ and $`s=89/3`$, since $`(d-14)(89-3d)\ge162`$ for $`20\le d\le24`$ and hence $`1/(s-d)\le(d-14)/54`$. Both criteria use the switching construction of Liu, Wang and Shao.

## When no red endpoint has degree five

Let $`P`$ be the graph induced by the red endpoints. Every conflict within $`Q`$ persists in $`P`$. Put $`p_z=d_P(z)`$ and $`d_z=d_G(z)`$ there. Attach $`4-p_z`$ private leaves to each $`z`$, then repeatedly take two disjoint copies of the current graph and join corresponding vertices of degree below four. After at most four rounds the result $`F`$ is simple and 4-regular.

For $`e=xy\in Q`$ use $`X=(N_P(x)\cup N_P(y))\setminus\{x,y\}`$. Vertices omitted from $`X_e`$ when passing to $`X`$ are covered by the unused incidences at $`x,y`$. Thus

```math
\begin{aligned}
d_H(e)
 &\le\sum_{z\in X}d_z-|E(P[X])|
    +\sum_{u\in\{x,y\}}(d_u-p_u)(8-d_u)
 \\ &\le 4|X|-|E(P[X])|+\sum_{u\in\{x,y\}}4(4-p_u)
 =d_{L(F)^2}(e).
\end{aligned}
```

For $`d_u=4`$ the corresponding free-incidence term is unchanged. For $`d_u=3`$ it increases by $`1+p_u`$, which accounts even for omitted neighbors of degree five. The last equality holds because the private leaves added at $`x,y`$ have no edges to each other or to $`X`$ in the original copy of the construction.

Now [Liu, Wang and Shao, Theorem 2](https://arxiv.org/pdf/2612.33441v1#page=2) gives the bound 108 in $`L(F)^2`$, hence also in $`H`$. The optional `--regular` run below independently checks the required inequality in the 4-regular case.

## When a red endpoint has degree five

Choose a red edge $`vw`$ with $`d_G(v)=5`$. Necessarily $`d_G(w)=3`$. Put $`A=N_G(v)\setminus\{w\}`$ and $`B=N_G(w)\setminus\{v\}`$. A common neighbor would lose at least five from the upper bound 22, by counting it only on the $`v`$ side. Thus the sets are disjoint. With $`D=A\cup B`$ the exact degree formula becomes

```math
22-d_H(vw)=\sum_{i\in A}(3-d_G(i))+
\sum_{i\in B}(5-d_G(i))+|E(G[D])|\le2.
```

The large degree at $`v`$ has forced a tight constraint. Among these six neighbors there are at most two missing degree units or internal edges **combined**. The full list of possible red edges is now local. Apart from $`vw`$, every one meets $`D`$. We use this to bound $`S(Q)`$ by an exhaustive check.

### Enumerating neighborhoods

1. Label $`A`$ by 0 through 3 and $`B`$ by 4 and 5, with $`v,w`$ at 6 and 7. The functions `deficits` and `internal_edges` try all choices in the last display, respecting the prescribed degrees and the Ore bound. Internal edges are generated in increasing pair order. No symmetry on these six labels is assumed.
2. Let $`C`$ consist of all remaining vertices adjacent to $`D`$, outside $`D\cup\{v,w\}`$. Represent each $`z\in C`$ by its nonempty neighbor set in $`D`$. Its degree is at most $`c_z=\min_{i\in N_G(z)\cap D}(8-d_G(i))`$. The function `profiles` tries every multiset of such sets filling the remaining incidences of $`D`$, rejecting a set only when its size exceeds its cap. It processes the smallest label with unfilled incidences. All remaining sets containing that label have it as their least member, so they can be taken in nonincreasing order of binary mask, with ties allowed. Once that label is full, the ordering restarts. This loses no multiset.
3. All edges incident to $`v,w`$ or $`D`$ are now fixed. Thus two possible red edges not yet in conflict can conflict in the host only if both have an endpoint in $`C`$ and those two endpoints are joined. When both edges are selected, the search inserts this forced connector, unless some endpoint has reached its cap. No other unknown edges are needed as witnesses.

### Bounding the weight during search

Write $`R`$ for the current graph of known edges, including any forced connectors. For $`i\notin C`$ in this graph put $`c_i=d_G(i)`$. Each candidate $`e=xy`$ is oriented with $`x\notin C`$. Reject it if $`d_G(x)\lt3`$. With $`X=(N_R(x)\cup N_R(y))\setminus\{x,y\}`$ an upper bound on $`d_H(e)`$ is

```math
U(e)=\sum_{z\in X}c_z-|E(R[X])|+
\begin{cases}
(c_y-d_R(y))(8-c_y),&y\in C,
\\ 0,&y\notin C.
\end{cases}
```

Indeed only $`y\in C`$ can have missing neighbors. For $`p=d_R(y)\ge1`$ their contribution is at most $`(d_G(y)-p)(8-d_G(y))`$. Since $`d_G(x)\ge3`$, we have $`c_y\le5`$. On integers from $`p`$ to 5 the function $`(t-p)(8-t)`$ is nondecreasing, since its forward difference at $`t\le4`$ is $`7+p-2t\ge0`$. This proves the bound, including when some of the missing neighbors have larger degree than $`8-c_y`$.

Cap $`U(e)`$ also at 24 if $`d_G(x)=4`$ and 22 otherwise. The function `weight` returns zero below 20 and the capped value minus 14 otherwise. The function `exceeds` starts with $`vw`$ selected, branching on exclusion or inclusion of each remaining edge. It removes candidates unable to conflict with selected edges, rules out ineligible weights and prunes if the upper weights of selected and undecided edges together sum to at most 108. A genuine violating clique would survive along its own choices, since every inserted connector would belong to its host and every upper bound holds at the step where it is used. There is no assumption that the partially specified graph itself is a valid host. No branch survived.

### Alternative check in the 4-regular case

Use a red anchor $`vw`$ of **minimum** conflict degree in the clique of the 4-regular graph. All neighboring degrees are four. If there are $`t`$ common neighbors then $`4t+|E(G[D])|\le4`$. When $`t=1`$, five labels suffice and $`D`$ is independent. When $`t=0`$, try up to four internal edges on the six labels. The `canonical` test takes a minimum adjacency code under the independent permutations of the two triples. When a base is skipped, the recursion still visits its extensions by further internal edges. Then `profiles` and `exceeds` work as before. The anchor weight is exact since all edges at $`D`$ are fixed. Any edge whose upper weight drops below this exact weight is ineligible by the choice of anchor.

## Reproduction and limits

From this directory with C++20 and Python 3.9 or later, run

```sh
c++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror check_ore_eight.cpp -o /tmp/check_ore_eight
/tmp/check_ore_eight
/tmp/check_ore_eight --regular
python3 check_ore_eight_counts.py
```

Apple Clang 21 and Python 3.14 gave the following counts.

| Anchor | Bases | Neighborhoods | Search nodes | Surviving violations |
| --- | ---: | ---: | ---: | ---: |
| Degrees 5 and 3 | 217 | 2,308,340 | 12,203,218 | 0 |
| 4-regular | 110 | 4,478,779 | 180,807,434 | 0 |

All masks use at most 26 bits. At most 18 incidences lead outside, there are at most 25 candidates including the anchor, and the total score is at most 250. The C++ controls check a forced connector and an impossible connector. They also test the [equality example of Liu, Wang and Shao](https://arxiv.org/pdf/2612.33441v1#page=29) at thresholds 107 and 108. The [Python check](check_ore_eight_counts.py) separately counts the neighborhoods by extracting coefficients of a product of geometric series, one per allowed neighbor set. For the 4-regular case without a common neighbor it weights each labeled base by its stabilizer order divided by 36. It also checks the parallel-edge bound and the sharpness example. The counting check tests coverage totals and does not check the clique search.

I searched for prior results under “strong chromatic index”, “strong edge coloring”, “maximum edge weight” and “Ore-degree”, including the bounds 20 and 21 and the work cited above. I found no previous proof of this exact bound in the sources checked. This search is bounded. The proof has had internal AI-assisted review, including a separate enumeration of the degree-five neighborhoods by rows and a different branching rule on missing conflicts. No external referee report or Lean verification is claimed. The general maximum-degree-five question in #339 remains open here.
