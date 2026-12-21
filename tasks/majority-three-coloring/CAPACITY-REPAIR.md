# Majority choice by repairing an initial coloring

**Theorem.** In any finite loopless digraph without parallel arcs, give each vertex a list of three distinct colors. Fix at most **4,874** vertices of outdegree at least 73. One can choose a color from each list so that at every fixed vertex at most half its out-neighbors have its color. Opposite arcs are allowed. There is no indegree assumption.

In particular this proves majority three-choosability for minimum outdegree 73 through order 4,874. For a larger graph the statement about prescribed vertices places no requirement on the others. Below we also give a sufficient condition for arbitrary orders and a bound as the minimum outdegree grows.

This is partial progress on [#2572](https://github.com/1337isnot1337/solved-conjectures/issues/2572) and [#1762](https://github.com/1337isnot1337/solved-conjectures/issues/1762). **Unrestricted degree 73 remains open.** The [December 21 report](https://github.com/1337isnot1337/solved-conjectures/issues/2572#issuecomment-7894307188) treats 304 prescribed vertices in a 73-regular graph with a common palette and also gives at most 37 matches elsewhere. We use neither that result nor the [degree-77 proof](https://github.com/1337isnot1337/solved-conjectures/blob/8569eeb5347e05c1021bdbd5d21914141ff3ddcd/research/majority-three-coloring/REGULAR-77.md).

## Repair in order of available capacity

Let $U$ be the set of vertices being tested. At $y\in U$ test a specified set of $k_y$ distinct out-neighbors and allow $s_y$ matches. Choose an initial color independently and uniformly from each list. Write $N_a(y)$ for the number of tested neighbors of color $a$. Call $y$ bad if its own color has count greater than $s_y$. Only vertices of $U$ can be bad.

Fix an integer $h\ge1$. Call a bad vertex *dangerous* if some other color on its list has count at least $s_y+2-h$. For a bad vertex $x$ and an alternative $b$ on its list, let $P_b(x)$ consist of those $y\in U$ that test $x$ and initially have color $b$. Define

```math
C_b(x)=\min\left(\{h\}\cup\{(s_y-N_b(y))_+:y\in P_b(x)\}\right).
```

Here the positive part is the maximum with zero. Use the same definition for the other alternative $c$. The score of $x$ is $1/(1+C_b(x)+C_c(x))$.

**Repair lemma.** If there are no dangerous vertices and the sum of scores over the bad vertices is less than one, all tests can be satisfied.

Order the bad vertices by nondecreasing sum of their two capacities. At position $i$, starting at one, the first $i$ scores sum to at least $i/(1+C_b(x)+C_c(x))$. Thus $i-1\lt C_b(x)+C_c(x)$. The numbers of previous moves to $b$ and $c$ sum to at most $i-1$. Move $x$ to an alternative for which the previous number of moves to that color is strictly below its capacity. Each bad vertex moves once, and no color receives more than $h$ moves.

A moved vertex receives at most $s_x+1-h$ initial matches to its new color and at most $h-1$ additional matches, since its own move cannot count. For an initially good vertex $y$ of color $b$, consider the **last** move to $b$ by a tested neighbor of $y$. Immediately after that move, the total number of moves to $b$ so far is at most $s_y-N_b(y)$. This bounds all gains at $y$, even if moves elsewhere continue. With no such move it cannot gain. This proves the lemma.

**Local version.** Form a graph on the bad vertices. For each $y\in U$ make the bad vertices in the union of $`\{y\}`$ and its tested set a clique. It suffices that there is no danger and, for each bad vertex, the scores in its closed neighborhood sum to less than one.

Use the same order but count only previous moves by adjacent vertices. If $x$ has $j$ earlier neighbors, its closed neighborhood has score at least $(j+1)/(1+C_b(x)+C_c(x))$, so a move is available. In a test clique, the last move to a given color counts all earlier moves to it in that clique. Thus at most $h$ vertices of the clique move to any one color, including the center if it moves to that color. For an initially good center the last such move also respects its initial slack. This gives both conclusions of the repair argument locally. The estimate below uses the simpler global sum.

## Estimating the score

Let $B_k$ have the binomial distribution with parameters $k,1/3$. Use

```math
p(k,s)=\Pr(B_k>s),\qquad
q_t(k,s)=\tfrac13\Pr(B_{k-1}\ge s-t)\quad(0\le t\lt h).
```

Let $A(k,s,h)$ be twice the probability that in $k$ uniform draws from three colors the first count exceeds $s$ and the second is at least $s+2-h$. At $x$ the bad and dangerous probabilities are at most $p(k_x,s_x)$ and $A(k_x,s_x,h)$. Indeed, condition on the initial color at $x$. At each tested neighbor relabel its list bijectively to the list of $x$, keeping every common color. This can only increase the counts in question and gives independent uniform draws on the list of $x$. Use a union bound over the two alternatives for danger.

Fix the initial color $a$ at $x$. For this estimate define both capacities by the same rule even when $x$ is good. For $0\le t\lt h$, the event $C_b(x)\le t$ is a union over testing predecessors $y$ of the events that $y$ initially has color $b$ and at least $s_y-t$ of its other tested neighbors have color $b$. Each has probability at most $q_t(k_y,s_y)$. Their complements are decreasing events in independent indicators of color $b$. Hence

```math
\Pr(C_b(x)\le t\mid x\text{ has }a)
 \le F_x(t):=1-\prod_{y\in U:\ y\text{ tests }x}(1-q_t(k_y,s_y)).
```

For the product bound, two decreasing functions of a single Bernoulli variable have nonnegative covariance by the two-point formula. Condition on all but one variable and iterate, since the conditional means remain decreasing. Apply this successively to the complements.

Let $I,J$ be independent variables on $0,\ldots,h$ with distribution function $F_x$ below $h$ and value one at $h$. Then the expected score at $x$, counting zero when good, is at most

```math
p(k_x,s_x)\,\mathbb E\frac1{1+I+J}. \tag{1}
```

Here independence is only for the comparison variables. To see the required direction, write $1/(1+i+j)$ as the integral of $z^i z^j$ over $0\lt z\lt 1$. Conditional on the fixed color at $x$, the bad indicator, $z^{C_b(x)}$ and $z^{C_c(x)}$ are nonnegative increasing functions of the three respective color classes $a,b,c$. For any such functions the expectation of the product is at most the product of expectations. Indeed, holding all but one site fixed, each function is a nonnegative baseline plus a nonnegative increment times the indicator of its color at that site. At most one increment occurs, whereas the product of means includes all cross terms. Average out this site and iterate. This works even if a color is missing from some lists. The distribution bounds now give (1) by monotonicity and integration.

## Finite comparisons

For each row of this table put $k=73-e$, $s=36-e$. The last two columns give integers $u,v$.

| $e$ | $h$ | order limit $N$ | $u$ | $v$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 8 | 4874 | 1259385 | 7751 |
| 1 | 8 | 2653 | 1488561 | 10630 |
| 2 | 7 | 1430 | 1800884 | 14674 |
| 3 | 6 | 763 | 2226902 | 20304 |
| 4 | 6 | 406 | 2796373 | 28033 |
| 5 | 5 | 217 | 3546418 | 37178 |
| 6 | 4 | 118 | 4484970 | 46613 |

For an integer $r\ge0$, let $f(r)$ be the mean reciprocal in (1), using distribution function $1-(1-q_t(k,s))^r$ for $t<h$. The comparisons are

```math
 f(r)\le\frac{u+v(r-k)}{10^7},\qquad
 N\left(p(k,s)\frac{u}{10^7}+A(k,s,h)\right)<1. \tag{2}
```

Run `python3 check_capacity_repair.py` in this directory. The [checker](check_capacity_repair.py) starts each power at one, multiplies by $1-q_t$ and rounds down to a multiple of $10^{-18}$ at every step. This makes the comparison capacities stochastically smaller and the computed expectation an upper bound. The powers remain ordered in $t$. Integer comparisons cover all 3,911 values across the seven rows before the increasing right side reaches one. The second test uses exact binomial and multinomial counts. In the first row the product is less than $0.99983916$.

If all tests use the same $k,s$, take $r_x$ to be the number of tests containing $x$ as a neighbor. Then $\sum_{x\in U}r_x\le k|U|$. Summing the affine bound in (2), the expected total score plus the expected number of dangerous vertices is less than one for $|U|\le N$. Some draw has sum below one, so the repair lemma applies.

## Unequal degrees in the first row

At every tested vertex of even outdegree discard one outgoing arc. Restoring it increases both the allowance and the possible number of matches by one. Thus $k_y=2s_y+1$ with $s_y\ge36$. Write $k=73,s=36,h=8$. We claim

```math
p(k_y,s_y)\le p(k,s),\quad A(k_y,s_y,h)\le A(k,s,h),\quad
k_y q_t(k_y,s_y)\le k q_t(k,s).
\tag{3}
```

For a binomial upper tail starting at $j$, adding two trials and raising the threshold by one decreases the tail by $(4b_j-b_{j-1})/9$, where $b_i$ are the old masses. For $p$ use $2l+1$ trials and $j=l+1$, so $b_{j-1}/b_j=2$. For $q_t$ use $2l$ trials and $j=l-t$ with $l\ge36$, $t\le7$. Here $b_{j-1}/b_j\le2$ and all successive ratios from $b_j$ onward are at most $43/60$. So the old tail is at most $(60/17)b_j$. The relative decrease is at least $(2/9)(17/60)>2/(2l+3)$, enough for the increasing degree factor. For $A$ the relevant triples of counts are $l+1+i,l-6+j,6-i-j$ for nonnegative $i,j$ with $i+j\le6$. When $l$ increases by one, each of these probabilities has ratio

```math
 \frac{(2l+3)(2l+2)}{9(l+2+i)(l-5+j)}<1.
```

For a tested vertex $x$ put $r_x=\sum_{y\in U:\ y\text{ tests }x} k/k_y$. Still $\sum_{x\in U}r_x\le k|U|$. Write $r_x=m+\theta$ with $m$ integral and $0\le\theta\lt1$. By (3), writing $q=q_t(k,s)$,

```math
 1-F_x(t)\ge\prod_y(1-q k/k_y)\ge(1-q)^m(1-q\theta),
```

where the product uses the same testing predecessors. For the last step, among weights in $[0,1]$ of fixed sum, shifting mass between two fractional weights until one reaches an endpoint can only decrease the product if we shift toward the larger weight. This follows by expanding the two factors. Repeat until at most one fractional weight remains.

Thus the comparison variables can be replaced by stochastically smaller variables whose law is the mixture for $m$ and $m+1$ with weights $1-\theta,\theta$. The new expectation of $z^I$ is the corresponding mixture. Squaring for the two independent comparison variables and integrating, convexity of the square bounds the expectation of $1/(1+I+J)$ by $(1-\theta)f(m)+\theta f(m+1)$. Thus (2) still gives the same affine bound at $r_x$. Summation proves the theorem.

## Blocks of arbitrary total order

A 73-outregular digraph admits a majority choice from lists of three if its vertices can be partitioned into blocks as follows. In each block choose a row of the table, possibly different for different blocks. Require at most $N$ vertices in the block and at most $e$ out-neighbors outside the block at each of its vertices. Test exactly $73-e$ internal out-neighbors per vertex. The constant-test argument gives at most $36-e$ internal matches on these tests. The $e$ ignored neighbors, including all external ones, can add at most $e$ matches. The blocks therefore work together. For example, blocks of order at most 1,430 can each allow two external out-neighbors per vertex.

## A growing minimum outdegree

For odd $d$ put $p_d=\Pr(B_d>d/2)$. Given a fixed $0\lt\epsilon\lt 1/3$, for all sufficiently large odd $d$, majority choice from lists of three holds whenever the minimum outdegree is at least $d$ and

```math
 n\le (1/3-\epsilon)d/p_d.
```

Again reduce even degrees by one. Take $h=\lfloor(1/6-\epsilon/4)d\rfloor$. Except on an event of probability tending to zero, every bad vertex has both capacities equal to $h$ and none is dangerous. Here are the details.

For a predecessor of reduced odd outdegree $k\ge d$, the threshold in $q_{h-1}$ exceeds the mean $(k-1)/3$ by at least $\epsilon k/4$. Thus $q_{h-1}\le\exp(-c k)$ for some $c>0$ depending only on $\epsilon$, by [Hoeffding’s inequality](https://doi.org/10.1080/01621459.1963.10500830). For a retained arc $y\to x$, use the product argument from (1) on the bad event at $x$ and a loss caused by $y$ for a specified alternative. The two events use distinct colors. Summing over the arcs and the two alternatives bounds the probability of any such loss by $2p_d\sum_y k_y\exp(-c k_y)$. This tends to zero since $n p_d=O(d)$ and $k\exp(-ck)$ decreases for $k\ge d$ once $d$ is large. For danger, use the three-color relabeling above. Conditional on the first count exceeding $k/2$, the second count is a mixture of fair binomials on at most $(k-1)/2$ trials. The threshold for the second count is at least $k/3$, so Hoeffding’s inequality shows the total danger probability is at most $2n p_d\exp(-c' d)$ for an absolute $c'>0$.

Finally the expected number of bad vertices is at most $np_d$. Its probability of exceeding $2h$ is at most $np_d/(2h+1)$, bounded away from one. With positive probability none of the exceptions occurs, and at most $2h$ bad vertices have score $1/(2h+1)$ each. This proves the claim. The direct first-moment test on unmodified random colors would require $np_d\lt 1$.

## Scope and checks

The [original paper, Theorem 3 and Section 5](https://arxiv.org/abs/1608.03040) gives large-outdegree conditions and asks the regular question. [Wang and Wu, Theorem 1.2](https://doi.org/10.14445/22315373/IJMTT-V69I1P505) give the sufficient condition $\delta^+>28\ln n$ for three common colors. [Anastos, Lamaison, Steiner and Szabó](https://arxiv.org/abs/1911.01954) treat low degrees and the odd-to-even reduction. The list formulation follows [Anholcer, Bosek and Grytczuk](https://arxiv.org/abs/1608.06912). The score argument above uses the initial slack at predecessors and the global counts of moves to each color. Even with maximum capacities, each bad vertex contributes at least $1/(2h+1)$. Controlling an expected total does not ensure the local inequalities simultaneously at arbitrary order.

Written proof and local integer checks, developed with OpenAI Codex. No Lean formalization or independent review of this argument.
