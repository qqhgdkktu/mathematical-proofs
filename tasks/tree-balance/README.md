# Two polynomial counts for phylogenetic tree shapes

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex · 29 December 2026

[Proofs](proof.md) · [Python implementation](balance.py) · [Independent finite checks](check.py) · [Research question](https://github.com/ms609/TreeTools/issues/123)

**Working note, corrected 29 December 2026.** We count rooted, unordered, unlabelled full binary trees by the difference of the raw Sackin and Colless indices. Let $`S`$ sum leaf depths and let $`C`$ sum absolute child-size differences. Two shapes with the same score count separately. Each individual shape counts once, regardless of its symmetries.

* **Near the minimum.** Fix $`k\ge 1`$. The number of shapes with $`n`$ leaves and $`S-C=2(n-1+k)`$ is a degree-$`k`$ polynomial in $`n`$ for $`n\ge 2k+1`$. Its leading coefficient is $`1/k!`$. At $`n=2k`$ the actual count exceeds the polynomial by one. This proves sharpness of the starting point.
* **At the maximum.** Let $`A(n)`$ count shapes maximizing $`S-C`$ at size $`n`$. For every fixed $`d\ge1`$ and all $`2^m>d`$, the numbers $`A(2^m+d)`$ and $`A(2^m-d)`$ are polynomials in $`m`$ of degrees $`2d-1`$ and $`d-1`$. For example, $`A(2^m+2)=m-1+\binom{m+1}{3}`$ for $`m\ge2`$.

**Earlier result.** The [Formal Phylogenetics draft of 4 December 2026](https://github.com/vltanh/phylogenetics-open-questions/blob/b8a8db48d67b7c5d78af957a56ead8d14f898edc/answers/packages/knuver2026.1-extremal-shape-count/docs/paper.tex#L157-L175) already gives both polynomial degrees at the maximum. Its plus range is identical. For $`2^m-d`$ the proof below adds one exponent, $`m=1+\lfloor\log_2 d\rfloor`$, precisely when $`d`$ is not a power of two. The fixed-excess count near the minimum concerns a different question.

Both results let us count at huge sizes using small initial tables. The shift in leaf count matters. [Schubr](https://research.luminaryoddities.org/LO-2026-0812/v/1/read) obtains exponential growth in the leaf count along repeated doublings of an odd integer greater than one.

## Run

Use Python 3.10 or later with the standard library. The following commands run from this directory.

```sh
python3 balance.py score 9 '[[9,1],[9,8],[8,2],[8,3]]'
python3 balance.py joint 6
python3 balance.py low 1000000 3
python3 balance.py high 1000000 2
python3 balance.py high 1000000 -4
python3 -B check.py
```

| Command | Expected result |
| --- | --- |
| `score` | `Scores(leaves=3, sackin=5, colless=1)` |
| `joint 6` | Five score pairs across six shapes. Two have $`(S,C)=(16,2)`$. |
| `low 1000000 3` | 166664666673499994 |
| `high 1000000 2` | 166666666667499999 |
| `high 1000000 -4` | 166666166667000000 |
| `check.py` | Four tests pass. |

The first input to `score` is the root identifier. The second is a JSON list of directed parent–child pairs. Use positive integers, with every nonroot vertex appearing once as a child. The root has depth zero. An empty list describes a single leaf. Edge order and vertex numbering are immaterial. Disconnected components, repeated children, cycles and unary vertices are rejected. For a multifurcation, `scores` returns the Sackin index and sets Colless to `None`. All counting functions assume binary trees.

## How to read the counts

* `scores(root, edges)` traverses the tree once, then processes the vertices in reverse traversal order. Summing descendant leaf counts over internal vertices counts each leaf once per ancestor. The two child counts also give the local Colless contribution. The algorithm takes linear space and a linear number of dictionary and integer operations.
* `joint(n)` groups shapes by $`(S,C)`$, starting with one leaf at $`(0,0)`$. For root sizes $`a\le b`$ the parent adds $`(a+b,b-a)`$ to the sum of child scores. For $`a\lt b`$ all pairs are distinct by size. At equal sizes take unordered pairs of score classes. Two different classes contribute the product of their counts, while one class of size $`u`$ contributes $`u(u+1)/2`$. The unique unordered pair of branches at the root proves this counts every shape exactly once. Dividing by the total gives the joint distribution for uniformly chosen shapes. Models that assign different probabilities to shapes need their own weights.
* `low_count(n, k)` uses the same pairing rule with the single excess statistic. For $`n\le2k`$ it counts directly. Otherwise it only needs sizes up to $`3k+1`$. Truncating at excess $`k`$ is exact because every split adds a nonnegative amount.
* `high_count(m, d, sign)` takes $`d>0`$, $`2^m>d`$ and sign $`+1`$ or $`-1`$. The CLI takes the **signed** offset as its last argument. For $`r=\lfloor\log_2 d\rfloor+1`$ the initial table extends at most to $`2^r+d\le 3d`$. Subsequent steps use just the offsets from 1 through $`d`$ and the split identities in the proof. Neither the size $`2^m`$ nor its tree shapes need to be constructed.

A polynomial of degree $`q`$ is determined by $`q+1`$ consecutive values beginning at a point $`u`$. Its value at $`u+t`$ is the sum of $`\binom{t}{i}\Delta^i P(u)`$ from $`i=0`$ to $`q`$, by iterating the forward shift $`1+\Delta`$. The routines `low_coefficients` and `high_coefficients` return these initial differences starting at $`u=2k+1`$ and $`u=r`$, respectively. Exact integer arithmetic is used throughout. The proofs establish the degrees before interpolation. The full histogram can grow much larger than these restricted tables.

## Checks and scope

The standard-library tests passed locally on Python 3.11, 3.13 and 3.14. They include the following comparisons.

* Splitting one leaf at a time and sorting sibling subtrees gives all 4,012 shapes with 1 through 14 leaves. Completeness follows because a deepest pair of siblings can be collapsed back to a leaf. The test compares direct leaf depths and fresh child counts to the edge-list algorithm and the full histograms. Totals agree with [OEIS A001190](https://oeis.org/A001190).
* An independent optimization over every possible split through 1,032 leaves checks the binary digit sum and the translated split sets. It also checks the polynomial counts at offsets 1 through 8 for all admissible exponents through 10. The maximizing counts at 10 and 12 leaves are 6 and 4. For offsets 3, 5, 6 and 7 a separate backward extrapolation from the earlier range checks the added exponent without using the new split identities.
* The joint distribution checks the near-minimum counts through 24 leaves for $`0\le k\le10`$. Further tests check the sharp threshold and top two coefficients through $`k=20`$, malformed inputs, a 3,000-leaf caterpillar and two large-exponent formulas.

These are finite regression checks. General validity rests on the written proofs. Review so far is AI-assisted. There is no external peer review or Lean formalization.

## Prior work and scope of novelty

The metrics and their linear evaluation are established. See [Fischer et al., *Tree balance indices*](https://arxiv.org/abs/2109.12281) and the [R package treebalance](https://cran.r-project.org/web/packages/treebalance/treebalance.pdf). [Knüver and Fischer](https://doi.org/10.1007/s00026-026-00860-8) study the difference, its extrema and a recurrence for the number of maximizers. Their [preprint, Corollary 2 and Discussion](https://arxiv.org/pdf/2509.04995v3#page=23) also asks for a direct formula. [Zixuan He](https://worldresearchstate.com/research/papers/WRS-P011299/v/1/) already gives such a formula using binary subwords and rule multiplicities. [Agnarsson](https://arxiv.org/abs/1106.4997) describes the related hypercubic bipartitions.

A search on 29 December 2026 covered those references, [Schubr's doubling result](https://research.luminaryoddities.org/LO-2026-0812/v/1/read), A397642, fixed excess near caterpillars, the Sackin–Colless joint distribution and fixed offsets from powers of two. That search missed [PR #1844](https://github.com/vltanh/phylogenetics-open-questions/pull/1844), closed without merge. Its [source record](https://github.com/vltanh/phylogenetics-open-questions/blob/b8a8db48d67b7c5d78af957a56ead8d14f898edc/answers/answer--knuver2026.1-extremal-shape-count.json) credits Codex as author and vltanh as director. Minimizing Colless minus Sackin there is equivalent to maximizing Sackin minus Colless here. We withdraw the earlier novelty suggestion for the two degrees in Theorem 2. We have not located the fixed-excess statement of Theorem 1 in the sources checked. No priority claim is made for either that statement or the endpoint refinement. The code is an independent Python implementation inspired by the public TreeTools discussion.
