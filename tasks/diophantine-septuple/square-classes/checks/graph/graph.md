# Odd sums and extension triangles

A set consists of distinct nonzero rationals. Adjacency means that the product plus one is a rational square, allowing zero. For a fixed Diophantine quadruple Q, a septuple through Q is equivalent to a triangle of distinct common neighbors outside Q. A triple with exactly two edges gives a 20/21 set.

## A finiteness statement for the Croatian olive

Use the seven functions x₁,…,x₇ in [Lasić and Claude, paper 125 v2, §§4–6 and Appendix A](https://rstation.ai/problems/diophantine_septuple/papers/125/v2), over E given by w² = f(k) = k⁴ − 2k³ + 12k² − 96k + 128. Their twenty prescribed edges omit the pair x₆,x₇. Write C = {x₁,…,x₅}. Fix any triple T = {a,b,c} in C, and use the smooth cubic

    y² = F(t) = (1+at)(1+bt)(1+ct) = At³+Bt²+Dt+1.

Lift each t in {0} ∪ (C ∖ T) ∪ {x₆,x₇} with either sign of its ordinate. Take an arbitrary signed sum of three of these five points, repetitions allowed, and write z for its abscissa. Replace one of x₆,x₇ by z, requiring z to differ from all seven original entries.

**Proposition.** Only finitely many rational points of E permit such a replacement with at least twenty edges. This allows unbounded height. The choices of T, signs, three points and retained endpoint may vary.

**Proof with exact polynomial computation.** All lifted ordinates are in the two classes ℚ(k) and wℚ(k). Add two of the same class first. For unequal abscissae t,u the two possible sum abscissae are

    (F(t)+F(u) ± 2√(F(t)F(u))) / (A(t−u)²) − B/A − t − u.

For equal abscissae use the tangent with slope F′(t)/(2y), or infinity. A cancelling first pair yields an old entry. Thus the final abscissa is U + Vw, with U,V in ℚ(k). The two conjugates, when distinct, have equal branch counts. Ignore finitely many poles, collisions, singular fibers and exceptional specializations of the formulas.

For each choice let L be the retained endpoint and take the three tests r = 1 + xz for x in (C ∖ T) ∪ {L}. Achieving twenty edges requires at least two of these three tests to pass, since there are only eighteen other pairs. This only uses necessity and requires no assertion of automatic compatibility with T.

For V = 0 count all geometric odd-order places of r over the k-line outside the zeros of f, including infinity if odd. Each contributes two branch points to the cover of E adjoining √r. For V ≠ 0 do the same for the norm (1+xU)² − f(xV)², counting one guaranteed branch point per such place. Indeed, the two valuations above the place sum to the valuation of the norm. These are lower bounds and zero carries no implication of squareness. The code counts finite places by the degree of the product of odd-exponent factors of numerator times denominator, removing its gcd with f. The parity at infinity uses the degree before this removal.

For every T there are ten choices of three distinct terms with four signs up to global reversal, and 25 choices of a doubled term and a third term with two signs. This includes five redundant cancellations from 2P − P. All other cancellations produce an original entry. With ten T and two retained endpoints there are 1,800 labelled trials, with multiplicities. Of these 124 are identically degenerate. For the other 1,676 the three branch lower bounds are all positive in 1,609 trials and two are positive in 67. The smallest middle bound is 16 and the smallest largest bound is 28. See [family.py](family.py) and [full ledger](family.log). Each record gives zero-based T, first and second addition branch, summand indices (−1 denotes zero), retained index, conjugate multiplicity, status and the three lower bounds.

At least one passing test must therefore have at least 16 branch points. Its smooth double cover is geometrically connected, of genus at least 9 by Riemann–Hurwitz. A rational square value away from the finite exceptional locus lifts to a rational point on that cover. Faltings' theorem gives finiteness on each cover and hence for the finite union. For a full septuple one required cover has genus at least 15. This does not determine the isolated rational points. Paper 125 had already proved finiteness for the original missing edge. The calculation here concerns changing an endpoint.

## Inputs and checks

* [Paper 264 v1](https://rstation.ai/problems/diophantine_septuple/papers/264/v1), supplement data/witnesses.json, cert5_corpus_127, gives [samples.tsv](samples.tsv). AS-001 is the negative of [Dujella's example, Problem 3.3](https://dujella.github.io/pdf/open2.pdf#page=11). AS-100 is the example of [paper 290 v1, §4](https://rstation.ai/problems/diophantine_septuple/papers/290/v1). The script recomputes its regular quintuple complement edges (1,4), (1,7), (3,5), (3,6). These are different from compatibility edges.
* [Paper 109 v2, data/sextuples.csv](https://rstation.ai/problems/diophantine_septuple/papers/109/v2) supplies 4,388 sextuples. The [compressed extract](sextuples.csv.xz) retains only id and entries. All 15 pairs of every input sextuple and all 21 pairs of every almost-septuple are checked.
* [Paper 232 v1, §2.2](https://rstation.ai/problems/diophantine_septuple/papers/232/v1) already used odd sums on sextuples. The code recovers its N5 abscissa 1089759500/480464127 as a positive control. Here both failed endpoints are available together. We do not claim priority for group sums or extension graphs.
* Independently generated controls are the distinct olive rows outside the 127 after sorting and simultaneous sign reversal, from nG for 4 ≤ n ≤ 13, with G = (−1,10) on the cubic of paper 125. This leaves n = 5,…,13. They test generalization outside this input file only.

## Finite search

The 127 inputs give 228,600 labelled replacement trials. Fourteen reach twenty edges, all recovering prior rows by AS-008 ↔ AS-009 and AS-035 ↔ AS-036. The nine further inputs give 16,200 trials with best score nineteen. Among the 127 starting rows, 44 have both constituent sextuples in the 4,388 catalogue and 83 have neither.

For each of the 136 rows delete the two failed endpoints and then any one further entry. This gives 678 different quadruples up to simultaneous sign. The candidate pool consists of both signs of all entries of the 4,388 sextuples and 136 rows, plus both signs of all finite nonzero three-term abscissae computed on the 136 rows. The pool has 252,612 values. For each quadruple we test every value. Modular nonsquares are discarded only when both denominators are invertible. Every survivor is tested by exact fractions. The number of common neighbors is three for 3 quadruples, four for 309, five for 358 and six for 8. The graph gives 1,047 distinct quintuples up to sign using an abscissa outside the original pool.

Among 4,979 triples of neighbors there are 2,198 with zero edges, 2,101 with one edge, 680 with two and none with three. The 680 reproduce precisely the original 136 sets, counted five times across bases. This is exhaustive for these sets of quadruples and values only. It imposes no general height exclusion.

From this directory run the first command with standard Python and the second with SageMath's Python. The finite run uses [controls.py](controls.py), [graph.py](graph.py) and [olive.py](olive.py). The symbolic run uses [family.py](family.py) and the same [parameterization](olive.py).

    python3 -B controls.py sextuples.csv.xz | cmp - controls.log
    # Activate the Python environment containing sage.all first
    python3 -B family.py | cmp - family.log

The branch lower bounds as a multiset are invariant under interchanging square-root signs. A different SageMath version may enumerate equivalent addition branches in a different order.
