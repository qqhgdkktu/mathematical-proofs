# A finite local certificate for the extension graph

This audit uses the [678 quadruples and 252,612 signed values](../graph/graph.md) from the neighboring run. A candidate consists of a given quadruple and three distinct values outside it from the pool. All numbers are rational and nonzero. We count each choice of quadruple separately. The underlying data come from [paper 109 v2](https://rstation.ai/problems/diophantine_septuple/papers/109/v2), [paper 264 v1](https://rstation.ai/problems/diophantine_septuple/papers/264/v1) and the [Croatian olive](https://rstation.ai/problems/diophantine_septuple/papers/125/v2), with signed sums as in the neighboring note. No height range is exhausted.

## Exact cutoff within this pool

**83 is the smallest prime cutoff when testing the real place and every prime up to that cutoff.** With only the finite places the smallest cutoff is 89. These are thresholds for consecutive prime lists on this specific input. No minimality is asserted for arbitrary subsets of primes.

| Last prime tested along with the real place | Remaining choices of quadruple and triple |
|---|---:|
| 67 | 150 |
| 71 | 22 |
| 73 | 17 |
| 79 | 3 |
| 83 | 0 |

To prove minimality, rerun with preliminary masks only through 67, check every remaining necessary condition through 67 and at infinity, then include the later finite places in order. An [explicit survivor through 79](boundary.tsv) has exactly one failed pair at 83, its entries 3 and 6. Starting with masks through 83 and testing the smaller primes on just those survivors would misleadingly suggest that 71 suffices.

## A trap in the residue tests

For a radicand r = 1 + xy = a/b in reduced form, test the integer ab. Multiplying r by b² preserves its square class. Zero passes. For nonzero ab the p-adic valuation must be even. After stripping it, the unit must be a quadratic residue modulo an odd p, or 1 modulo 8 at p = 2. At the real place r must be nonnegative. For cheap preliminary masks, skip the test at a prime dividing either input denominator and accept zero residues for further checking.

The original 18 masks at primes from 13 to 83 leave 4,630 candidate incidences, including 20 with an entry already in the quadruple. Accounting for only these masks and distinctness, 53,048 candidate triples remain. Among them 37,032 have all 21 radicands nonnegative. All of these fail some finite local test through 83.

**Without checking signs**, exactly one [row](witness.tsv) passes all 21 square conditions over every ℚₚ for p ≤ 83. Its entries 5 and 6 both give negative radicands with entry 7. The positive radicand of 2 and 7 reduces to 14, a nonsquare modulo 89. Exactly seven of its 21 radicands fail over ℚ. This row provides a small regression test for treating local success as success over ℚ.

On the exact graph, counting common neighbors separately for each anchor gives 3,083 incidences. Among triples of exact common neighbors, 680 have two of the three internal edges. They represent 136 known 20/21 sets. Rejecting denominator poles at 13 instead of carrying the case forward loses 305 of those 680 triples. Rejecting zero residues of radicands with invertible input denominators at 13 loses 225. The two losses come from separate experiments and may overlap.

## What transfers from the algorithmic literature

[Impagliazzo and Paturi](https://cseweb.ucsd.edu/~paturi/myPapers/pubs/ImpagliazzoPaturi_2013_ipec.pdf#page=3) describe ETH by a positive exponential rate for 3-SAT and SETH by the limiting fixed-width rate 1. [Impagliazzo, Paturi and Zane](https://cseweb.ucsd.edu/~paturi/myPapers/pubs/ImpagliazzoPaturiZane_2001_jcss.pdf) sparsify bounded-width formulas while preserving their solution union. [Lokshtanov, Saurabh and Xue](https://doi.org/10.1137/1.9781611978964.22) give a measure-and-conquer proof. Our masks use a different argument. Each discarded case has a local obstruction and every exceptional residue stays in the pool until tested properly.

[Lokshtanov’s December 2026 exposition](https://sites.cs.ucsb.edu/~daniello/papers/ETH_Algorithm_Notes.pdf#page=2), §§2–3, computes a sum of products with bounded arity and occurrence and recovers a polynomial from local expansions. For our graph we can directly test a simpler polynomial. Let H(t) sum the product of 1 + (t−1)Aᵢⱼ over the three pairs in each triple of neighbors, where A is the adjacency matrix. In a graph of n neighbors and m edges,

    H(1+z) = binom(n,3) + m(n−2)z + Σᵢ binom(deg i,2) z² + τ z³.

Here τ counts triangles by summing common-neighbor counts over edges and dividing by three. Summing over the 678 anchors and expanding at zero gives 2198 + 2101t + 680t² + 0t³. Direct enumeration independently produces the same coefficients for every anchor and each deliberately broken mask. The lower moments alone cannot decide whether τ vanishes. No acceleration or asymptotic SAT reduction is claimed.

The [released research prompt](https://ethdiscussion.blog/2026/11/12/openai-prompt-that-led-to-the-eth-refutation/) requires coverage beyond the special class used in a proof. [Impagliazzo, Paturi and Williams](https://ethdiscussion.blog/2026/10/26/eth-refutation-examination-and-discussion/) distinguish organizing scrutiny from certifying it. [Kundu et al.](https://arxiv.org/abs/2612.03668) illustrate why the parameters of an encoding matter. The present certificate is unconditional for this finite pool. It supplies no bound on arbitrary rational coordinates.


## Reproduction

Run in this directory with standard Python. The [short check](witness.py) independently verifies the two stored rows using numerator and denominator valuations separately. The [full run](check.py) also needs the adjacent graph directory. It recomputes the signed pool, the local cutoffs and the polynomial counts, then compares the two witnesses with the saved fractions.

    python3 -B witness.py | cmp - witness.log
    python3 -B check.py | cmp - check.log
