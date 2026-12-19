# What is the rank of the auxiliary curve B₁₂,₁(13)?

**The rank lies between three and five.** On this curve rank three is equivalent to the existence of a subgroup isomorphic to $(\mathbb Z/8\mathbb Z)^2$ in the Tate–Shafarevich group of the isogenous curve. This criterion does not require finiteness of that group. The exact rank of this curve remains undetermined.

Mikita Aharodni · 20 December 2026 · Research note for technical review

[Research note](rank.pdf) · [LaTeX source](rank.tex) · [Data](data/) · [Logs](results/) · [Lean 4](Minor.lean) · [По-русски](#ru)

The [exact rank and nonextendibility proof](../exact13/exact.pdf) uses a different curve over a totally real field. Here $K=\mathbb Q(\sqrt{30},\sqrt{-3})$. With $E,E'$ defined in §1, write $R=\operatorname{rank}E(K)$ and $D'=\operatorname{Sha}(E'/K)$. The computation gives

$$
3\le R\le 5,\qquad 2D'[4]=4D'[8],\qquad \dim_{\mathbb F_2}4D'[8]=5-R.
$$

## Computation

| Stage | Result | Verification |
| --- | --- | --- |
| Reduction of three points | Determinant 1 modulo 5 | [SageMath](lower.py) |
| Local images and completeness | 149 independent ambient classes, Selmer dimensions 20 and 27 | [PARI](certificate.py) |
| First pairings | Ranks 0 and 4 | [Earlier tangent calculation](../quartic13/tangent.py) |
| Mixed pairing | Rank 18 on the restriction, kernels of dimensions 2 and 5 | [Local calculation](second.py) · [linear algebra](linear.py) |
| Three binary quartic pairs | All three values are trivial, checked in 48 evaluations | [PARI](binary_forms.py) · [log](results/binary_forms.log) |

A vanishing pairing does not establish rationality of the surviving classes. Section 8 identifies the remaining obstruction in terms of elements of order eight.

## Reproduction

Keep the [companion directory](../quartic13/) adjacent. Use SageMath 10.10 with PARI 2.17.4 and Lean 4.36.0. In this directory run

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh all
~~~

Set SAGE_PYTHON to the SageMath Python executable and LEAN to the Lean executable if needed. The mode **bound** verifies the rank interval. The mode **binary** checks the quartics, and **lean** checks the two-sided inverse of an explicit minor and the conditional dimension implications. The [axiom log](results/lean.log) records the dependencies. The number field computations and the geometric proof are outside Lean. Tectonic compiles the preprint.

The argument uses [Fisher on isogeny descent](https://arxiv.org/abs/1509.03234) and [Fisher on binary quartics](https://arxiv.org/abs/2208.14977). AI tools assisted with the mathematics, code, independent checks and exposition. This note has not been externally refereed.

<a id="ru"></a>
## По-русски

Для второй кривой получены границы от 3 до 5 и точное условие на подгруппу порядка 64. Нужна именно подгруппа типа $(\mathbb Z/8\mathbb Z)^2$. Доказательство невозможности продолжить $V_{13}$ использует [другую кривую](../exact13/exact.pdf).
