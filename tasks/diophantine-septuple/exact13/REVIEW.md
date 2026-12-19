# Verification record for the sextuple V₁₃

Mikita Aharodni · 20 December 2026 · Technical record accompanying [the preprint](exact.pdf)

The claim under review is the equality $\operatorname{rank} B_{01,2}(13)(\mathbb Q(\sqrt{105},\sqrt{33}))=3$ and its consequence that the six simultaneous rational square conditions have exactly the solution $x=0$. The calculations support the written proof. This record concerns one sextuple. It does not claim a general obstruction, priority or external peer review.

## What was checked

| Question | Check and outcome |
| --- | --- |
| Could a zero radicand or repeated entry have been lost? | Exact rational arithmetic checked 15 pairs, 30 ordered exclusions for a zero radicand, and 6 nonsquares on the diagonal. |
| Does the rank implication need saturation of the anchor group? | The quotient by doubling suffices. The Kummer candidate counts were 64, 24, 12 and 8. At 103 there are two possible directions. Multiplication modulo $103^2$ gave determinants 63 and 14. Separate arithmetic over the 103-adic field confirmed them. |
| Could the rank be less than 3? | Independently of the logarithms, three reductions modulo 5 of the coefficient vectors had determinant 4. Good reduction at 41 excluded rational 5-torsion. |
| Were Selmer classes missed? | The ambient dimension of 163 uses the unit theorem and checked ideal equalities for all 16 exceptional prime ideals in the Minkowski range. Local equations have ranks 131 and 142. Both lists attain their dimension bounds. |
| Was the mixed pairing restricted correctly? | The first matrix and the stacked matrix have ranks 8 and 27. Subtracting gives 19. Applying the rank 20 of the unrestricted array would give a false extra drop. |
| Did the last sign impose a new constraint? | Both verified masks are annihilated by both arrays. The pairing on this kernel has a value of $-1$. There are 23 negative symbols among the 159 finite places, four positive real symbols and an outside Jacobi symbol of $+1$ for the choice in §9. |

## Independent calculations and limits

A separate AI-assisted reading checked the isogeny directions, pushout functions, projection of the binary quartics and the passage to the right kernel against [Fisher on higher descent](https://arxiv.org/abs/1509.03234) and [Fisher on binary quartics](https://arxiv.org/abs/2208.14977). A separate computation of the two arrays recovered all 152,640 stored bits. The final value was also recovered using a Hessian from second derivatives, an alternative expression for the multiplier in the cubic algebra and a separate calculation of the outside residue. No discrepancy affecting the conclusion was found.

The [second tangent implementation](polar.py) uses polarisation and PARI Hilbert symbols. The [local cross-check](crosscheck.py) compares 34,344 square tests and 864 signs, and rejects six altered input lists. Both are included in the **audit** replay. The 24 evaluations in the [quartic log](results/binary_forms.log) check one value under different conventions. Different implementations share mathematical input and some underlying software. The separate review scripts used in addition to the packaged replays are exploratory and are not dependencies.

[Lean 4.36.0](Ranks.lean) checks explicit products on packed binary rows, two determinant evaluations, one sign product and conditional implications. Its [axiom output](results/lean.log) uses only propext and Quot.sound. The 2-descent identifications, elliptic logarithms, local formulas, and interpretation of the Cassels–Tate value require the mathematical proof. No fully formalized proof or external referee report is claimed.

[Verification commands](README.md) · [Input data](data/) · [Expected output](results/)
