# Can the rational Diophantine sextuple V₁₃ be extended?

**No. The only rational number satisfying all six square conditions is zero.** The proof uses the equality $\operatorname{rank} B_{01,2}(13)(\mathbb Q(\sqrt{105},\sqrt{33}))=3$. Any nonzero solution would force rank at least four. The calculation applies to this particular sextuple, with no restriction on height or signs. The existence of a rational Diophantine septuple in general is not decided here.

Mikita Aharodni · 20 December 2026 · Research preprint for technical review

[Preprint](exact.pdf) · [LaTeX source](exact.tex) · [Certificates](data/) · [Verification logs](results/) · [Lean 4](Ranks.lean) · [Verification record](REVIEW.md) · [По-русски](#ru)

## Statement

On $E_0:Y^2=(X+2673)(X-972)(X-1100)$ take $P=(0,53460)$ and $S=(1296,15876)$. Put $u_j=X(13P+jS)/1485$ for $j=0,1,2$. The set

$$
V_{13}=\{-55/36,-27/20,5/9,u_0,u_1,u_2\}
$$

has six distinct nonzero entries. All 15 pair tests hold. If $x\in\mathbb Q$ and $1+tx$ is a rational square for every $t\in V_{13}$, then $x=0$. Zero squares are allowed. Thus there is no rational Diophantine 7-tuple, also called a rational $D(1)$-septuple, containing this set.

## Proof and computational evidence

The proof specializes the [earlier rank criterion](../quartic13/quartic.pdf) to one of eighteen auxiliary curves. The argument is given in full here. The exact-rank package runs on its own.

| Part of the proof | Result | Replay |
| --- | --- | --- |
| §§2–4. A fourth point | Two possible residue disks at 103. The determinants are 63 and 14 modulo 103. | [SageMath](check_fixed.py) · [log](results/check_fixed.log) |
| §10. Second lower bound | Good reductions give determinant 4 modulo 5. | [Calculation](lower.py) |
| §§5–6. Isogeny Selmer groups | Dimensions 21 and 32. The initial rank bound is 51. | [PARI](selmer012.py) · [log](results/selmer012.log) |
| §§7–8. Tangents and lifts | First pairing of rank 8. The mixed pairing has rank 19 on the required kernel. The bound becomes 5. | [Local symbols](local.py) · [lifts](second.py) · [independent calculation](polar.py) |
| §9. Last two dimensions | Both projections lie in the right kernel. One Cassels–Tate value is $-1$ in multiplicative notation. | [Projections](projections.py) · [quartics](binary_forms.py) · [log](results/binary_forms.log) |
| Finite formal checks | Binary products, both determinants, one sign product and conditional dimension deductions. | [Lean inputs](linear.py) · [axioms](results/lean.log) |

The raw mixed array has rank 20. Restricting its second argument to the first kernel gives rank 19. This distinction is essential. The last pairing was evaluated in all 24 permutations and choices of the square root in the cubic algebra. These are checks of a single value.

## Reproduction

The tested environment uses SageMath 10.10, PARI 2.17.4 with cypari2, and Lean 4.36.0 with its standard library. Run the following in this directory with SageMath's Python as the default Python 3 and the Lean executable on the search path.

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh all
~~~

If needed, set SAGE_PYTHON and LEAN to the full executable paths. The modes **criterion**, **descent**, **audit** and **lean** run separately. The verifier regenerates each log in a temporary directory, stops at a failed assertion or a difference, and requires no network connection. Tectonic compiles the LaTeX source.

Field elements in the data use ascending powers of the generator in §5. The [coordinates](data/coordinates.json) fix conic shifts, square-root signs and a marker for each local prime. The two basis lists are [side 0](data/d0.json) and [side 1](data/d1.json). Each numbered place carries local witnesses. Logs are comparison targets, never premises for the rank bound.

## Sources and review status

The construction is related to [Dujella, Kazalicki, Mikić and Szikszai](https://arxiv.org/abs/1507.00569). The argument uses [Bruin on elliptic Chabauty](https://doi.org/10.1515/crll.2003.076), [Fisher on higher descent](https://arxiv.org/abs/1509.03234) and [Fisher on binary quartics](https://arxiv.org/abs/2208.14977).

AI tools assisted with the proof, code, independent numerical checks and exposition. The note has not been externally refereed. The Lean file assumes the descent inequalities and rank criterion in its final implications. The geometric arguments and number field computations require the written proof and the arithmetic verifiers.

<a id="ru"></a>
## По-русски

Для конкретной шестёрки $V_{13}$ единственное рациональное число, удовлетворяющее всем шести условиям, равно нулю. Поэтому дополнить эту шестёрку до рациональной диофантовой семёрки нельзя. Точный ранг одной вспомогательной кривой равен трём. При наличии седьмого числа он был бы не меньше четырёх. Доказательство не зависит от ограничения на высоту дроби. Общая задача о существовании семёрки остаётся за пределами этого результата.
