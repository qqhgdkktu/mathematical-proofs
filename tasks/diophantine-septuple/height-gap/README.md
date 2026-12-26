# A height gap for extensions of three rational Diophantine sextuples

**Mikita Aharodni · 26 December 2026 · Research note for technical review**

Can a seventh nonzero rational number extend S0836, S1007 or S3237? The proof gives an explicit lower bound on the number of decimal digits of its reduced numerator. Existence above these bounds remains open. The argument allows either sign and square zero.

[Paper, 11 pages](height-gap.pdf) · [LaTeX](height-gap.tex) · [Check script](verify.sh) · [Exact integers](checks/gap.log) · [По-русски](#по-русски)

| Row in [the sample of Paper 253](https://rstation.ai/problems/diophantine_septuple/papers/253/v1) | Five factors used | Primes forced in the numerator | Strict lower bound on decimal digits |
| --- | --- | ---: | ---: |
| S0836 | 12356 | 105 | $10^{111}$ |
| S1007 | 12456 | 108 | $10^{98}$ |
| S3237 | 12356 | 126 | $10^{149}$ |

For a common solution $x=n/d$ in lowest terms, each $1+t_i x$ is a rational square. A single rank-two Jacobian suffices in each row. Local projections and logarithms identify a common sign across primes. Dividing the difference from a known class leaves a point which reduces to the origin at several primes. The Kummer coordinates give a lower bound for its canonical height. The large multiplier then enters quadratically.

The [appendix](supplements/fourier.md) applies to any fixed sextuple. If the rational height of the seventh entry is at least $(128T^6)^{4460}$, where $T$ is the maximum of 2 and the six entry heights, at least 249 distinct primes divide the seven reduced numerators of $x$ and $x-t_i$ taken together. With an old pair of product $-1$ the count is 217. No unconditional upper bound on this prime support is known from the argument.

## Reproduction

The core check is offline. Use Python 3.13 with cypari2 and NumPy. The recorded run used Python 3.13.18, PARI 2.17.4, cypari2 2.2.9 and NumPy 2.5.5. Run from this directory, with assertions enabled.

```sh
shasum -a 256 -c SHA256SUMS
PYTHON=python3 sh verify.sh
```

1. [Rank and order checks](code/others/verify.py) reconstruct the split two-descent upper bounds and count 1,018 Jacobian orders by finite-field arithmetic. Input comes from the earlier [paired-height study](https://mikitaaharodni.com/papers/diophantine-septuple/2026-12-22/paired-heights.html). Its relevant routines and the six entries of every row are supplied in [base](code/base/).
2. [Projection replay](code/others/audit.py) checks 27,892 residue images, 121 first-order logarithmic matrices and the exclusion steps. [Generation instructions](code/others/README.md) distinguish discovery from verification. The replay shares the group arithmetic of the original calculation.
3. [Sign components and division](code/gap.py) and [Kummer identities](code/theta.py) apply the actual integer comparisons in Sections 4–6. The ten identities per curve use the three supplied specializations of the duplication quartics. To check the specializations against [Flynn's formula files](https://people.maths.ox.ac.uk/flynn/genus2/kummer/), put `duplication` and `biquadratic.forms` in a separate directory as `flynn.duplication` and `flynn.biquadratic.forms`. Set `FLYNN` to its absolute path and rerun the command. The [parser](code/base/from_flynn.py) checks both source hashes.
4. [Appendix tests](supplements/fourier.py) check thresholds, signs and examples of the divisor construction. The general argument uses Riemann–Roch in the written proof.

Expected results are stored in [checks](checks/). A successful run reports orders, audit, gap and fourier passed, then the three digit bounds. To rebuild the PDF, run `tectonic height-gap.tex`.

## Separate experiments

- The [finite graph search](supplements/search/README.md) reuses the data of papers 109 and 236. It produced 2,824 sextuples outside the starting 4,388, up to simultaneous negation, and recovered the same 44 sets with 20 of the 21 square conditions. It also produced 17 irregular quintuples outside the specified comparison lists. The scripts use gmpy2 2.3.2 and separate external tables. No seventh entry was found.
- [Quadratic points](code/quadratics/) were sought by sieving irreducible primitive polynomials $A X^2+B X+C$ with $0<A\le1300$ and $|B|,|C|\le1300$. In each of two coordinates per curve the binary sextic must take square values at the roots. At a prime of nonzero discriminant the split test uses both roots, including infinity, and the inert test uses the norm. Repeated roots are retained. The final square test is exact in the quadratic field. The [eight boxes](checks/quadratics.log) contained no such points. This does not decide the rank. Run the following in a scratch copy.

```sh
export S="$PWD/code/base"
cd code/quadratics
c++ -O3 -std=c++17 quad.cpp -o quad
python3 -B scanquad.py 1300
```

AI tools assisted with mathematical development, computation and exposition. Independent AI-assisted recomputations checked the components and the thirty polynomial identities. There is no external peer review or Lean formalization of this note.

## По-русски

Для трёх указанных шестёрок выведена необходимая нижняя граница на число цифр числителя седьмой дроби при любом знаменателе. В приложении дано общее условие о простых делителях семи числителей. Ни одна из этих оценок сама по себе не доказывает невозможность семёрки.
