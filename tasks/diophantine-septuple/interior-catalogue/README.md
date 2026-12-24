# Nondegeneracy of interior pairs over a catalogue of 4,388 sextuples

**Mikita Aharodni · 24 December 2026 · Computational corollary**

Suppose that one of the 4,388 sextuples in [kiro_dioph7, paper 109, version 2](https://rstation.ai/problems/diophantine_septuple/papers/109/v2) extends to a rational Diophantine septuple. **Every interior marking of the resulting septuple gives a curve of genus five with a rational point.** This includes every rational choice of halves in (6) of [Interior pairs in rational Diophantine septuples](https://rstation.ai/problems/diophantine_septuple/papers/256/v1), with the positive ordinates fixed as in (2). The possible seventh entry has no height restriction.

The statement concerns these particular rows. It does not exclude an extension of any of them or resolve the [septuple question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). Several markings may yield isomorphic curves.

| Smaller number of entries of one sign in the septuple | Lower bound from the order test alone | Interior markings, all of genus five under the catalogue hypothesis |
|---:|---:|---:|
| 0 | 105 | 126 |
| 1 | 68 | 81 |
| 2 | 53 | 66 |
| 3 | 56 | 63 |

In particular the lower bound rises from 53 to 63 for extensions of these rows. The last column counts exactly the interior markings. It makes no claim about the other markings.

## Proof

Equation numbers refer to the [six-page paper](../interior-pairs/interior-pairs.pdf). Write the putative septuple as $S\cup\{z\}$, with $S$ a row of six distinct nonzero rationals and $z$ a new nonzero rational. All 21 pair products plus one must be rational squares, possibly zero. Choose a triple $T=\{a,b,c\}$ and two entries $x<y$ outside it. Denote the other two by $d,e$. Write $r_1<r_2<r_3<r_4$ for the four cuts in $T\cup\{0\}$. The pair is interior if $r_1<x<y<r_4$.

The open gaps have the following signs for $H_T(v)=v(v-a)(v-b)(v-c)$.

```text
gap           0       1       2       3       4
line       ------r1------r2------r3------r4------
sign          +       -       +       -       +
```

By Lemmas 2 and 3 and the genus computation in §3, the only possible drop from genus five to genus three comes from a common projective root of $G_d,G_e$. The forms are nonproportional and separable, hence the common root would be unique and rational. At that root (10) gives $W>0$ and $k^2U=deW$ with $k=abc$. Thus $U\ne0$ and $de>0$. By (9), both $H_T(d)$ and $H_T(e)$ must be squares since $f(n)$ is a nonzero square. Finally, for every $r\in T$ the form $G_r$ is the square of a rational linear form. Hence

$$
\frac{G_r}{k^2U}=(1-r/d)(1-r/e)
$$

must also be a rational square. These necessary conditions hold for every choice of halves.

### Both unused entries in the row

There are 65,820 choices of a row and an unordered pair within it. Of these, 43,704 pairs have the same sign. For 43,693 of them no other entry of that row satisfies the displayed square test for $r$. For the remaining 11 exactly one entry satisfies it. At least two of the three members of $T$ belong to the row, so a common root is impossible. This covers $z$ in the triple and $z$ in the marked pair.

### One unused entry outside the row

Relabel so that $e=z$. The triple, $d$, and the pair $x,y$ now all belong to $S$. There are $4388\binom{6}{3}3=263280$ choices of row, unordered triple and distinguished entry $d$. Of these, 106,782 have an interior pair. Only 11 of all the choices have $H_T(d)$ square. Exactly two satisfy both tests. They belong to rows S1832 and S2614. In increasing order, with indices starting at one, both use $T$ at positions 1, 3, 5, $d$ at position 6 and the pair at positions 2, 4.

For each of these two cases take $D=P_x-P_y$ and $L=X(D)>1$. In (14) take the three square roots of $L+ab,L+ac,L+bc$ with all signs positive or with exactly two signs reversed. This gives the four abscissae $n$ of halves of $D$. For each of them the leading coefficient $(k+nd)^2$ of $G_d$ is nonzero, and its two roots are rational and distinct. At each root the only possible other entry is $e=k^2U/(dW)$ by (10). The eight evaluations in each row give two values, each four times.

| Row | First candidate | Second candidate |
|---|---:|---:|
| S1832 | 180732915/126354503512 | 13787232327/23660416760 |
| S2614 | 175886038575/564760177928 | 48912175/29800712 |

For each candidate, $1+re$ fails to be a rational square for **each** of the six entries $r$ in its row. Thus none can be the seventh entry in a degenerate marking. The two cases exhaust the positions of $z$, proving the corollary.

## Independent calculation

[Python](check.py) uses fractions and the quadratic formula. The [SageMath calculation](independent.py) clears the denominators of each row by a common positive multiplier. It tests the integer product $de(d-r)(e-r)$ on the scaled entries and computes $H_T(d)$ on that same scale. The corresponding change in either product is a fourth power.

SageMath obtains the candidates by the group law. Take a point $Q_d$ above $-k/d$, whose squared ordinate is $k^2H_T(d)/d^4$. At a common root $w$ in either exceptional case, choose $M'$ above $w$ over the algebraic closure. Since $U\ne0$, the sum and product identities from (7) show that the abscissae of $M'+N$ and $M'-N$ are $-k/d$ and $-k/e$ in some order. Their difference as points is $2N=D$. Allowing either sign for $Q_d$ therefore gives

$$
e=-k/X(Q_d\pm D).
$$

Both abscissae are finite and nonzero in the two cases. This recovers the same four fractions without enumerating halves or solving the quadratics.

## Reproduction and scope

Extract `data/sextuples.csv` from the [version 2 supplement to paper 109](https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement). The external input is not bundled. Both programs require its SHA-256 to be `d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496`.

With Python 3.10 or later and assertions enabled, run the following in this directory. The last command takes the absolute path to the Python interpreter of SageMath 10.10. For installations with a separate GAP executable, activate the SageMath environment first.

```sh
shasum -a 256 -c SHA256SUMS
sh verify.sh /path/to/data/sextuples.csv
SAGE_PYTHON=/path/to/sage/bin/python3 sh verify.sh /path/to/data/sextuples.csv
```

The verifier compares the output with [the fraction calculation](check.log) and, when selected, [the group calculation](independent.log). The first calculation also checks the 15 square conditions in every row. The second counts the same-sign pairs, square-test hits, interior cases and exceptions independently.

This computation was carried out after the submission of paper 256 v1. It is separate from the [original supplement](../interior-pairs/) and its automated review. AI tools assisted with the proof, code and independent audit. The corollary has no Lean formalization or external peer review.

## По-русски

Если одну из этих 4 388 шестёрок можно дополнить до семёрки, то для каждого внутреннего выбора тройки и пары получается кривая рода 5 с рациональной точкой. Таких выборов не менее 63. Ограничений на высоту седьмого числа нет. Проверка исключает падение рода до 3 для этих выборов. Вопрос о существовании седьмого числа остаётся открытым.
