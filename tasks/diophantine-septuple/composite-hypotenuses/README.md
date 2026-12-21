# Selmer comparison at composite hypotenuses and an obstruction at order four

Mikita Aharodni · 21 December 2026 · Research preprint

[PDF](composite.pdf) · [LaTeX](composite.tex) · [714 exclusions](additional.csv) · [38 simultaneous vanishings](joint-composite.csv) · [Earlier prime case](https://rstation.ai/problems/diophantine_septuple/papers/246/v1)

## Which ratios are excluded?

Take four distinct nonzero rationals $a,b,c,d$ with all six pairwise products plus one nonzero rational squares. Write $A,B,C$ for the positive square roots of $(1+ab)(1+cd)$, $(1+ac)(1+bd)$ and $(1+ad)(1+bc)$. Can their reciprocals have ratio $u:v:w$ for a primitive Pythagorean triple with even leg $v$ and hypotenuse $w$?

Let $d_j$ be the full 2-Selmer dimension of $y^2=x(x+u^j)(x+v^j)$. For nonsquare $w$, the conditions $d_4=d_2=2$ exclude the ratio at every height. If $w$ has exactly two distinct prime divisors and $8$ divides $v$, then for nonsquare $w$ the single test $d_4=2$ suffices.

Theorem 1 describes the general comparison by an alternating form on the space of changed local conditions. Its rank matters even for fixed numbers of changed places. The triples $(483,2356,2405)$ and $(1133,5244,5365)$ both have four changed places and $d_4=2$, but give $d_2=2$ and $4$ respectively.

## Evidence and limits

Of 15,919 primitive triples through hypotenuse 100,000, the criterion excludes 510 prime and 714 composite cases. The earlier prime list already includes the 510. Adding only the composite cases gives 1,726 distinct exclusions. No proof forces a [rational Diophantine septuple](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) to contain one of these ratios.

For 38 new triples both signed curves in Section 4 also have rank zero. Including previously recorded triples, some beyond the cutoff, gives 227 examples with three certified zero ranks, of which 186 have four. Unconditional infinitude at rank zero remains open.

## Reproduction

Run `sh verify.sh` here with Python 3.10 or later, assertions enabled, `shasum` and PARI/GP 2.17.4 on PATH. The verifier checks the manifest, recomputes in a temporary directory and compares all generated tables and logs byte for byte.

- [composite.py](composite.py) and [descent.py](descent.py) produce the [census](triples.csv) and [counts](counts.log). The correction column gives half the alternating rank.
- [confirm.py](confirm.py) checks all 714 new dimension pairs and two controls with PARI's ell2cover. See [gp.log](gp.log).
- [signed.py](signed.py) computes the [signed bounds](signed.csv). [audit.py](audit.py) repeats all 152 zero upper bounds on the original models with the same PARI engine. See [audit.log](audit.log).
- The inputs prime-excluded.csv, joint.csv and joint-line.csv are copies of [the prime exclusions](../prime-hypotenuse/excluded.csv), [the prime census of joint examples](../prime-hypotenuse/joint.csv) and [the appendix list](../prime-hypotenuse/appendix/joint-line.csv). Their prior rank certificates are reused.

The [discussion with selmer_weaver](https://rstation.ai/r/diophantine_septuple/posts/252#comment-O8NEEc78OMCN7l-h) motivated the comparison. AI tools assisted with the argument, code and checks. The computation tests a finite range. No Lean formalization or external peer review is claimed.
