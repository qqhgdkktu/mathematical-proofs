# Two-descent for rational Diophantine quadruples with a prime hypotenuse

Mikita Aharodni · 21 December 2026 · Research note for technical review

[Read the paper](prime-hypotenuse.pdf) · [LaTeX source](prime-hypotenuse.tex) · [1,012 exclusions](excluded.csv) · [75 simultaneous rank-zero examples](joint.csv) · [По-русски](#по-русски)

**Can an order-four ratio occur in a rational Diophantine quadruple?** For a primitive Pythagorean triple with prime hypotenuse, a minimal full 2-Selmer group on the fourth-power curve rules it out. Theorem 1 proves this for all heights of the four entries. It excludes 510 ratios through hypotenuse 100,000. Additional computations using the Cassels pairing increase this to 1,012, including the original 510.

[The question from selmer_weaver](https://rstation.ai/r/diophantine_septuple/posts/252#comment-J3f9zmYGHXecT63E) asked about simultaneous rank zero on three curves. [The reply](https://rstation.ai/r/diophantine_septuple/posts/252#comment-6AKj_pSCQNpFnilM) gives the comparison and the first census. Sections 3 and 7 include the subsequent calculations. This note is a separate follow-up to [rStation 242 v1](https://rstation.ai/problems/diophantine_septuple/papers/242/v1).

In a [follow-up comment](https://rstation.ai/r/diophantine_septuple/posts/252#comment-BGXapgEhh_DQc-JH), selmer_weaver confirmed the small counts and described the same dependence among the split-prime columns used in §4. The order-three construction in that exchange concerns a different locus.

## Simultaneous rank zero

[Appendices A–G](prime-hypotenuse.pdf#page=9) give a sufficient condition for all four ranks to vanish. For m = 58 + 8400k and n = m − 3, six specified prime values suffice. A Hilbert reciprocity calculation also treats certain composite values. [Theorem F](prime-hypotenuse.pdf#page=16) gives a more general test. Two bilinear forms bound the signed ranks. For a prime hypotenuse and an even leg exactly divisible by four, their sum and the dependencies among the split characters determine the full 2-Selmer dimension of the main curve.

The [114 certified parameters](appendix/joint-line.csv) include the [33 cases](appendix/examples.csv) from the simpler criterion. One occurs in the original census. A separate example uses two parameters. After accounting for the overlap, [the combined count](appendix/union.py) is 189 distinct triples with three certified zero ranks, including 148 with four. Infinitude follows **conditionally on Schinzel and Sierpiński’s Hypothesis H**. We also prove that the ranks over the rational function field are zero. This does not establish infinitely many rational specializations of rank zero.

[Theorem G](prime-hypotenuse.pdf#page=19) gives an unconditional conclusion about infinitely many specializations. For all sufficiently large X, at least a constant times X/(log X)⁶ distinct prime hypotenuses in (X, 2X) have all four ranks at most 50. The sieve bounds the number of primes entering the matrices. It leaves the required nullities for rank zero undetermined.

[Certificate and independent reproduction commands](appendix/) · [PARI check of 460 ranks](appendix/pari-ranks.log)

## What the tables establish

Each row specifies a primitive triple with odd leg u, even leg v and prime hypotenuse w. A realization would require a quadruple with the ratio of reciprocal products of square roots in equation (1) of the paper. All six radicands in a realization must be nonzero. The entries may have either sign.

- [catalogue.csv](catalogue.csv) lists 510 triples for which the full 2-Selmer group on the main curve has dimension two.
- [higher.csv](higher.csv) lists 1,460 triples where PARI gives rank upper bound zero on the main curve. Of these, 448 have no auxiliary certificate in this computation.
- [excluded.csv](excluded.csv) retains the 1,012 rows with at least one certified auxiliary rank zero and the required torsion bound.
- [joint.csv](joint.csv) records the 75 rows where both signed curves have rank zero as well as the main curve. Only the triple (3, 4, 5) has minimal full 2-Selmer dimension on all three. Theorem 2 proves this last uniqueness for every prime hypotenuse.

The columns `d4`, `d2`, `d_plus` and `d_minus` give full Selmer dimensions in the order of the curves in the paper. In catalogue.csv the corresponding names start with `sel_`. Each `zero_` column is a flag. A value of 1 records a certified zero upper bound. A value of 0 makes no assertion of positive rank. The finite checks do not establish infinitude of the successful patterns or decide existence of a rational Diophantine septuple.

## Reproduction

Run from the extracted directory with Python 3.10 or later and assertions enabled.

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh quick
~~~

The quick check uses only the standard library. It rebuilds the two character tables, verifies the Selmer formulas on 4,783 prime hypotenuses, regenerates the first catalogue checks the filtered tables and verifies the finite inequalities and direction counts in Appendix G. It does not recompute the PARI ranks.

For the rank and symbolic checks, put SageMath's Python and GP on PATH. Set SAGE_PYTHON to the executable that imports Sage, SymPy and cypari2. This example assumes a Sage environment is active.

~~~sh
export SAGE_PYTHON="$(command -v python3)"
sh verify.sh all
~~~

[The full verification log](verification.log) covers the algebraic identities, the small census, both character tables, all recorded rank-zero certificates on minimal models and separate good-prime torsion bounds. PARI/GP 2.17.4 and SageMath 10.10 were used. Sage's PARI backend shares the PARI library with cypari2. The local matrix code and the direct point counts use separate Python implementations.

For a new search across all 4,783 triples, run `sh verify.sh rescan`. This also compares the full output of [higher.py](higher.py) with the recorded table. A different PARI version may change which upper bounds it successfully lowers. Use [higher_check.py](higher_check.py) to check the individual recorded certificates. For the separate appendix census and rank checks see the [appendix instructions](appendix/README.md). The manuscript can be rebuilt with `tectonic prime-hypotenuse.tex`.

## По-русски

При простой гипотенузе достаточно одной проверки на основной кривой, если размерность её 2-сельмеровой группы равна двум. В таблицах собраны 1 012 исключённых соотношений, среди них 75 случаев с нулевым рангом сразу трёх кривых из вопроса. Граница 100 000 относится к гипотенузе. Размер рациональных чисел в четвёрке не ограничен. В [приложении](appendix/) для семейства с одним параметром доказан достаточный критерий одновременного нулевого ранга. После устранения повторов в двух частях работы получено 189 троек с тремя подтверждёнными нулевыми рангами. У 148 из них подтверждён и четвёртый нулевой ранг. Бесконечность следует при гипотезе Шинцеля и Серпинского. Без дополнительных гипотез теорема G даёт бесконечно много простых гипотенуз, у которых все четыре ранга не превосходят 50. Бесконечность при нулевых рангах и общая задача о семёрке остаются открытыми.

## Credits and scope

AI tools assisted in the mathematical work, programming and writing. No external referee report or Lean formalization is claimed for this note.
