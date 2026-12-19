# How far does the rank method extend for rational Diophantine septuples?

**Partial results.** For a fixed elliptic orbit the eighteen known rank tests reduce to nine isogeny classes. At every admissible specialization those nine classes remain distinct. For general sextuples we give an exact criterion for placing several known values on the same auxiliary curve. No rational septuple is constructed here, and nonexistence remains open.

Mikita Aharodni · 20 December 2026 · Research notes for technical review

[Four notes](#four-notes) · [Verification](#verification) · [По-русски](#ru)

The [FrontierMath problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) asks whether seven distinct nonzero rationals can satisfy all 21 pair conditions. For every pair of different indices we require

$$
1+a_i a_j=q_{ij}^2,\qquad q_{ij}\in\mathbb Q,\qquad 1\le i<j\le7 .
$$

Either sign is allowed and a square can be zero. The related open question appears as [Problem 3.2 in Dujella's list](https://dujella.github.io/pdf/open2.pdf). One example would settle existence. Excluding an entire family would still leave other sextuples to consider.

## Four notes

| Question and written result | Paper and source | Computational evidence |
| --- | --- | --- |
| Can further isogenies identify the nine rank tests? The answer is negative at every odd index of absolute value at least three. | [Nine isogeny classes](separation.pdf), [source](separation.tex), [§8](v17/bounds.tex) | [Local certificates](results/separation.log), [SageMath](results/independent.log), [division polynomials](results/division_check.log), [all 18 bounds at 17](results/descent.log) |
| Which of the nine descent bounds are odd? There are 22 patterns of least even period 240. | [Parity of nine Selmer bounds](parity/nine.pdf), [source](parity/nine.tex) | [354 disks](results/nine.log), [alternative check](results/nine_audit.log), [216 curves](results/nine_tate.log) |
| When can known marks use one twist? Fourteen independent sign-invariant classes suffice. Seven triples generate these coordinates. | [Invariant two-torsion and twists](cycles/cycles.pdf), [source](cycles/cycles.tex), [local bound](cycles/jets.tex), [census](cycles/sample.tex) | [S0395](results/verify_cycles.log), [35,598 series tests](results/verify_jets.log), [derived index](cycles/matches.json), [full counts](results/census_full.log) |
| Can changing one end of the defective pair in the Croatian olive family preserve at least 20 squares? For the stated regular replacements only finitely many parameters can work, and a necessary congruence excludes a long interval. | [Regular replacements](olive/olive.pdf), [source](olive/olive.tex) | [192 branches](results/replacements.log), [independent sieve](results/olive_audit.log) |

### The elliptic orbit and index 17

Take the curve, two points and coordinates

$$
E_0:\ Y^2=(X+2673)(X-972)(X-1100),\quad P=(0,53460),\quad S=(1296,15876),\quad u_k=X(hP+kS)/1485 .
$$

The sextuple consists of −55/36, −27/20, 5/9 and the three values of u for k = 0, 1, 2. A seventh rational entry would force each of the nine ranks to reach at least four, by the [previous rank criterion](../orbit-rank/orbit.pdf). Proving a single rank of three suffices to exclude an index. See the [earlier exact result at 13](../exact13/exact.pdf) and the [separate genus-two argument at 15](../three-quotients/quotients.pdf).

For each fixed index the nine Weil restrictions are simple over the rationals. No two share a geometric elliptic factor. The least degree of an isogeny over the rationals between complementary fourfolds is 256. These results rule out further identifications by homomorphisms. Correlations between rank jumps remain possible.

The nine parities describe descent bounds. They need no finiteness assumption on the Tate–Shafarevich group. An extension forces an odd bound to be at least five and an even bound to be at least four. Thus for the nine representatives the sum of these bounds must be at least 36 plus the number of odd entries. At 17 the vector is 110, 110, 010 in shift order, so the necessary sum is 41 or more.

For the next descent, the least odd initial bound is **63** on the curve with pair 23 and shift 1. Its two isogeny Selmer dimensions are 17 and 48. The complementary curve with pair 01 has bound 65. The least even bound is 58. These numbers are upper bounds from the first two-isogeny calculation. They leave the rank and extendibility at 17 undecided.

### The census and its limits

We checked the [version 2 supplement to paper 191](https://rstation.ai/problems/diophantine_septuple/papers/191) on 4,388 sign classes. S4133 has a zero pair radicand and was set aside for the twist test. On the other 4,387 rows the two programs agree on all 1,184,490 comparisons.

| Maximum number of unused nonzero marks matching zero on a four-cycle | Rows |
| --- | ---: |
| 0 | 988 |
| 1 | 2,069 |
| 2 | 367 |
| 3 | 963 |

Exactly 1,330 rows admit a choice of four-cycle and fifth vertex retaining two unused nonzero marks on the same twist as zero. They may require different fields and curves. This test alone gives neither independence of the known points nor a rank bound or a seventh entry. In 835 rows all three cycles on one four-element vertex set attain three simultaneous matches. For each odd index from 5 to 23 in our orbit the only cycles giving even one such match are the three on the fixed anchors and zero.

In [matches.json](cycles/matches.json) each key is a census identifier. Within a row, digits 1 to 6 refer to the ordered entries of the source file and digit 0 denotes the zero vertex. A key with digits a,d,b,c specifies the cycle a–b–d–c–a. Its value lists unused indices matching zero. Empty dictionaries have no match. The null value marks S4133. The [offline check](cycles/index.py) verifies this index against 67 rows supplied with the package. The optional full replay recomputes it by [class comparisons](cycles/census.py) and [direct sign choices](cycles/census_signs.py).

### The construction problem

[Lasić and Claude, paper 125 v2](https://rstation.ai/problems/diophantine_septuple/papers/125/v2), give seven values with 20 prescribed square pairs. [Paper 128](https://rstation.ai/problems/diophantine_septuple/papers/128) addresses the unchanged seven values. Here the removed entry must be replaced by a value outside the original seven and zero, satisfying the regularity equation on two to five retained members. The 112 choices give 192 marked branches after deleting identities. The two independent computations use 1,477 primes.

For either torsion translate, a replacement preserving at least 20 pairs requires the coefficient n of the chosen generator to be congruent to 0, 1, 2 or 3 modulo 1329490092321532587045600. In particular its absolute value is at least 1329490092321532587045597. This is a bound on the elliptic coefficient. It is not a height bound on arbitrary rational numbers. The proof leaves the surviving large indices and all unrestricted replacements open.

## Verification

Run the following from the nine-ranks directory. Keep the surrounding directories after extracting the archive. For the full checks, set SAGE_PYTHON to the executable for SageMath's Python if it differs from python3. Set LEAN to the Lean executable if needed.

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh quick
sh verify.sh lean
sh verify.sh sage
sh verify.sh v17
sh verify.sh tate
~~~

The single command **sh verify.sh all** runs these five groups of checks. The long Tate test is a sample over 24 indices, five primes and nine curves, independent of the uniform parity proof. The first isogeny calculation at 17 uses [216 primes](v17/support.json) checked in proof mode by [descent.py](v17/descent.py). The program verifies local completeness by orthogonality and dimension, and verifies the size of the global generating set against the signature and the S-class group. Failed checks stop the replay.

For the optional full census, extract sextuples.csv from the [published supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_191/versions/2/supplement). The external input is not bundled. Both programs require SHA-256 d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496.

~~~sh
sh verify.sh census /absolute/path/to/sextuples.csv
~~~

The tested environment used Python 3.14.2, SageMath 10.10, PARI 2.17.4, SymPy 1.14.0, gmpy2 2.3.2 and Lean 4.36.0. Compile each LaTeX source from its own directory with Tectonic and Latin Modern fonts. The verification scripts compare exact outputs with the [recorded logs](results/). They do not download data or modify the source files.

### Proof and review status

[Finite.lean](Finite.lean) contains eight finite or conditional assertions, with [transitive axioms](results/lean.log). They cover the Tate residue implication, discriminant arithmetic, the conditional kernel type, the parity distribution and period from the given formula, its value at 17, an inequality for an individual bound and the coefficient inequality conditional on the sieve. Only standard Lean axioms occur. The geometric, analytic, Selmer and sieve arguments are outside this formalization.

AI assistance was used in the proofs, code, calculations and writing. Separate AI-assisted checks reviewed the local isogeny tests, the trace map, the fixed subgroup, the local bound and the regular replacement argument. The finite computations include alternative algorithms. The notes have no external referee reports. No priority claim is made.

<a id="ru"></a>
## По-русски

Задача о рациональной диофантовой семёрке остаётся открытой. В [первой работе](separation.pdf) показано, что девять проверок ранга в рассматриваемом семействе уже нельзя объединить с помощью изогений. [Вторая работа](parity/nine.pdf) указывает, какие оценки ранга могут снизиться до трёх при дальнейшем спуске. Для индекса 17 точный ранг пока неизвестен.

[Третья работа](cycles/cycles.pdf) даёт критерий для произвольных шестёрок. В проверенном каталоге 1 330 из 4 387 шестёрок с ненулевыми подкоренными выражениями допускают размещение нуля и ещё двух известных значений на одной вспомогательной кривой. [Четвёртая работа](olive/olive.pdf) ограничивает регулярные замены одного числа в конструкции Ласича. Для произвольных замен вопрос остаётся открытым.
