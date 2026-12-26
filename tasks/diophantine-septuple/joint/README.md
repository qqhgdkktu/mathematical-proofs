# Seven midpoint covers for a rational Diophantine septuple

**Mikita Aharodni · 26 December 2026 · Research note for technical review**

Can seven distinct nonzero rationals make all 21 products of two different entries plus one rational squares? The existence question remains open. This note gives a selection rule for seven genus-five constructions conditional on a septuple, and a square test valid for arbitrary candidate inputs. Mixed signs and a square equal to zero are allowed.

[Paper, eight pages](joint.pdf) · [LaTeX source](joint.tex) · [Test an input](select7.py) · [Recovery in Lean](Recovery.lean) · [Two replacements in Lean](Joint.lean) · [По-русски](#по-русски)

## The result

Sort the input and, if necessary, negate all entries and sort again so that the fifth entry is positive. Write q(i,j) = 1 + uᵢuⱼ. A marking xy|de supplies three square tests on q(x,y), q(x,d)q(y,d) and q(x,e)q(y,e). The remaining three entries define an elliptic curve.

Use 46|25, 25|47, 36|25, 34|17 and 35|17. The last two choices are given in formula (2). The paths on page 2 recover all 21 square conditions from these seven groups of three. The two switches guarantee the genus in the presence of regular quintuples. A possible zero at q(1,7) is never used as a divisor.

The paper proves a separate lower bound of 120 out of 210 markings, increasing to 135 when no five entries are regular. These bounds count marked constructions. Curves may be isomorphic and their parameters vary. The seven groups still contain 21 scalar tests. The proof does not give a contradiction or an example of a septuple.

## Exact example

Run from the extracted directory with Python 3.10 or later. No third-party Python packages are needed.

```sh
python3 select7.py -- -19961343/78775960 -411840/1969399 23715/29896 71003/63240 36890/11211 104321672/29540985 29896/7905
```

The example is the negated union of S2725 and S2726 from [rStation 109 v2](https://rstation.ai/problems/diophantine_septuple/papers/109/v2). The printed rationals are the three quantities for each marking. Only 12|46 fails. The final line reports the single failed pair 12 by direct testing. Only the products in formula (3) are compared. For this input all 53 groups certified by the earlier order test pass, while 24 of the 144 groups retained here detect the failure.

## Verification

```sh
sh verify.sh --python-only
sh verify.sh
```

The full run also requires Lean 4.36.0 on PATH. It checks all six logs byte for byte. To rebuild the paper separately use `tectonic joint.tex` in a working copy.

- [counts.py](counts.py) propagates restrictions after each branch. [counts.log](counts.log) lists one minimizing assignment in lexicographic five-set order per case. States ±2 mean positive R with the indicated sign of phi, ±1 mean regular with that sign, 0 means negative R and 3 means R and phi both vanish.
- [second.py](second.py) works in omitted-pair order with forward filtering. [second.log](second.log) gives the fourteen minima. Both programs minimize over necessary conditions. Attainment by real sets has not been proved.
- [checks.py](checks.py) checks (5) and (7) by interpolation, all four selection branches, the graph, boundary cases and both tables. [forms.py](forms.py) checks (9) by interpolation. See [checks.log](checks.log) and [forms.log](forms.log).
- [Joint.lean](Joint.lean) proves identities, inequalities and the sign theorem for two interior replacements over the rationals. [Recovery.lean](Recovery.lean) proves recovery for all four combinations assuming nonzero divisors. See the [algebra log](lean.log) and [recovery log](recovery.log). The only reported axioms are propext, Classical.choice and Quot.sound. The geometric proof, the full derivative table and the finite minimization are outside Lean.

The note builds on [rStation 255 v1](https://rstation.ai/problems/diophantine_septuple/papers/255/v1) and [rStation 256 v1](https://rstation.ai/problems/diophantine_septuple/papers/256/v1). The [FrontierMath statement](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) gives the underlying problem. AI tools assisted the mathematics, code and writing. No external peer review has taken place.

## По-русски

[Знаки производных регулярной пятёрки, полный разбор на двух страницах](signs-ru.pdf) · [Исходник](signs-ru.tex)

Для заданных семи чисел достаточно выбрать пять фиксированных разметок и ещё две по формуле (2). Каждая даёт три проверки на квадрат. Таблица на странице 2 показывает, как из них восстановить все исходные условия. Если семёрка существует, каждая из семи выбранных конструкций даёт кривую рода 5 с рациональной точкой. Пока неизвестно, как исключить или построить такие согласованные точки для одной и той же семёрки.

Для воспроизведения запустите `sh verify.sh` из распакованной папки. Если Lean недоступен, команда `sh verify.sh --python-only` проверит только вычисления на Python.
