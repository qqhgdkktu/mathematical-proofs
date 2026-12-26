# Genus-two covers above the 114 threshold

Mikita Aharodni · 26 December 2026 · Local research note for technical review

[Paper](above114.pdf) · [LaTeX source](above114.tex) · [Open splits](code/remaining.csv) · [126 sextic point lists](point-lists/rows126.csv) · [Lean](code/Maps.lean) · [По-русски](#по-русски)

For a fixed rational Diophantine sextuple, which proposed seventh entries pass more than 114 of the 210 markings? Every such entry lies in the images of 21 explicit genus-two curves. The proof includes zeros. The covers can have extra rational points. There is no enumeration here of every exceptional parameter, no new septuple, and no proof of general nonexistence.

## What the proof establishes

- For any sextuple the 21 curves suffice. They are minimal in the formal model in Section 2. Every five-label test of genus at least two in this model has Jacobian rank at least its genus.
- On the 4,388 rows of [rStation 109 v2](https://rstation.ai/problems/diophantine_septuple/papers/109/v2), distinct square classes on two triples are impossible for all 43,880 splits. A further 64,232 of the 65,820 quartet and pair splits are ruled out for distinct classes. Both tests concern nonzero factors, with no bound on the candidate height.
- For 4,018 rows, a nonreciprocal parameter scores above 114 precisely when five of the seven symbols, including the constant among the available symbols, have one square class. The five need not include the constant.
- The [point-list calculations](point-lists/SOURCES.md) concern the genus-two curve whose right side is the product of all six factors. This curve is distinct from the 21 curves in Theorem 1. The 126 rows with only eight rational points include 71 earlier lists and 55 calculations made here using rank inputs. The 126 rows are already among the 4,018. The different counts must not be added.
- [Examples](code/examples.csv) lists 87,849 distinct row and parameter pairs with scores strictly between 114 and 210. Only the reciprocal part is exhaustive for its type. In [remaining.csv](code/remaining.csv), U means incomplete factorization and D281 means one nontrivial ratio survived. Neither code asserts a global point.

## Reproduction

The design alone needs Python 3.10 or later. Run from this directory with assertions enabled.

~~~sh
python3 -B code/covers.py
python3 -B code/universal21.py
python3 -B code/branch_check.py
python3 -B code/spectrum.py
~~~

For the full check, use Python 3, a Python interpreter with cypari2, Lean 4.36.0, shasum and a POSIX shell. The checked environment used PARI 2.17.4. Obtain the following two external inputs.

1. Extract data/sextuples.csv from the [109 v2 supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement). Its SHA-256 is d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496.
2. Keep the [263 v1 supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_263/versions/1/supplement) as 263.zip. Its SHA-256 is cf86a4b7937e47108fb20c9c450654d6914ae3a0596a305bc50a50a0e679da28. Extract its evidence.tar.xz and use the original ctpairing/verify.py. The verifier hash is checked before use.

With absolute paths, run

~~~sh
SAGE_PYTHON=/path/to/python-with-cypari2 LEAN=/path/to/lean \
  sh verify.sh /path/to/sextuples.csv /path/to/263.zip /path/to/ctpairing/verify.py
~~~

The [driver](verify.sh) compares regenerated results in a temporary directory, including the 55 point-list calculations, three extra rank certificates, the finite designs, both split tests, the witnesses and the five Lean statements. It compares the input curves in 263.zip and imports the five corresponding rank bounds. The separate upstream rank replay and the older source checks are described in [SOURCES.md](point-lists/SOURCES.md). The geometric interpretation of the imported descent certificates is a mathematical input. The original source reports are cited in [complete.csv](point-lists/complete.csv).

The 15 columns after each row label in [quartets.txt](code/quartets.txt) follow the lexicographic order of index pairs from 0 to 5. A prime is the last prime used in a successful sieve. The [witness ledger](code/examples.csv) gives the score, number of square factors including zero, zero indicator, equal-pair count with zero conventions, and candidate source. The direct checker evaluates the three conditions independently of the score formula. The two control suites test inputs with known distinct classes.

An additional independent substitution test reconstructs one rational lift for every witness and checks the inverse map. The three output numbers count lifts, distinct charts used and lifts with a vanishing factor. They are 87849, 21 and 37.

~~~sh
python3 -B code/lift.py /path/to/sextuples.csv code/examples.csv
~~~

Build the paper with Tectonic from the package root. The [axiom log](code/lean.log) covers three rational identities or implications and the two split properties of the first design only. The arithmetic and geometric results have not been formalized in full. AI tools assisted in deriving and checking the arguments and code. The note has not undergone external peer review.

## По-русски

Порог 114 отделяет бесконечное множество ложных кандидатов от конечного множества для каждой фиксированной шестёрки. Все результаты выше порога покрываются 21 кривой рода 2, включая случаи с нулевым корнем. На странице 4 доказано, почему обычное условие на ранг в методе Шаботи для этих кривых не выполняется.

На страницах 7–9 разобраны строгие исключения и остаток. Для S4133 нужно определить ненулевые рациональные решения системы (четыре квадрата на странице 8). Это вопрос о ложных кандидатах. На страницах 10–11 приведены полные списки точек другой кривой для 126 строк. Они исключают седьмое число на этих строках. Общий вопрос о существовании семёрки остаётся открытым.
