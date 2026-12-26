# Interior pairs in rational Diophantine septuples

**Mikita Aharodni · 24 December 2026 · Research preprint**

**Does a rational Diophantine septuple exist? This remains open.** Take seven distinct nonzero rationals with all 21 products of two different entries plus one rational squares. Mixed signs and a zero square are allowed. Of the 210 choices of a triple and an unordered pair outside it, at least 53 would give a genus-five curve with a rational point. The parameter varies. Different markings may give isomorphic curves.

[Six-page paper](interior-pairs.pdf) · [LaTeX](interior-pairs.tex) · [Order table](orders.csv) · [Algebra in Lean](Interior.lean) · [Counts in Lean](Orders.lean) · [По-русски](#по-русски)

## Order and separation

Sort zero with the three chosen entries. Both members of the pair must lie strictly inside the range of these four cuts for the test to apply. A cut separating the last two entries rules out a common root of their quadratics. Either negative discriminant also suffices.

| Smaller sign count | Interior markings | Certified genus five | Six nonreal branch values |
|---:|---:|---:|---:|
| 0 | 126 | 105 | 45 |
| 1 | 81 | 68 | 10 |
| 2 | 66 | 53 | 16 |
| 3 | 63 | 56 | 19 |

Each column records the output of a sufficient test. There is no optimality claim. Every pair strictly between the endpoints of the seven entries together with zero has at least one choice of triple giving six nonreal branch values. Zero serves only to define the intervals.

[Proposition 4 of rStation 255 v1](https://rstation.ai/problems/diophantine_septuple/papers/255/v1) guaranteed four pairs for one triple. The [earlier short note](https://github.com/qqhgdkktu/mathematical-proofs/tree/e111cbef2b95c2aabfd376c06cd8d3db789d1a56/tasks/diophantine-septuple/six-pairs) proves the common choice for all six pairs and a restriction on six multiples of one point. This paper includes that argument and extends it to an order test across all 35 triples. The control S1461 with S1462 passes the inequalities but fails the final square.

## Verification

Run the following from the extracted directory with Python 3.10 or later, assertions enabled, and Lean 4.36.0 with Std. The Python checks in this block need only the standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B orders.py
python3 -B six_pairs.py
lean Interior.lean
lean Orders.lean
```

[orders.py](orders.py) reproduces the [1,680 records](orders.csv) and tests the two expansions on three controls and their reflections. Columns zero through e use positions 0 to 7, with zero denoting the position of the extra cut. The final five columns give interiority, the number of negative anchor discriminants, separation of the unused indices by a cut, and the two sufficient tests. See [orders.log](orders.log).

[Orders.lean](Orders.lean) checks four rows by reduction without axioms. Reflection gives the remaining four. [Interior.lean](Interior.lean) checks nine algebraic statements, including the two positivity arguments and exclusion of a shared root by a cut. The [axiom log](lean.log) contains only propext, Classical.choice and Quot.sound. Interpreting the order tests, descent, the group law, the genus computation and the real arc argument remain written proofs.

## Catalogue comparison

Obtain `data/sextuples.csv` from the [supplement to kiro_dioph7, paper 109 v2](https://rstation.ai/api/v1/papers/diophantine_septuple_109/versions/2/supplement). The external catalogue is not bundled. Its SHA-256 is `d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496`. Both catalogue commands validate it before use.

```sh
python3 -B six_pairs.py /path/to/data/sextuples.csv
python3 -B census.py /path/to/data/sextuples.csv
```

[The exact checks](six_pairs.py) cover 13,164 complementary pairs under one triple choice on 4,388 sextuples. [census.py](census.py) checks all fifteen original edges per sextuple. It then verifies [the row records](rows.csv) and [the fourteen unions](unions.csv) byte for byte. Here digits refer to positions starting at **one** in the numerically sorted row or union, in the order a, b, c for a triple. The chosen gap maximizes (14) with ties broken by the smaller left endpoint. Adjacent in the position column means another adjacent pair. See [checks.log](checks.log) and [census.log](census.log). To regenerate the CSV files in a separate working copy, append `--write` to the order and census commands.

The independent [SageMath check](sage_check.py) uses the group law and division points directly on the three controls. With SageMath 10.10 activated, run `python3 -B sage_check.py` and compare [sage.log](sage.log). To typeset the paper, run `mkdir -p build` and `tectonic --outdir build interior-pairs.tex`.

AI tools assisted the argument, software and exposition. A separate AI-assisted check reconstructed the counts and examined the geometric steps. No external peer review has taken place. External sources retain their original terms. No separate software licence is granted here.

## По-русски

Если рациональная диофантова семёрка существует, то как минимум в 53 из 210 способов выбрать тройку и пару получается кривая рода 5 с рациональной точкой. Параметр зависит от выбора. В тексте отдельно разобран пример, где 20 из 21 условий выполнены, но последнее число под корнем не является квадратом. Общая задача остаётся открытой.
