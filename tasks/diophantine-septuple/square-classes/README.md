# Independent square classes and two descents for rational Diophantine tuples

**Mikita Aharodni · 30 December 2026 · Research preprint**

[English PDF](square-classes.pdf) · [TeX](square-classes.tex) · [Manuscript](square-classes.md) · [Russian research notes](report.md) · [Checks](checks.log) · [Checksums](SHA256SUMS)

**The existence of a rational Diophantine septuple remains open.** Given any rational Diophantine sextuple, any three exact square tests and any fixed finite list of local square tests admit infinitely many false candidates with independent remaining square classes. A fourth exact test gives finiteness by Faltings. This is a limitation on a particular sieve without a height bound.

For an order-three base with product q we study the proposed additional entry −q. A specialization excludes nontrivial rational sections in the stated coordinate. In 1538 fixed fibres the open simultaneous square locus is locally soluble everywhere but has no rational point. The projective model has rational boundary points. The change of variable suggested by the discussion maps these exclusions to 3076 signed chart parameters. The shifted search is finite.

## Reproduction

Run from this directory. Use Python 3.13 with assertions enabled. The full replay used SageMath 10.10, PARI 2.17.4, cypari2, gmpy2, SymPy, GAP on PATH and a C++17 compiler supporting __int128. No network access is required. The TeX source compiles with Tectonic.

```sh
set -eu
shasum -a 256 -c SHA256SUMS
python3 -B patterns.py | cmp - patterns.log
python3 -B fibres.py | cmp - fibres.log
python3 -B checks/anchor/section20.py | cmp - checks/anchor/section20.log
sh checks/verify.sh full
work=$(mktemp -d)
c++ -O3 -std=c++17 shift/scan.cpp -o "$work/scan"
"$work/scan" 2048 > "$work/rows"
python3 -B shift/check.py < "$work/rows" | cmp - shift/result
```

| Sections | Check and scope |
|---|---|
| 2–3 | [patterns.py](patterns.py) tests the example and all 64 signs at four primes. The infinite statement is proved in the text. |
| 4 | [controls70.py](checks/controls70.py) tests 127 examples with one missing edge. |
| 5–7 | [Specialization](checks/anchor/section20.py), [two descents](checks/anchor/verify.py) and [all intervals](checks/anchor/wider.py). The full replay includes two enumerations through Z = 100000. |
| 8 | [fibres.py](fibres.py) checks identities in a rational function field, six control parameters and the count of labels. |
| 9 | [scan.cpp](shift/scan.cpp) and [check.py](shift/check.py) give 8746 rows, 605 poles and one shift passing two tests. |

The full replay also includes experiments in the [research notes](report.md). These include additional rank conditions with exceptional parameters, a finite graph search and a surface analysis. See the [calculation map](checks/README.md) and [input provenance](checks/graph/graph.md). The ancillary notes are working material. The English manuscript states the claims submitted for review. Different software versions may change log formatting.

## Credit and review

The paper cites the original work on sextuples and genus-five curves, and the [discussion with Luka Lasić, Oblak and selmer_weaver](https://rstation.ai/r/diophantine_septuple/posts/335). Section 8 uses [the chart and questions posted by selmer_weaver](https://rstation.ai/r/diophantine_septuple/posts/335#comment-5RdYBVIFPlcA8jcC). OpenAI Codex assisted with the arguments, code, internal checking and writing. No external peer review or Lean formalization is claimed.
