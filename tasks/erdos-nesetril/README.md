# Strong edge coloring by Ore-degree and maximum degree

Mikita Aharodni, with OpenAI Codex assisting in the proof, implementation and computational audit. [Research PR #2958](https://github.com/1337isnot1337/solved-conjectures/pull/2958) · [Issue #339](https://github.com/1337isnot1337/solved-conjectures/issues/339)

## Ore-degree eight

[Twenty strong edge colors](ORE-EIGHT.md) gives a candidate sharp bound for finite loopless multigraphs in which the sum of the endpoint degrees on each edge is at most eight. The proof uses a [weighted clique search](check_ore_eight.cpp) and a [separate profile count](check_ore_eight_counts.py). The case with a degree-five endpoint is the new step beyond the maximum-degree-four theorem. [Research PR #3849](https://github.com/1337isnot1337/solved-conjectures/pull/3849) includes the companion work on Ore-degree nine.

## Degree five

The [deletion theorem](LAYERS.md) gives a candidate proof of 29 colors on any **61 selected edges** of a finite simple graph of maximum degree at most five. Edges outside the selection still witness conflicts. Together with [Cinna Davis and OpenAI Codex's critical graph and cut reductions](https://github.com/1337isnot1337/solved-conjectures/blob/01b1a3cfd6876b865aa407c6fea36aa64a9347e7/research/erdos-nesetril/CRITICAL.md), this gives a strong 29-coloring of the entire graph whenever at most **42 edges** have endpoint degree sum at least nine. The same threshold works for their tree node count with edge loads at most six.

If a selection needs more than 29 colors, deleting any three induced matchings still leaves a 27-critical restriction on at least 53 vertices. A second criterion applies whenever two induced matchings meet all induced matchings of size three.

Run the [58-edge input](RESTRICTIONS.md), [local enumeration](enumerate_layers.cpp) and [model checks](check_layers.py) from this directory.

```sh
c++ -std=c++20 -O3 check_58.cpp -o check_58
./check_58
c++ -std=c++20 -O3 enumerate_layers.cpp -o enumerate_layers
python3 check_layers.py ./enumerate_layers
```

Expected final lines are `PASS: 429 excluded, 16 small, 3358049 leaves` and `PASS 15118 local models with repetitions`. Tested on Apple Clang 21.0.0 and CPython 3.14.2. The [proof](LAYERS.md#finite-verification) explains both the coverage argument and what still requires review. The general 29-color question remains open. Independent review is pending.

## Degrees seven through fifteen

**Candidate partial result.** For every finite simple graph of maximum degree at most $d$, the [written argument](proof.md) gives a partition of the edges into at most $K$ induced matchings. The order of the graph is unrestricted.

| Maximum degree | Previous general bound | Candidate bound | Sharp target |
| ---: | ---: | ---: | ---: |
| 7 | 69 | 68 | 58 |
| 8 | 91 | 90 | 80 |
| 9 | 116 | 115 | 97 |
| 10 | 144 | 142 | 125 |
| 11 | 174 | 173 | 146 |
| 12 | 208 | 207 | 180 |
| 13 | 245 | 244 | 205 |
| 14 | 285 | 284 | 245 |
| 15 | 328 | 326 | 274 |

The comparison uses the first bound in [Critical partitions](https://github.com/1337isnot1337/solved-conjectures/blob/e70420af041dca208b001b0a60f1c6cf6231ee58/research/erdos-nesetril/critical-partitions.md). The last column is the parity-refined target for [Erdős 149](https://www.erdosproblems.com/149). The question remains open here.

## Origin and scope

Cinna Davis and OpenAI Codex proposed the nine palettes and supplied the [pair-count search](https://github.com/1337isnot1337/solved-conjectures/tree/22756c2eea01b7a1519e5f118ea08836b07cbf7a/research/erdos-nesetril/pair-bounds). The follow-up proves the graph inequalities, including how to charge repeated opposite edges in four-cycles, and gives a compact integer replay. It uses [Peng and Wu, Theorem 4](https://zenodo.org/records/25143307/files/main.pdf#page=5) for all positive Ore-degree bounds.

The result concerns ordinary strong edge coloring. The sharp results of [Liu, Wang and Shao](https://arxiv.org/abs/2612.33441) for degree four and [Cheng and Wang](https://arxiv.org/abs/2612.29989) from degree 1275 have different ranges. [Correia, Theorem 1](https://zenodo.org/records/25408224) gives 78 colors at degree seven. No priority claim. Independent mathematical review and peer review are pending. There is no Lean formalization of this proof.

## Reproduction

Run these commands from this directory. The first five use only the standard library, tested with CPython 3.12.12.

```sh
python3 -I -B verify_pairs.py
python3 -O -I -B verify_pairs.py
python3 -B test_verify_pairs.py
python3 -I -B audit/graphs.py
python3 -I -B audit/negative.py
```

* The first two runs read [29 integer certificates](certificates.jsonl). Each prints nine lines covering 74 edge counts and 12,468 cases. The expected stdout SHA-256 is `e029d00d91d0cf95f19d827949f039c5cae269fb71c52528533cdcf64a0c4011` with LF line endings.
* The four regression tests check the cutoffs, a tight 7-regular example, invalid multipliers and missing coverage. The graph check constructs the example and tests local counts on 46,277 qualifying configurations out of 59,049 assignments on five vertices.
* The negative controls require an uncovered case after removing each record in turn and reject the zero combination. This establishes dependence on each record in this particular set.

For the optional [column comparison](audit/audit.py), pass the original `pair-bounds` directory as the sole argument, including its own `check_degree_six.py`. From a checkout with the upstream repository alongside this repository, run the following in this task directory.

```sh
python3 -I -B audit/audit.py ../../../solved-conjectures/research/erdos-nesetril/pair-bounds
```

This check uses CPython 3.14.2, NumPy 2.5.5 and SciPy 1.18.1. It compares 92,458 pair types after symmetry reduction and repeats the contradiction for every case using the original columns. The original search and the Peng–Wu verifier also reproduced the published output hashes. These computations check the finite steps. The deductions for arbitrary graphs require the written proof.
