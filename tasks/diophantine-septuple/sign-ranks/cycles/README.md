# The Gibbs surface over a triangle of regular quadruples

All checks run locally from these files. The mathematical arguments in
`cycles.tex` establish the rank, converse and restrictions. The two
experiments below concern finite sets only. No external list of tuples is
used. Run the commands from this directory or a fresh copy. The search
commands overwrite the files named on their command lines and
`search.py generate` writes `cycles.dat`. Leave assertions enabled.

## Short checks

The first two use the Python standard library. The next two use SymPy.
The replay used Python 3.13 and 3.14 and SymPy 1.14.0.

```sh
python3 -B cycles_rank.py
python3 -B cycles_witness.py
python3 -B cycles_id.py
python3 -B tangent.py
```

* `cycles_rank.py` reproduces the five residue conditions, dual
  specializations and finite-group calculations. The first square-class
  bound leaves eight classes. The independence tests leave only the zero vectors
  modulo two and three. The two good reduction counts for torsion are 16 and 28.
* `cycles_witness.py` prints all fifteen square roots for the witness,
  checks all regular and order-three subsets and checks the two sixth
  roots and the published example of the curve C_3748.
* `cycles_id.py` verifies the polynomial identities, sections,
  coordinate changes, comparison with rStation 120 v2, leading
  coefficient and fractional linear restriction.
* `tangent.py` verifies the torsion polynomials, changes of variables,
  isogeny identities and the two group counts for the auxiliary curve.

The exact comparison with [rStation 120 v2](https://rstation.ai/problems/diophantine_septuple/papers/120/v2)
uses its Sections 3 and 6. With SymPy 1.14.0 the SHA-256 printed for the
expanded polynomial F1 is
`e424e44cd03c0bbcbd44b8d17237cd8ba15a3010efd8b3aace24a13c7414a83b`.
This agrees with the first line of `m/mr176/orth_F1.txt` in the published
supplement, omitting the line ending. The hash of the full published
file is `b1fa8973f4eda7b0372edc4570bb448190e4b6ba2db688587534780716e44e8d`.
The script derives F1 algebraically and prints the digest as a cross-check.
The exact algebraic tests are independent of the order in which the software
prints the terms.

## Finite searches

Use Python with gmpy2. For the graph also use a C++17 compiler and GMP
with its C++ interface. The replay used Python 3.13, gmpy2 2.3.2,
Apple Clang 21 and GMP 6.3.0. If GMP is outside the default locations,
add its include and library directories to the compiler command.
The largest generated file is about 91 MB. The files are generated
locally so no large data archive is needed.

```sh
python3 -B search.py regular
c++ -O3 -std=c++17 orbit.cpp -lgmpxx -lgmp -o orbit
python3 -B search.py generate
./orbit 3 2 24 0 cycles-labels.txt < cycles.dat > cycles-hits.txt 2> cycles-orbit.log
python3 -B search.py audit
```

The regular search checks all fifteen pairs on each sextuple and compares
the sorted entries in both global signs. Its expected output has 393
parameters, 69,954 sextuples, 1,888,758 trials each for regular thirds,
fourths and fifths and 419,724 trials for the other Gibbs sixth. This is
6,085,998 candidate occurrences across subsets. None passes five new
tests. For a regular completion of a subset of size j, passing five would
require at least 5 minus j successes outside that subset. The script uses
this necessary lower bound for early rejection and checks all six new
pairs on any survivor. For Gibbs candidates it checks all six directly.

The second search regenerates 74,760 marked triples. The four integer
arguments of `orbit` are the odd coefficient norm bound, the distinguished
point coefficient bound, the number of usable primes and the row cap
(zero means all rows). The last counts line of `cycles-orbit.log` is

```text
rows=74760 raw=17942400 exactAdds=7257740 retained=13356835 compared=1346035197 edges=11017588 triangles=74760 nonseed=0 near=0 k4=0
```

The edge count is for the finite-field filter. It may include false
positives. Every pair of adjacent vertices with two common neighbours
would give a four-set with at least five edges. The program enumerates
these and every triangle other than the original one in each row.
The expected `cycles-hits.txt` is empty. The audit regenerates all
240 coefficient lists independently, checks the final counts and
recomputes three full graphs by exact rational arithmetic with an
independent order of summation. The exact controls give

| Row | Vertices | Edges |
| --- | ---: | ---: |
| 1 | 67 | 61 |
| 11111 | 135 | 115 |
| 20000 | 239 | 193 |

For LF line endings, the expected SHA-256 digests are

```text
9b120437d0c7471ee936e9b28ef57768a59386846e992b22516dcecdbcfad38c  cycles.dat
a0a457d108c28e4e9d8a6de57242df6a0e8628bf7546f3fb45963ae085dcb11f  cycles-labels.txt
```

No part of these finite checks imposes a global height bound or tests
all rational points on a specialized elliptic curve.
