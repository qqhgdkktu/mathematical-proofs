# Simultaneous rank zero on the two signed curves and the fourth-power curve

Mikita Aharodni · 21 December 2026 · [Appendices A–G in the paper](../prime-hypotenuse.pdf#page=9)

For each integer k ≥ 0 take m = 58 + 8400k and n = m − 3. Define the two legs and the hypotenuse by u = m² − n², v = 2mn and w = m² + n². If

- m/2, n/5 and m + n,
- (2n² − 9)/7, 2m² − 9 and w

are all prime, all four curves in the paper have rank zero. A second test also allows some composite values in the two real quadratic factors. The rank criterion is unconditional. Infinitely many prime values together would follow from [Schinzel and Sierpiński’s Hypothesis H](https://doi.org/10.4064/aa-4-3-185-208). That hypothesis remains an assumption.

The argument bounds the dimension of the rational Kummer image using Hilbert reciprocity. It avoids any finiteness assumption on a Tate–Shafarevich group. Appendix D treats a different pattern with two free parameters. Appendix E distinguishes the unconditional generic ranks over the rational function field from the ranks of individual rational fibres.

## A test allowing split primes

[Theorem F](../prime-hypotenuse.pdf#page=16) applies to any primitive triple with prime hypotenuse and even leg exactly divisible by four. A pair of bilinear forms provides bounds for the two signed ranks. Their sum on a common subspace gives the full Selmer dimension of the fourth-power curve after accounting for dependencies of the split characters. Theorem F gives a sufficient test for four vanishing ranks. Its failure leaves those ranks undecided.

On the same progression, the test finds [114 parameter values](joint-line.csv), including all 33 from the simpler condition. The new table allows prime divisors congruent to 1 modulo 8 in the factors J and K. The first new case is k = 2. Page 18 gives its matrices.

## An unconditional bound for infinitely many specializations

[Theorem G](../prime-hypotenuse.pdf#page=19) uses a sieve on Gaussian prime ideals. For all sufficiently large X it gives at least a constant times X/(log X)⁶ prime hypotenuses between X and 2X with each of the four ranks at most 50. This bound does not require Hypothesis H. Obtaining zero in place of 50 would also require control of the character matrices.

## Reproducing the results

Run from this directory. The first four commands require only Python 3.10 or later, with assertions enabled.

~~~sh
python3 certificate.py
python3 reciprocity.py
python3 union.py
python3 sieve_checks.py
~~~

The verifier checks complete factorizations of p − 1 and primitive-root witnesses recursively from [primes.json](primes.json). It verifies all [33 line examples](examples.csv), the two-adic residue calculation, the three nullities, the plane example and both possible symbol tables. In the CSV each * separates prime factors, including repetitions. The line parameters are unique. The first row, k = 0, already appears in the main census. The other 32 and the plane example lie outside its hypotenuse bound.

The second verifier repeats the local descent on all 2,399 applicable small hypotenuses and compares it with Theorem F. It checks all 114 lines of the larger table using complete prime factorizations and the three forms. The third verifier counts distinct triples across the tables. The counts are 75 + 113 + 1 = 189 with three certified zero ranks, and 34 + 113 + 1 = 148 with four. This step compares the triples and flags. The proofs of the rank bounds are separate.

The [fourth verifier](sieve_checks.py) enumerates projective directions at the 666 primes from 7 to 5,000. It checks the sieve levels, the powers in the character estimate, the inclusion-exclusion loss and the bound on the weighted mean by rational inequalities. It checks finite arithmetic only. The prime ideal and distribution estimates are mathematical arguments in Appendix G.

For the next commands use the same SageMath Python with cypari2 and PARI/GP 2.17.4 as for the main census.

~~~sh
"$SAGE_PYTHON" reproduce.py rescan
"$SAGE_PYTHON" reproduce.py ranks
~~~

The [rescan](rescan.log) checks 0 ≤ k < 4,000,000. Of the 2,282 cases with prime P, Q, R and w, 77 have only prime divisors congruent to 7 modulo 8 in JK. Exactly 33 meet the column condition, including 24 cases with both J and K prime. For the general test, 451 of the 2,282 have minimal main Selmer dimension, and in 114 cases both signed rank bounds are also zero. The rescan regenerates the data in memory and compares the files byte for byte. The rank test uses minimal models of the four curves for each of the 114 line examples and the example in Appendix D. The [460 rank intervals](pari-ranks.log) are ordered by input row, with the plane example last. Each line starts with w and then lists the first three outputs of PARI ellrank in the order E4, E+, E−, E2. The first two numbers of each triple are the lower and upper rank bounds.

The programs check the stated arithmetic. The proof of the local implications, the extension to all parameter values satisfying the criteria and the specialization argument are given in the paper. These parts have no Lean formalization or external referee report. AI assisted in deriving, writing and testing this work.
