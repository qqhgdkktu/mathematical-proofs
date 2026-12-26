# Three finite Mordell–Weil sieves

Suppose that a reduced rational number x = n/d with d > 0 makes all six values 1 + tᵢ x squares, including possible zeros. In each row the numerator is divisible by the integer M specified by the corresponding `*-lift.json` file. In particular every nonzero solution satisfies the strict bounds below, with no restriction on d. No claim is made that these three sextuples are impossible to extend at arbitrary height.

| Row | Factors | Initial primes | Final primes | Of which squared | Digits in M | Strict bound for abs(n) if n ≠ 0 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| S0836 | 12356 | 80 | 105 | 15 | 332 | > 3.39 × 10³³¹ |
| S1007 | 12456 | 89 | 108 | 10 | 345 | > 2.63 × 10³⁴⁴ |
| S3237 | 12356 | 96 | 126 | 17 | 408 | > 1.12 × 10⁴⁰⁷ |

The column “Initial primes” counts primes forced by the first finite sieve. The second stage adds further forced primes and determines an extra digit at some of them. In each JSON file, M is the product over `forced` multiplied by the product over `squares`. The latter list is a subset of the former. Exact products are also printed in `audit.log`. Rounded bounds use integer comparisons, never floating point.

## Reproduction

Use Python with assertions enabled, cypari2, PARI 2.17.4 and NumPy. Set D to the directory containing the earlier p253-2026-12-22 files, including rows.json. From this directory run

    python3 -B sieve.py "$D" 2500 132
    python3 -B verify.py "$D"
    python3 -B lift.py "$D"
    python3 -B audit.py "$D"

The parameters select good primes q at most 2500 and odd primes r below 132 in the first sieve. The second stage also uses r = p up to 2500 once x is forced into the zero disc at p. The files `S*-sieve.json` contain orders, starting and surviving sets, and records [r,q,A-image,B-image,local images]. The files `S*-lift.json` include the logarithmic data, subsequent maps and final restrictions. The final height comparison appears in the main paper, sections 4–6.

For this copy, run from `code/others` with `D="$(cd ../base && pwd)"`. The top-level `verify.sh` runs the two verification steps automatically.

## First sieve

Use the genus-two Jacobian J for y² = ∏ᵢ(1 + tᵢx) on the five indicated factors. Split two-descent gives rank at most two, recomputed using the earlier package. Take A and B the classes at x = 0 and the omitted entry, with positive square roots and infinity as base point. Every simultaneous solution is a point on this curve.

For each good q in the computation let N be the Jacobian order. For an odd prime r distinct from q dividing N just once, reduction followed by multiplication by N/r defines a map on J(ℚ)/rJ(ℚ) with cyclic target of order r. Use a nonzero image of A or B to identify that target with the field of r elements. Retain r if two such maps are linearly independent on A and B and another good reduction of order prime to r in characteristic other than r excludes rational r-torsion. Hence the rank is two and A,B form a basis modulo r.

The local set at q initially contains every affine x satisfying the six square tests, including zeros. Infinity remains possible only when the six tᵢ have the same quadratic character, since a pole makes each (1+tᵢx)/(1+t₁x) a unit reducing to tᵢ/t₁. Its class on the odd-degree quotient is zero. At an affine candidate the two lifts give opposite classes. Start with all coefficient pairs modulo each retained r. For each (r,q), remove coefficient pairs whose linear combination has no compatible image up to sign, and remove residues with no compatible pair. Repeat to stability. A rational solution survives every removal. Where the final set is {0}, the reduced numerator must be divisible by q.

## Lifting and propagation

Suppose that the sieve already forces x = 0 modulo p, with p an odd good prime not dividing N = #J(𝔽ₚ). Define L(D) to be the reduction of log(ND)/p modulo p in the basis of differentials dx/y and x dx/y. This is a homomorphism on rational classes modulo p. Write H for the matrix with columns L(A), L(B). Use only invertible H. The rank bound and absence of p-torsion then imply that A and B are a basis modulo p.

For x = pj modulo p² choose the branch with y congruent to 1 modulo p. On the residue disc the two integrals from x = 0 to x equal x and 0, respectively, modulo p². Indeed the constant terms of the two integrands are 1 and 0, and every higher term has integral divisible by p² since k − vₚ(k) ≥ 2 for k ≥ 2 and p odd. Thus the coefficient pair of the class is

    (1, 0) + j (r, k) modulo p,     H (r, k)ᵀ = (N, 0)ᵀ modulo p.

For the other branch take the negative. Intersect the current coefficient domain with this union of lines. Further prime-to-p reductions where p exactly divides the group order can now be used even if the first stage had no basis test for p. Repeat the two-way pruning and add lines only at primes whose zero discs have already been established. If the sole surviving j on the positive branch is zero, p² divides n. This treatment keeps both signs throughout. The derivation of the translated Mumford logarithms is given in the earlier package, `fullcurve/AUDIT.md` and `paired-heights.tex`, §§3–6.

## Verification and scope

The log `verify3.log` records all three split rank bounds and the separate counts of 1,018 Jacobian orders over 𝔽_q and 𝔽_(q²). The first computation uses PARI. The second uses quadratic characters of norms and the symmetric square of the curve. The program `audit.py` recomputes local sets, verifies all reported images by binary multiplication, checks the basis tests, recomputes logarithms using 2N and the second successful auxiliary translate, and replays elimination in reverse map order. It only uses a partial map after all currently possible abscissae are covered. This recheck shares the earlier Cantor group law and translated-divisor arithmetic. It is not a Lean formalization or an external review.

Optional searches use `python3 -B scan.py "$D"` and `python3 -B more.py "$D"`. A skipped degree-six model means its transformed affine search was omitted. Two extra five-factor points give rank bounds 3–4 in S2005 on 13456 and S2698 on 23456. Neither passes all six tests. Their exact verification is in `verify3.log`. The exploratory Cassels–Tate run for S1007 produced no rank improvement and is independent of these proofs.
