# Rational points on the rank-one curves in rStation 253

## Scope and result

For each of the 23 rows in [rStation 253 v1](https://rstation.ai/problems/diophantine_septuple/papers/253/v1), assume only that the Jacobian has rational rank at most one. Under this hypothesis the following list is complete, on the smooth projective model and without a height bound.

$$
 C_X\colon y^2=\prod_{i=1}^6(1+x_i e),\qquad
 C_X(\mathbb Q)=\{(0,\pm1)\}\cup\{(-1/x_i,0):1\le i\le 6\}.
$$

The same implication holds separately for **S3389** and **S4106**, whose rank computations were marked `REFUSED` in the [original supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_253/versions/1/supplement). The rank upper bounds require separate evidence. This audit does not establish a general obstruction to rational septuples.

The short verification uses a single sieve prime in 16 of the 23 rows and two in the remaining seven. Auxiliary primes certify torsion and the relevant parts of the index. In the two additional rows the following data suffice. Coordinates and labels are defined below.

| Row | Prime | #C | #J | Order of D | Direction | Unknown pairs |
|---|---:|---:|---:|---:|---|---:|
| S3389 | 101 | 98 | 9,936 | 414 | (93,89) | 64 |
| S3389 | 109 | 86 | 9,568 | 598 | (42,87) | 60 |
| S4106 | 37 | 26 | 1,024 | 8 | (23,26) | 0 |

For S3389 the projections modulo 46, with the torsion label retained, have 64 and 56 elements and are disjoint. Independent choices of sieve prime give empty unknown sets at 3187 for S3389 and 53 for S4106.

## Proof of the conditional implication

Use $u=e/(1+x_6 e)$ and $v=y/(1+x_6 e)^3$. Then $v^2=f(u)=\prod_{i=1}^5(1+(x_i-x_6)u)$. The point at infinity on this quintic corresponds to the sixth branch point. Write $D=[(0,1)-\infty]$. At every prime used the six entries are integral and pairwise distinct modulo the prime. All eight known points have distinct reductions.

**Group orders and index.** Count $n_i=\#C(\mathbb F_{q^i})$ for $i=1,2$ by quadratic characters, using the norm for the quadratic extension. Set $N_q=(n_1^2+n_2)/2-q$. This counts the Jacobian because the map from the second symmetric power to the degree-two Picard variety has one exceptional fibre, a projective line. Iterating addition of $D$ gives its exact reduction order $o_q$.

At odd good primes torsion injects into the reduction. Indeed the formal kernel is torsion-free by the formal logarithm on $q\mathbb Z_q$. The gcd of the checked orders is 16. The five finite ramification classes generate the full subgroup of order 16, with their sum zero. Write $D=mG+T_0$ for a generator modulo torsion. The nonzero direction below proves that $D$ has infinite order, so the assumed rank bound suffices.

For every odd prime $\ell$ dividing a sieve group order there is a good reduction $r$ with $v_\ell(o_r)=v_\ell(N_r)>0$. If $\ell\mid m$, the reduction of $G$ would have larger $\ell$-part than the group. For 2 we use a prime $r$ with $4\mid o_r$ and $v_2(N_r/o_r)=3$. Put $v=v_2(o_r)$. Every translate of $D$ by rational two-torsion still has order with 2-part $2^v$. A half of such a translate would generate a cyclic group of order divisible by $2^{v+1}$. Its intersection with the order-16 subgroup has size two, forcing $2^{v+4}\mid N_r$, a contradiction.

Thus $m$ is coprime to the lcm of the sieve group orders. Choose one integer $k$ with $km\equiv a$ modulo this lcm. A class $aG+T$ therefore reduces everywhere in the sieve to $kD+(T-kT_0)$ with the **same** torsion label. No full generator certificate is needed.

**Known residue discs.** At a sieve prime $q$, translate by an auxiliary degree-two Mumford divisor $(U,V)$ and compute the translate by $o_qD$ modulo $q^2$. The new polynomial is $U+qH$. All interpolation denominators are units and $U$ is separable modulo $q$. Each root $r$ moves by $-qH(r)/U'(r)$ modulo $q^2$. Pairing with $du/v,u\,du/v$ gives the direction $(a,b)$ of $o_qD$, the negatives of the linear coefficients of $H/V,uH/V$ modulo $(q,U)$. The program checks $a,b\ne0$ and $b-aw\ne0$ at every finite branch abscissa $w$. Thus $(b-au)\,du/v$ is nonvanishing at the eight known points, including infinity.

The logarithms of all rational classes lie on the line spanned by the logarithm of $o_qD$. If two distinct rational points shared a known disc, their Abel–Jacobi difference would have first nonzero direction tangent to the curve there. This follows by integrating the two regular differentials in a local parameter. The reduction of that tangent cannot be the computed line. This excludes a second rational point at every depth in each known disc.

**Other discs.** Label two-torsion by the empty set, the five singletons and the ten lexicographically ordered pairs of branch indices, starting at label 0. For every other point $P$ of the reduced curve, test each $[P-\infty]+T$ against the full list of multiples of $D$. This gives the pairs $(k\bmod o_q,T)$. With two primes only a common torsion label and equality of the residues modulo the gcd of their orders could survive. All intersections are empty. This completes the point determination.

The original product of the six entries is nonsquare. Each branch candidate fails at least one of the other five square tests. These rational checks include zero square roots.

## Reproduction

Run from this directory with Python 3.9 or later and assertions enabled. The first three commands use only the standard library. The JSON files contain the rational inputs and chosen primes. The corresponding logs record all local point constraints used in the short proof, the translated divisors, the directions and the index witnesses.

```sh
python3 verify.py original.json
python3 verify.py additional.json
python3 verify.py alternative.json
python3 archive.py ../sup
```

The last command takes the unpacked v1 supplement and a C++17 compiler. It first compares the C++ and Python implementations on all 95 row–prime occurrences and 35 full sieve sets of the short proofs, including both alternatives. The archive SHA-256 is `4c60d0bc0324a673504e4226d7ebb3bec9c03b198c35d44885a1f7cd47e1831c`. It reads data files only. The C++ implementation works in the opposite direction from the Python point enumeration. For each multiple of $D$ it tests which torsion translates have reduced degree at most one. For a degree-two representative $(U,V)$ disjoint from a two-point torsion divisor $(H,0)$, this is equivalent to $V$ being a scalar multiple of $H$ modulo $U$. Indeed the interpolant has degree at most two exactly then. Shared branch points and torsion representatives are handled by cancellation. A nonbranch point has no other translate by two-torsion on the curve, since $2P\sim2Q$ with $P\ne Q$ would force both points to ramify.

All 3,320 recorded projections match the regenerated sets, including 3,283 used in the final sieves. The complete cycles take 196,201,280 additions. Two extra reductions supply saturation witnesses outside the retained constraints, at 149 for 61 in S3295 and at 593 for 83 in S0576. Both normalized coefficients of the annihilator agree at all 23 published primes. The final trajectories agree, as do the diagnostic controls with 6, 80 and 96 extra classes in S3953, S1711 and S3295 respectively. Controls include the flagged primes as in the source. The proof uses only saturated reductions.

The translated computation and a polynomial norm cross-check adapt M. Aharodni's `directions.py` and `jet.py` from *Local and global obstructions to extending rational Diophantine sextuples*. The norm test is redundant for the proof. The first-order computation does not certify high-precision logarithm digits. The archive check reproduces the finite sieve and does not audit the geometry of the Cassels–Tate pairing. Tested with Python 3.14.2 and Apple Clang 21.0.0. This AI-assisted computational audit has no Lean formalization or independent human review.
