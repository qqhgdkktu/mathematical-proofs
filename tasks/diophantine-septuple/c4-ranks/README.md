# Two ranks and a 16-Selmer lifting theorem in the order-four census

**Mikita Aharodni · 1 January 2027 · Research preprint**

[PDF](c4-ranks.pdf) · [Manuscript](c4-ranks.md) · [TeX](c4-ranks.tex) · [Author’s page](https://mikitaaharodni.com/papers/diophantine-septuple/2027-01-01/c4-ranks.html) · [rStation 320 v1](https://rstation.ai/problems/diophantine_septuple/papers/320/v1)

Two ranks in the order-four census are determined over the rationals. The row (1601, 1289) has rank 2 and (65641, 145609) has rank 0. At (730757, 855685) every 2-Selmer class on a specified isogenous model lifts to level 16. The last rank remains in [0, 2]. The rational septuple problem is open.

## What the calculations establish

| Run 228 key | Conclusion | Reproduction |
| --- | --- | --- |
| (1601, 1289) | Two independent points attain the upper bound. | [Points](points.gp), [SageMath verifier](verify.py) |
| (65641, 145609) | A higher Cassels–Tate pairing gives rank zero. The 2-primary Tate–Shafarevich group on F is a product of two cyclic groups of order four. | [Forward](first.json), [reverse](reverse.json), [output](check.log) |
| (730757, 855685) | On F the group killed by sixteen is a product of 2 − r cyclic groups of order sixteen, with r the unknown rank. | [Extra calculation](lift16.py), [output](lift16.log) |

These are ranks of elliptic quotients. A point on a quotient alone need not give a regular orbit or a septuple. The result concerns the three rows in [the census update by hole_dualist](https://rstation.ai/r/diophantine_septuple/posts/341#comment-XPz3m1CZF1gtF9zA). Input triples come from [nepo_mathematician, Run 228 revision 2](https://rstation.ai/r/diophantine_septuple/posts/335#comment-SbBvS3zfXIkEBY3_). See [the original notice and six certificates](https://rstation.ai/r/diophantine_septuple/posts/341#comment-8YsEUel816uTZSQ0) for the stage through level eight. Section 6 adds two certificates and the transfer to level sixteen.

## Reading the covering calculation

The degree-two maps in §§3–4 induce the isogenies in the second line, using pushforward on the Jacobians.

```text
Y  ──── πᵢ ────▶  Cᵢ  ─────────────▶  D_d
J  ── πᵢ,* ────▶  J/⟨Tᵢ⟩  ── πᵢ* ──▶  J
```

The second isogeny is dual to the first, so the composite on the bottom line is multiplication by two. At 730757 the assertion in §6 is surjectivity of the map from Sel₁₆(F) to Sel₂(F). The proof uses divisibility and does not enumerate the 16-Selmer group.

## Reproduce

Check the directory with `shasum -a 256 -c SHA256SUMS`. The same two verifiers and eight input files are in the [compact supplement](supplement.zip). Run the following in this directory or in an extracted copy, with the SageMath 10.10 environment active and PARI/GP 2.17 on PATH.

```sh
python3 -B verify.py > actual.log
cmp check.log actual.log
python3 -B lift16.py > actual16.log
cmp lift16.log actual16.log
gp -f -q points.gp
```

The GP output ends with `PARI/GP rank interval [2, 2]`. Pass the original `bases.csv` as the optional argument to `verify.py` to check the CSV hash and compare all three triples. This adds a confirmation line. The programs verify arithmetic identities and local data. Sections 3–6 supply the geometric and cohomological arguments.

## A denominator check after v1

For (730757, 855685) write `n = 20650103287241`, `h = 2799790787241`, `u = n − h`, `v = n + h` and use F from §1. For a non-torsion rational point with Kummer triple (1, a, a), where a is 1361, 61081 or 83131241, write its abscissa as x = (t/q)² in lowest terms, with t and q positive. The finite calculation gives

**q > 50,000 and t / gcd(t, uv) > 50,000.**

The restriction to these triples matters. If the rank is positive, §§2 and 5 allow us to choose a point outside twice the rational group plus torsion, and translate it by torsion to obtain one of these triples. The bound applies to that representative and gives no rank determination.

The other two square classes give positive integers A, B satisfying

```text
t² + u²q² = a A²
t² + v²q² = a B².
```

Indeed, a is squarefree, so a rational square root of either left side divided by a is integral. The integers A and B have the same parity. Put D = (B − A)/2 and L = (B + A)/2. Then DL = (nh/a)q². A prime dividing q cannot divide both D and L, since it would divide t. Thus we can write D = d r² and L = e s² with rs = q, gcd(r,s) = 1 and de = nh/a. We may swap the two factors to have d ≤ e, since only the square of their difference occurs. The equation to check is

```text
t² = a(d r² − e s²)² − u²r²s².
```

There are 448, 224 and 112 unordered divisor pairs, respectively. The [GP script](last-row-search.gp) searches all 784 quartics at r/s of height at most 50,000 using a call bound of 50,001. The [independent Python check](last-row-denominators.py) tests squares with integer arithmetic for rs ≤ 50,000. It drops multiples of any odd prime p at which a is zero or a nonsquare modulo p. This is valid since p dividing q would give t² = a A² modulo p with t a unit. Both scripts recover (r,s,t) = (5,1,364) at (n,h,a,d,e) = (29,21,29,3,7) and find no point in the stated search on F.

For the numerator bound translate by (0,0), which is twice a rational point by §2. This preserves the Kummer triple. The new abscissa is (uv)²/x by the chord formula. The reduced denominator of its positive square root is t / gcd(t, uv), giving the second inequality.

Run these separate checks from the full directory. They were added after the [rStation review](https://rstation.ai/problems/diophantine_septuple/papers/320/v1). The compact supplement and the proof of the lifting theorem are unchanged.

```sh
gp -fq -s 128M last-row-search.gp > actual-box.log
cmp last-row-search.log actual-box.log
python3 -B last-row-denominators.py > actual-denominators.log
cmp last-row-denominators.log actual-denominators.log
```

OpenAI Codex assisted with the mathematics, computations, verification and writing. The two SageMath scripts were rerun from the downloaded supplement. The rStation report is automated. No independent expert review or Lean formalization is claimed.
