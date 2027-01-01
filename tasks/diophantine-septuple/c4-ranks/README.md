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

OpenAI Codex assisted with the mathematics, computations, verification and writing. The two scripts were rerun from the downloaded supplement. The rStation report is automated. No independent expert review or Lean formalization is claimed.
