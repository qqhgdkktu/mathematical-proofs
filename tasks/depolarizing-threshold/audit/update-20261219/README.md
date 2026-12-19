# How close is the five-use quadratic threshold to the three-use value?

Mikita Aharodni · 19 December 2026 · [C11 research notes](../../README.md) · Computer-assisted result for technical review

[Full proof in Russian (PDF)](../../reports/local-bounds-ru.pdf) · [Markdown](proof-ru.md) · [Offline HTML](note.html) · [Exact certificate](upper/certificate.json) · [Run the checks](#reproduction)

For the qubit depolarizing channel, the **quadratic test** with unrestricted complex inputs and operators satisfies

$$
q_3=q_4=0.22139222157712458\ldots \ \le q_5 < \frac{221557}{1000000}.
$$

The latest upper endpoint leaves a gap smaller than 0.000165 in total Pauli error probability. The [original five-use preprint](../../reports/five-use-en.pdf) gave 0.221702 and the [first supplement](../update-20261216/) gave 0.221570. Each certificate has its own inputs and verifier. We retain both earlier versions so the reported bounds can be checked separately.

The equality $q_5=q_3$, a possible improvement $q_6>q_3$ and the unrestricted quantum capacity threshold in [Open Quantum Problems C11](https://openquantumproblems.com/p/C11) remain open. The bound on $q_5$ gives no upper bound on quantum capacity.

## Which inequality is certified?

Let $q\in[0,3/4]$ be the total probability of a nonidentity Pauli error. Write $T_q(X)=tX+(1-t)\operatorname{tr}(X)I/2$ with $t=1-4q/3$, and $\Phi=T_q^{\otimes n}$. For a unit vector $u$, define $q(u)$ as the supremum of noise levels for which some complex operator $W$ gives

$$
f_q(u,W)=u^\dagger \big[\Phi(W^\dagger W+WW^\dagger)-2\Phi(W)^\dagger\Phi(W)\big]u<0 .
$$

Then $q_n$ is the supremum over inputs $u$. See [Goel's quadratic criterion](https://hexagonmath.org/pdf/2612.01781v1#page=15) and the earlier [three-use](../../paper/unrestricted.tex) and [four-use](../../paper/four-use.tex) arguments.

**Why the upper bound is strict.** Remove the scalar part of $W$ and normalize its Frobenius norm. At a global minimum on the two unit spheres, both stationarity equations hold. Two input corrections vanish. Four Pauli-weight corrections multiply the minimum by a strictly positive factor. The integer certificate proves positivity of the corrected form on the whole domain. Thus the original minimum is positive at the stated rational endpoint. Compactness gives a small open interval of positivity around it, and additional depolarizing noise preserves nonnegativity. Section 2 of the [proof](proof-ru.md) gives the coefficients, the tensor identity and the sign argument.

[One verifier](upper/verify.py) certifies 84 blocks in 224 pieces, of maximum order 558. [The other](upper/alternate.py) reconstructs the local data from Pauli errors and recomputes 175,590 coefficients in a different contraction order. They share the spin basis and some code. Both must produce this SHA-256 digest of the reconstructed residual $P$.

```text
ed95792588b6aad8adf1cc3bc4a2acf705b158deafd448589c1e0d9af8560fac
```

## Local estimates for a fixed input

Let $a$ be the normalized critical triple in section 1 of the proof. Let $\mathcal M_n$ consist of products $a\otimes b$ with any pure unit vector on the remaining sites, including all site permutations, local unitaries and global phases. Put $d=\operatorname{dist}(u,\mathcal M_n)$ in Euclidean norm. In the following two regions,

$$
\frac{d^2}{40000}\ \le\ q_3-q(u)\ \le\ \frac{d^2}{2}.
$$

| Uses | Where both estimates apply | Additional scope |
| --- | --- | --- |
| 5 | $d\le 1/2300$ | At $q_3$, nonnegativity for every $W$ extends to $d\le 1/2250$. |
| 6 | Distance from $u$ to the orbit of $a\otimes a$ is at most $1/5000$. | The $d$ in the inequality still measures distance to the larger set $\mathcal M_6$. |

The two distances matter. Varying just one triple in a product can leave the other triple intact, so the loss can still be zero. The upper estimate on the loss holds for every $n\ge3$ when $d\le 1/2300$, by extending the three-site operator with the identity. Sections 3–6 explain the normal directions, remainder bounds and conversion from defect to threshold.

## What happened in the six-use search?

The search used 240 starts and saved three stages per start. Of the 720 records, 16 had a negative value in at least one of two floating-point scores. The magnitude never exceeded $7.78\times10^{-16}$. [Interval verification](six/nearzero.py) ruled out a violation at $q_3$ for **every** $W$ at each of those 16 stored inputs. The other records received numerical checks only. The finite search found no improvement and does not settle the six-use problem.

## Reproduction

Run from the repository root with a C++17 compiler named `c++` supporting `__int128`. The tested environment used CPython 3.12.12, NumPy 2.3.5, SciPy 1.16.3 and python-flint 0.9.0. Keep assertions enabled. After the dependencies are installed, the checks run offline.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
cd tasks/depolarizing-threshold/audit/update-20261219
python -m pip install -r requirements.txt
python -B check.py
```

Check the exit code and the final line `Selected checks complete`. With no arguments the [driver](check.py) runs every row in order. To run just one row, for example, use `python -B check.py upper`.

| Argument | Scope | Expected output includes |
| --- | --- | --- |
| `hashes` | Files in [SHA256SUMS](SHA256SUMS) | `Manifest OK` |
| `upper` | Integer certificate and alternative reconstruction | `BOTH EXACT CHECKS PASS` |
| `local` | Two five-site normal estimates, margins, dense controls and six-site checks | `LOCAL FIVE MARGINS PASS` and `DIRECT CHECK PASS` |
| `numerical` | Replay of saved states, then rigorous checks of the 16 negative scores | `NUMERICAL REPLAY PASS` and `ALL NEGATIVE FLOAT SCORES EXCLUDED 16` |

[Upper](upper.log), [local](local.log) and [search](numerical.log) logs record reference runs. Section 9 describes how to repeat the optional searches in a separate copy. These write intermediate files and may follow different floating-point trajectories. The proof checks use the saved certificate and inputs. To read the HTML offline, download the raw file and open it in a browser. The [build instructions](../../paper/README.md) cover the HTML and PDF.

Mikita Aharodni directed the project. OpenAI Codex contributed to the derivations, search, checks and writing. The scripts audit finite steps of the written argument. The new results have no external peer review or Lean formalization. [Earlier Lean coverage](../../README.md#lean-statements-and-scope) applies only to the statements listed there.
