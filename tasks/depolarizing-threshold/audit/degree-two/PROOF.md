# The exact degree-two threshold on five qubits

Mikita Aharodni · 23 December 2026 · Revised 26 December 2026 · Research note for review

**Correction, 26 December.** The [Open Quantum Problems review of C11](https://openquantumproblems.com/p/C11) identified a missing Gram factor in the norm term of the original program. The corrected calculation gives $12/25$ in the local estimate and $1/250000$ in the stability inequality. The earlier $1/240000$ is unproved. The threshold and the characterization of equality are unchanged.

[Full derivation in Russian](README.md) · [Verification program](replay.py) · [Run log](logs/replay.log)

For the qubit depolarizing channel, consider [Goel's quadratic test](https://hexagonmath.org/pdf/2612.01781v1#page=17) with total nonidentity Pauli probability $q\in[0,3/4]$. Write $t=1-4q/3$, $T(X)=tX+(1-t)\operatorname{tr}(X)I/2$ and $\Phi=T^{\otimes5}$. For a unit input $u$, put $\rho=\Phi(uu^\dagger)$ and

$$
f_q(u,W)=\operatorname{tr}\rho(W^\dagger W+WW^\dagger)-2\|\Phi(W)u\|^2 .
$$

Subtracting a scalar from $W$ leaves the form unchanged. We allow all complex operators of Pauli degree at most two, with no restriction on the pure input. The operator can couple all ten pairs simultaneously. This is a 105-dimensional complex operator space after centering.

**Claim.** The supremum of $q$ allowing strict negativity in this class is $q_1=3(1-1/\sqrt2)/4$. At $q_1$, write $W_{ij}$ for the exact support component on the pair $ij$, including its identity factors on the three other sites. With $\sigma_A$ the *input* marginal on $A$, we obtain

$$
f_{q_1}(u,W)\ge \frac1{250000}\sum_{i<j}
(1-\operatorname{tr}\sigma_{ij}^2)\|W_{ij}\|_{\rm HS}^2 .
$$

A nonscalar equality operator exists at this endpoint precisely for inputs that factor across at least one of the 15 bipartitions. This leaves both the unrestricted five-use quadratic threshold and [C11](https://openquantumproblems.com/p/C11) open.

## Why the certificate proves the endpoint

Set $D=\sqrt2\,\Pi_1+\Pi_2$ with $\Pi_i$ the exact weight projections. Write $W=DV$. At each site take the row and column of $V$ and three input replicas, in that order. With $F,G$ running over the four local matrix units, form the block matrices

$$
 A_{FG}=T(F^\dagger G),\quad B_{FG}=T(GF^\dagger),\quad C_{FG}=T(F)^\dagger T(G).
$$

Append the identity on the last two replicas and conjugate the column leg by $J=iY$. Use the same change of basis on the vectorized operator and its projections. With $\xi=v(V)\otimes u^{\otimes3}$ and $K=D(A^{\otimes5}+B^{\otimes5}-2C^{\otimes5})D$, the expectation of $K$ on $\xi$ is exactly $f_{q_1}$. Tensor factors are grouped by site as needed.

Let $E$ impose the weight restriction and symmetry of the last two whole replicas, and $S$ impose the weights and symmetry of all three. Write $\Gamma_B$ for partial transpose on replicas in $B$ followed by conjugation by $J^{\otimes5}$ on each such replica. The first [data file](certificate.json.gz) supplies four positive semidefinite operators supported on $E$ with

$$
 SKS=S(X_0+\Gamma_{123} X_1+\Gamma_1 X_2+\Gamma_{23} X_3)S .
$$

On this product of replicas a transposed term amounts to testing the original positive operator with the selected copies of $u$ replaced by $J^{\otimes5}\bar u$ up to phase. Also $S\xi=\xi$. This proves nonnegativity.

For $t>1/\sqrt2$, use $u=|0\rangle\otimes v$ and $W=|1\rangle\langle0|\otimes I$ to get $1-2t^2<0$. For more noise, factor the channel through the endpoint channel and the channel $\Theta$ with multiplier $s=\sqrt2\,t<1$. The Schwarz inequality for $\Theta$ and the endpoint output floor $(2q_1/3)^5 I$ give

$$
 f_q(u,W)\ge f_{q_1}(u,\Theta W)+2(2q_1/3)^5(1-s^2)\|W\|_{\rm HS}^2
$$

for centered $W$. The degree restriction is preserved.

## Why mixed pair marginals cost a positive amount

The [second data file](pair.json) gives a two-site orthogonal projector $G$ of rank 316, supported on two operator triplets. Extend it to $G_{ij}$ with the scalar operator projector and the identity on the input legs on all other sites. The [pair check](rigidity.py) proves

$$
 X_2\succeq 10^{-4} E\Big(\sum_{i<j} G_{ij}\Big) E .
$$

The test vector for this term lies in $E$. The scalar projectors select the exact pair term of $V$, equal to that of $W$. Write $w$ for this pair vector using normalized spectator identities, so $\|w\|=\|W_{ij}\|_{\rm HS}$. Define

$$
 F(x,y,z)=\|G(w\otimes J^{\otimes2}\bar x\otimes y\otimes z)\|^2 .
$$

For any orthonormal $x,y$, the same program proves $F(x,x,x)+F(x,y,x)\ge(12/25)\|w\|^2$. Here is how the continuous quantifier is handled. The spin basis commutes with local rotations, so write $x=a/\sqrt\nu$ with $a=|00\rangle+r|11\rangle$, $0\le r\le1$ and $\nu=1+r^2$. Use $b=(|01\rangle,|10\rangle,|11\rangle-r|00\rangle)$ as a basis of $x^\perp$, with Gram matrix $P=\operatorname{diag}(1,1,\nu)$. Let the rows of $V_0$ be the real test vectors before $G$ for $F(a,a,a)$ as $w$ ranges over the nine products of local triplet basis vectors. Stack the analogous rows for $F(a,b_k,a)$ to form $V_1$. All nine Bernstein coefficients of the following degree-eight matrix polynomial are positive definite, by rational interpolation and integer sign checks.

$$
 25P\otimes(V_0 G V_0^T)+25\nu V_1G V_1^T-12P\otimes(V_0V_0^T).
$$

Here $V_0$ uses physical vectors, so $V_0V_0^T=\nu^3(D\otimes D)$ with $D=\operatorname{diag}(1,1,2)$ for the local triplets $|00\rangle,|11\rangle,|01\rangle+|10\rangle$. The program has already contracted the triplets into $G$ in its first two terms. It must restore their Gram matrix in the last term.

Testing on the tensor product of the coordinates of $y$ and $w$ and dividing by $\nu^3$ proves the assertion, including complex phases.

For eigenvalues $\lambda_a$ and eigenvectors $x_a$ of $\sigma_{ij}$, the expectation is the average of $F(x_a,x_b,x_c)$ over three independent samples. Keep $c=a$. For each $a$, match the diagonal contribution to the terms with $b\ne a$ up to their common available mass. This lower bounds the average by

$$
 \tfrac{12}{25}\|w\|^2\sum_a\lambda_a^2\min(\lambda_a,1-\lambda_a).
$$

With $p=\sum_a\lambda_a^2$, the sum is at least $p^2\ge(1-p)/12$ when every eigenvalue is at most $1/2$. Otherwise the largest eigenvalue $m$ alone contributes $m^2(1-m)\ge(1-p)/8$. This proves the claimed constant.

## Equality and the six-site consequence

If every cut is entangled, all pair terms must vanish at equality. For $W=\sum_i A_i^{(i)}$ with traceless single-site terms, the form at the endpoint is $\sum_i\operatorname{tr}(\sigma_i A_i A_i^\dagger)$. Every single-site marginal has full rank, forcing each term to vanish.

A pure single factor gives the one-site example above. For a pure pair in Schmidt coordinates proportional to $|00\rangle+r|11\rangle$, take $L=|1\rangle\langle0|$ and $Z=\operatorname{diag}(1,-1)$. An equality operator is

$$
 \sqrt2(1+r^2)(L\otimes I+rI\otimes L^T)+2r^2L\otimes Z-2rZ\otimes L^T .
$$

The [polynomial check](controls.py) verifies this formula. Tensoring with identities does not change the test value.

Disjoint operator supports have zero cross term, including on entangled inputs, by the product channel identity. The form on each connected component is evaluated in its input marginal, and positivity extends to mixed inputs by linearity. Therefore any degree-two violation at six uses for $q\ge q_1$ needs a connected interaction graph on all six sites, hence at least five nonzero pair terms.

## Reproduction and limitations

Run from this directory with CPython 3.12 and assertions enabled.

~~~sh
python -m pip install -r requirements.txt
python -B replay.py
~~~

The two calculations of the identity use local matrix units and real Pauli coordinates respectively. They agree on all 9,046 coefficients. The local spin multiplicities are 5, 4 and 1. In these coordinates the unnormalized matrix units differ from ordinary matrix units by a positive diagonal congruence. The sign checks use both 176 split blocks and 60 unsplit blocks. Each finds the exact rank and an integer compression of that rank with positive, strictly diagonally dominant Gram matrix. Floating point only proposes the compression. Both routes use the same local spin basis and FLINT.

The [optional rebuild](rebuild.py) runs the numerical search and exact reconstruction in a temporary directory, then checks the result. It needs C++17. The [log](logs/rebuild.log) records the comparison of the reconstructed data with the supplied files.

OpenAI Codex contributed substantially to the arguments, search, implementation, checks and writing. The two checkers are computational cross-checks. The mathematical argument has no external peer review or Lean formalization.
