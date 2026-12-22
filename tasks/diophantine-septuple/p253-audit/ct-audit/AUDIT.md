# An independent check of the Cassels–Tate rank calculation for 23 sextuples

The 23 curves in Table 1 of [rStation 253 v1](https://rstation.ai/problems/diophantine_septuple/papers/253/v1) all give
$\dim \mathrm{Sel}_2=7$, $J(\mathbf Q)_{\rm tors}=J[2]$ of order 16, and a nonzero residual Cassels–Tate pairing. Thus **each Jacobian has rank one**. The two further certificates labelled S4106 and S3389 pass the same checks separately. The conclusions here concern the Jacobians. Identifying all rational points requires a further argument.

The [independent checker](audit.py) reads the supplied sextuples and certificates as data. It uses Python's standard library and imports no generator or upstream verifier code. The key distinction from a consistency replay is that it recognizes the covering and divisor classes, proves existence of a suitable real point, and recomputes the local products. The method is a computer-assisted mathematical verification using the cited theorems. It has no proof-assistant formalization.

## 1. Models, descent and torsion

Write $e_i=-1/x_i$ for the roots of $f(e)=s^2\prod_i(1+x_i e)$, with the supplied integral normalization. The checker verifies the roots, the constant and leading coefficients, and the change $w=d+a/(e-e_6)$ sending the first five roots to distinct integers $w_i$. The monic quintic $F_5(w)=\prod_i(w-w_i)$ satisfies $(e-e_6)^6F_5(w)=c f(e)$ for a nonzero constant by matching the roots. Evaluation at $e=0$ verifies that $c$ is a square. Let $T_i=[(w_i,0)-\infty]$ for $1\le i\le4$ and $D_0=[P_0-\infty]$ where $P_0$ lies over $e=0$.

For split descent we use the first four $w-w_i$ squareclasses. The fifth is fixed by the square norm. At a root the missing coordinate is $F'_5(w_i)$. For the descent set $S$, the code verifies primality and support of 2 and of every root difference. Outside $S$ good reduction and odd residue characteristic give the unramified local image. At each listed place the code rebuilds all witness images from abscissae, including the local square test. Their dimensions reach the full local dimensions $2,6,4$ at infinity, 2 and odd primes, respectively. These dimensions follow from the real components of a split genus-two Jacobian and the local index of multiplication by 2 with all 16 kernel points rational. For the real place one can also use the three real ovals and the resulting four components of the Jacobian.

The global dimension is computed as $\dim U+\dim V-\dim(U+V)$ in the direct sum of the local squareclass spaces. Here $U$ is the localization of four copies of the signed $S$-unit squareclasses, checked injective, and $V$ is the direct sum of the local images. All seven supplied vectors are tested for membership and independence. The first five are compared with the images of $T_1,\ldots,T_4,D_0$. Independently recomputed point counts over $\mathbf F_p$ and $\mathbf F_{p^2}$ give $\#J(\mathbf F_p)=(\#C(\mathbf F_p)^2+\#C(\mathbf F_{p^2}))/2-p$. For each row two good primes give gcd 16, and neither prime divides the other order. This excludes additional torsion by prime-to-residue-characteristic injection.

For the additional S3389 certificate the sixth dyadic witness uses $x=4z$ with $z^2+z+1=0$. After removing a power of 4 from $F_5(4z)$ the code verifies a unit square modulo 8 in the unramified quadratic extension. Hensel's inequality $3>2v_2(2)$ gives a square in the field. Taking the sum of the point and its conjugate, less $2\infty$, gives the five norms $w_i^2+4w_i+16$. This check is separate from the 23 original rows.

## 2. Recovering the covering

Use the conventions of [Fisher and Yan, §§2.2–2.6](https://arxiv.org/pdf/2306.06011). For each model let $G$ be the anti-diagonal matrix with entries 1 and $H$ its supplied quadratic Hessian divided by its scale. Each pencil $e_iG-H$ is checked to have a one-dimensional kernel spanned by $v_i$. These six roots already give the determinant identity since $\det G=-1$. Formula (32) recovers the six squareclasses, up to common scaling, as

$$
 \xi_i = \frac{v_i^{\mathsf T}Gv_i}{2\prod_{j\ne i}(e_i-e_j)}.
$$

The normalized classes $\xi_i/\xi_6$ are checked against the five descent coordinates. Indeed the character on the pair of branches $\{i,6\}$ is the product of those two coordinate characters. This normalization is also compatible with the quintic change of variable. Indeed $w-w_i$ is a constant multiple of $(e-e_i)/(e-e_6)$, so the two constant factors from a generic pair of points cancel modulo squares in formula (22). A rational Weierstrass point makes the canonical element in §2.3 trivial, so the sign of the norm square root introduces no ambiguity. Besides the primary model this test covers all eight supplied auxiliary models per original row.

From (17) form $B=\Lambda H\Lambda^{\mathsf T}$. The checker reconstructs the quartic $F$ from the indicated cofactor of $B$ and all 36 quartics in $N=-f_6\bigwedge^2 B$, where $f_6$ is the leading coefficient. In the notation of Remark 2.3 the odd coordinates are scaled by $f_6$, hence $z_i z_j=N_{ij}$. By §2.6, $F=0$ is the Kummer quotient of the identified covering $X=J_\epsilon$ with involution $\iota$.

As a cross-check, for each of the 92 recorded auxiliary points the corresponding $B$ has rank two and a nonzero diagonal entry of $N$ is a rational square. A nonzero column of $N$ gives its desingularized Kummer coordinate. Its projections onto the six eigenspaces, computed with $G$, vanish exactly at branches $i,6$. In the split coordinates of (24) these are exactly the vanishing evaluations of the Mumford quadratic, giving the image $T_i$. The 92 target matrices are compared projectively with $A_i^{-1}A_6$ from (19) and Remark 2.12. These cross-checks are dispensable for the next argument.

## 3. Identifying the divisor by its norm

Here is a direct alternative to reconstructing twisted addition. On $X$ each numerator $L=E(x)+v^{\mathsf T}z$ is a section of the pullback of $\mathcal O(2)$ from the Kummer quartic. In each of the sixteen cases per curve the checker proves the polynomial identity

$$
 E^2-v^{\mathsf T}Nv=kq^2+tF,\qquad k\ne0,
$$

and shows that $E,q,F$ have no common curve. For the latter test it sets $x_0=0$ and multiplies the three restrictions by all monomials of complementary degrees $4,4,2$. Their span in degree six has rank 28 modulo $1\,000\,000\,007$, the dimension of all ternary sextics. Thus it has full rank in characteristic zero and no common projective zero on that plane. Every projective curve in three-space meets the plane.

The finite quotient map $X\to K_\epsilon$ now precludes a common prime divisor of $L$ and $\iota L$. Such a divisor would map to a curve in $E=q=F=0$. Therefore every component of $\mathrm{div}(L)$ has even multiplicity by the norm identity. With $f_L=L/x_0^2$ and $g=q/x_0^2$ we obtain

$$
 \mathrm{div}(f_L)=2D,\qquad f_L\,\iota^*f_L=k g^2.
$$

The class of $D$ corresponds to some $T\in J[2]$ under the principal polarization and geometric trivialization, since the Néron–Severi group of an abelian variety is torsion-free.

**Norm character lemma.** The quadratic character of $k$ is $\sigma\mapsto e_2(\epsilon_\sigma,T)$.

**Proof.** Write $P:J_{\overline{\mathbf Q}}\to X_{\overline{\mathbf Q}}$ for the inverse trivialization, so $P^\sigma(u)=P(u+\epsilon_\sigma)$ and $\iota P(u)=P(-u)$. The pullback of $P^*D$ by $[2]$ is principal. Choose $h$ with $h(u)^2=f_L(P(2u))$ by adjusting a constant. By the divisor definition of the Weil pairing, $h(u+A)/h(u)=e_2(A,T)$ for $A\in J[2]$ (see [Milne, Weil pairings](https://www.jmilne.org/math/xnotes/AVs.pdf#page=29)). In the function field the expression

$$
 C=\frac{h(u)h(-u)}{g(P(2u))}
$$

has square $k$, hence is constant. Choose $R$ with $2R=\epsilon_\sigma$. Then $h^\sigma(u)=\pm h(u+R)$ with a single sign, which cancels in the product. Comparing $C^\sigma$ with $C$ evaluated at $u+R$ leaves exactly $h(-u+R)/h(-u-R)=e_2(\epsilon_\sigma,T)$. This proves the lemma.

In every audited row all 15 nonempty products of the first four coordinates of $\epsilon$ are nonsquares. Thus $T\mapsto e_2(\epsilon,T)$ is injective. For each of the four hyperplanes, $k_i$ has exactly the squareclass of the $i$-th coordinate of $\epsilon$. The lemma identifies the half-divisor class as $T_i$. This argument would need an extra test if the four quadratic characters were dependent.

## 4. Local evaluation and rank

The Weil matrix in the basis $T_i$ has zero diagonal and ones off it over $\mathbf F_2$, hence is its own inverse. Thus the coefficient characters of a target with descent coordinates $a_j$ are $b_i=\prod_{j\ne i,\ j\le4}a_j$ modulo squares. The cocycle argument in [Yan, Lemma 3.1 and Theorem 3.3](https://arxiv.org/pdf/2109.08258) now computes the pairing as the product of $(f_{L_i},b_i)_v$. Equivalently, one can pass to a symplectic basis by multiplying functions for sums of torsion labels. Changes of divisor representative contribute a square and a rational constant, harmless by reciprocity.

* **Finite places.** At the supplied affine center the code checks $v(F)>2v(\partial F)$ in the indicated coordinate. Write $\delta=v(F)-v(\partial F)$. The true point differs by $O(p^\delta)$. Let $n$ be the chosen column of $N$ and $\eta$ the sum of $\delta$ and the minimum coefficient valuation in that column. Its entries vary by $O(p^\eta)$. A fresh square root approximation $r$ for the diagonal entry $n_j$ is computed to 100 unit digits. Put $b=v(r)$, $d=v(2)$, $m=\min(v(r^2-n_j),\eta)$. The tests $m>2(b+d)$ and $D=m-b-d>b+2d$ give a lifted root within $O(p^D)$ and a stable squareclass. For each sign the numerator $rE\pm v^{\mathsf T}n$ has error valuation at least $\min(b+\delta,v_p(E)+D,\eta)$ since $E$ and the vector coefficients are integral. Its excess above the numerator valuation plus $2d$ is checked positive. Division by $r$ gives the required squareclass. A nonzero affine coordinate can always replace $x_0$ in the denominator modulo squares. If $x_0$ vanishes one can perturb within the smooth local neighborhood since the nonzero evaluations are locally constant in squareclasses.
* **Real place.** A new line $(1,a,b,t)$ is found for each curve. Opposite signs of $F$ at rational endpoints give a root between them, with $N_{00}>0$ throughout by interval evaluation. Every $q$ is bounded away from zero there. For $k>0$ the two values have the sign of $E$. For $k<0$ their signs are those of $\pm v^{\mathsf T}N_{*,0}$. These signs are proved by rational interval arithmetic on the same segment. No archived real witness box or floating-point approximation is needed.
* **Other primes.** The code checks all required support factors, including $2f_6$, root denominators and differences, model and quartic scales, target characters and norm scalars. At an omitted prime the good-reduction argument of [Fisher–Yan, Theorem 4.4](https://arxiv.org/pdf/2306.06011#page=36) applies as in [rStation 110, Appendix B](https://rstation.ai/problems/diophantine_septuple/papers/110). Each primitive $q$ reduces to a nonzero quadratic on the geometrically integral quartic. In a sufficiently large unramified odd-degree extension there is a smooth liftable point avoiding the nodes, the coordinate hyperplane and all four quadratics. Both integral numerators are units there by their product identity. The unit Hilbert symbols are trivial. Local evaluation is independent of the point because the target is locally a Kummer class. Restriction multiplies the 2-torsion invariant by an odd number, proving triviality in the base field.

The product with $\epsilon_1$ on the left is $+1$ on $T_1,\ldots,T_4,D_0,\epsilon_1$ and $-1$ on $\epsilon_2$. Both sheets agree locally, and all four hyperplanes agree globally. The curve has a rational Weierstrass point, so its theta divisor can be chosen rational and [Poonen–Stoll, Corollary 7](https://arxiv.org/pdf/math/9911267#page=14) gives alternation. Together with the five independent rational classes in the radical this forces pairing rank 2. In particular $4+\mathrm{rank}\,J(\mathbf Q)\le7-2=5$, while the independent image of $D_0$ supplies the opposite bound. Finiteness of the Tate–Shafarevich group is unnecessary.

**Corollary for all 25 Jacobians.** Put $A=\mathrm{Sha}(J/\mathbf Q)$. For every $m\ge1$,

$$
 A[2^\infty]\simeq(\mathbf Z/2)^2,\qquad
 \mathrm{Sel}_{2^m}(J/\mathbf Q)\simeq\mathbf Z/2^m\oplus(\mathbf Z/2)^6.
$$

Indeed $A[2]$ has dimension two by the Kummer exact sequence. Its pairing is nondegenerate by the rank calculation. An element $x$ of order four would give a nonzero $2x\in A[2]$ orthogonal to every $y\in A[2]$, since $\langle 2x,y\rangle=\langle x,2y\rangle=0$. Hence $A[2^m]=A[2]$. Under $J[2]\hookrightarrow J[2^m]$ the two residual Selmer classes still map to a basis of $A[2^m]$ by naturality of the Kummer sequences. Their images have order two, so they split the surjection onto this group. Its kernel is $J(\mathbf Q)/2^m J(\mathbf Q)\simeq\mathbf Z/2^m\oplus(\mathbf Z/2)^4$. This leaves the odd-primary part of $A$ undetermined.

## 5. Reproduction and limits

Run these commands from this directory. The reduced data in `../sup` suffice for the first three commands. For the table, generator and retry commands replace `../sup` by the path to the complete unpacked v1 supplement. The first three need Python 3.10 or later with assertions enabled. Commands two and three also require `S4106-retry.json`, `S4106-retry_data.json`, `S3389-retry.json` and `S3389-retry_data.json` in the parent directory. The last command imports the trusted upstream verifier. Supply the original Markdown as the last argument.

~~~sh
python3 -B audit.py ../sup
python3 -B audit.py ../sup --extra ..
python3 -B controls.py ../sup ..
python3 -B table.py ../sup /path/to/253.md
~~~

[Audit log](audit.log) records all 368 sections and 604 finite places counted across the 23 curves, with 135,296 finite and 5,152 real single-symbol evaluations, including both sheets and all seven targets. [The additional log](extra.log) covers the 32 sections and 45 finite places for S4106 and S3389. The reported minimum excess uses the error estimate in §4 and is measured in valuation steps. Its minimum of 31 in the first log is sufficient for stability and uses a different bound from the upstream 32-step minimum.

[Table comparison](table.log) matches the upstream check counts and margins in all 23 rows. Table 2's “CT sup.” column is the descent support in every row. There are 576 such occurrences, versus 604 actual CT evaluations at finite places. Nineteen rows use one to three more primes, with actual support sizes 21–31. On S3953, S2252, S3503, S0576, S0247 and S1699, omitting those extra primes would change the residual sign for hyperplane zero. All 28 additional occurrences divide the leading coefficient of the respective integral sextic. The archived computation includes them.

The [negative controls](controls.log) reject a determinant-compatible model with a different class, a misplaced torsion label, a common quadratic factor, an omitted support prime, a reversed finite contribution and a false quadratic witness.

Two temporary copies of S0202 test the scope of the upstream checker. In the first we replaced the primary model by an auxiliary model for a different Selmer class and updated the model and companion hashes. In the second we replaced a nontrivial translation by the identity and updated the companion hash. The identity passes the shape and scalar-square checks. The upstream checker accepted both copies. The geometric tests in `recover` and `check_translation` rejected the respective substitutions. The unmodified archive passed. The proof of the divisor labels in §3 does not depend on the auxiliary matrix.

The [generator run](regenerate.log) starts from the entries in the 23 rows only. Its output is compared with the archived companion bytes and with all summary fields except the environment. This separate experiment used Python 3.13.18, SymPy 1.14.0, gmpy2 2.3.2, cypari2 2.2.9 and mpmath 1.4.1. The first run reproduced 21 certificates. The upstream CLI returned exit code 3 on S2897 and S0247, so this command returned a nonzero status.

~~~sh
python3 -B regenerate.py ../sup
~~~

For S2897 the [diagnostic run](retry.log) located the failure in the upstream real-pivot comparison at local.py line 995. An uncertain interval comparison raises ValueError under mpmath 1.4.1, while [the earlier implementation](https://github.com/mpmath/mpmath/blob/1.3.0/mpmath/libmp/libmpi.py#L43-L57) returns an indeterminate value, allowing the search to continue. [Separate reruns](retry13.log) used [mpmath 1.3.0](https://pypi.org/project/mpmath/1.3.0/) loaded only in those processes. The following commands assume that version is on the Python import path. The optional GMP flag changes the exact rational backend inside LLL Gram reduction only.

~~~sh
python3 -B retry.py ../sup S2897
python3 -B retry.py ../sup S0247 --gmp
~~~

Combining the initial run and these two retries gives 23 byte-for-byte matches of the companion files and 23 matches of the summary data apart from the environment. The S0247 retry changed both the interval package and the LLL backend. It does not isolate the cause of the original failure.

The [supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_253/versions/1/supplement) has SHA-256 4c60d0bc0324a673504e4226d7ebb3bec9c03b198c35d44885a1f7cd47e1831c. Its certificate archive has SHA-256 1dce67ed03811b13a1d8bb1b2afe6e7be4bc8069702e85fa52272bf9c3e34dcb.

