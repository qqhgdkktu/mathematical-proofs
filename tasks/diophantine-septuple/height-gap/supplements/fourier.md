# Quadratic character bounds and seven rational centres

Let $4\le n\le6$. For distinct nonzero rationals $t_1,\ldots,t_n$, suppose that
$z\in\mathbb Q^\times$ and $1+t_i z=y_i^2$ with $y_i\in\mathbb Q_{\ge0}$.
Write $t_i=c b_i/q$ with $c,q$ positive integers and $(b_i)$ a primitive integral vector. Put
$$
 w=\frac{cz}{4q}=\frac{A}{R^2},\qquad \gcd(A,R)=1,\quad R>0,\qquad
 H=\max(|A|,R^2),\quad B=\max_i|b_i|,\quad K\ge64(B+1),\quad h=\log_K H .
$$
Here and below $\mathcal H(x)$ denotes the maximum of the absolute numerator and positive denominator of a reduced rational number $x$.

The denominator of $4w$ is a square. At a prime dividing that denominator, choose a unit $b_i$ by primitivity. The valuation of $1+4b_iw$ is then the negative of the denominator exponent and must be even. If the reduced numerator of $4w$ is even, its denominator is odd. Using an odd $b_i$, the square of a 2-adic unit is $1\bmod8$, so this numerator is divisible by 8. Dividing $4w$ by 4 therefore preserves the square-denominator property in all cases. Also $R y_i$ is integral.

For each $p^e\parallel |A|$ let $s(p)\in\{\pm1\}^n$ be the sign vector such that
$$
 y_i=s_i(p)(1+4b_iw)^{1/2}
$$
in $\mathbb Q_p$, where the series has constant coefficient one. Its coefficient in degree $j\ge1$ is $2(-1)^{j-1}b_i^j\operatorname{Cat}_{j-1}$, with $\operatorname{Cat}_k=\binom{2k}k/(k+1)$. The series is integral and converges at $w$ for $p\mid A$. It is $1\bmod p$ for odd $p$ and $1\bmod4$ for $p=2$. These congruences distinguish its two signs even at 2. A zero $y_i$ precludes any prime divisor of $A$.

Give $p^e$ to $s(p)$ and give $H/|A|$ to the all-positive sign vector. Let $M_s$ be the product assigned to $s$, with empty product one. Then $\prod_s M_s=H$.

## 1. Statement

**Theorem 1.** Suppose $h\ge256$. For every $s$,
$$
 \left|\log_K M_s-\frac{h}{2^n}\right|
 \le L_n\sqrt h+C_n,\qquad
 L_n=\frac{N_1/\sqrt2+N_2}{2^{n-1}},\quad
 C_n=\frac{(9/8)N_0+(33/64)(N_1+N_2)}{2^{n-1}},
 \tag{1}
$$
where $N_g=\binom n{2g+1}+\binom n{2g+2}$, treating out-of-range binomial coefficients as zero. In particular
$$
 \left|\log_K M_s-\frac h{64}\right|
 \le \frac{35/\sqrt2+7}{32}\sqrt h+\frac{1449}{1024}
 <\sqrt h+\frac32\qquad(n=6).
 \tag{2}
$$
The following sufficient integer thresholds on $h$ include the hypothesis $h\ge256$. Each column gives a strict bound simultaneously for all sign vectors.

| $n$ | $(N_0,N_1,N_2)$ | $M_s>1$ | $M_s>K$ | $M_s>K^2$ |
|---:|:---:|---:|---:|---:|
| 4 | (10,5,0) | 256 | 256 | 256 |
| 5 | (15,15,1) | 636 | 694 | 750 |
| 6 | (21,35,7) | 4212 | 4336 | 4459 |

For example, $h\ge4212$ for six roots implies at least 63 distinct prime divisors of $A$. The all-positive label could receive only the real weight. The first six-root threshold uses the exact constants in (2). Replacing $1449/1024$ by $3/2$ while retaining the exact coefficient of $\sqrt h$ gives the weaker sufficient threshold 4222.

## 2. The two sheets of each character

For nonempty $S\subseteq\{1,\ldots,n\}$ define $\chi_S(s)=\prod_{i\in S}s_i$ and
$$
 M_{S,\sigma}=\prod_{\chi_S(s)=\sigma}M_s,\qquad
 f(x)=\prod_{i\in S}(1+4b_ix),\qquad Y^2=f(x).
$$
Take the smooth projective model $C$ of this last equation. The function $x$ induces a double cover $\pi$ of the projective line, with $\deg f$ distinct finite branch values and an extra branch value at infinity for odd degree. Riemann–Hurwitz gives $g=\lfloor(|S|-1)/2\rfloor$. Write $D_\infty=\pi^*(\infty)$, $P=(w,\prod_{i\in S}y_i)$, $Q=(0,\sigma)$ and $Q'=(0,-\sigma)$. Then $Q+Q'\sim D_\infty$. The point $P$ is distinct from both $Q$ and $Q'$. The argument includes a finite branch point $P$.

**Choice of a divisor.** Assume $g=1$ or $2$. Put $m=2d-g$ and $D_d=dD_\infty-mQ$, of degree $g$. Among any $g+1$ consecutive integers $d$, there is one for which $\ell(D_d)=1$ and the unique effective divisor in $|D_d|$ avoids $P$.

Indeed Riemann–Roch gives $\ell(D_d)\ge1$ and $D_{d+1}-D_d\sim Q'-Q$. In genus one each class has a unique effective representative. The representatives cannot both equal $P$ at two consecutive indices, as distinct points on a curve of positive genus cannot be linearly equivalent.

In genus two, $\ell(D_d)=1$ except for the canonical class, which has dimension two by Riemann–Roch. The canonical class equals the fibre class $D_\infty$ because the latter has degree two and has at least two independent sections. Its complete linear system consists precisely of fibres. If one of the three classes is canonical, an adjacent class within the three is represented by $2Q$ or $2Q'$. These divisors are noncanonical since $Q,Q'$ are unramified, and avoid $P$. Otherwise, if all three effective representatives contain $P$, write them as $P+T_j$. Consecutive representatives give
$$
 T_{j+1}+Q\sim T_j+Q'.
$$
If the divisors are equal, $T_j=Q$ and $T_{j+1}=Q'$. If distinct, both belong to the canonical class, hence both are fibres, giving exactly the same conclusion. This is impossible for two consecutive transitions. The argument may be made over an algebraic closure, and the linear systems used below are defined over $\mathbb Q$.

Let $t=\sqrt{2gh}$. Choose $g+1$ consecutive values of $d$ whose $m$ values are centred as close to $t$ as possible. Their midpoint is at distance at most one from $t$. The preceding argument gives a good $m$ with $|m-t|\le g+1$ and $m\ge16$ since $h\ge256$.

**Integral sections.** A basis of $L(dD_\infty)$ consists of
$$
 x^j\ (0\le j\le d),\qquad x^jY\ (0\le j\le d-g-1).
$$
The pole orders give membership, $1$ and $Y$ are independent over $\mathbb Q(x)$, and the count $m+1$ agrees with Riemann–Roch. In these columns impose vanishing to order at least $m$ at $Q$, using the first $m$ Taylor coefficients at zero with $Y=\sigma f^{1/2}$. The resulting integral matrix has rank $m$ because $\ell(D_d)=1$. Its signed maximal minors give a nonzero section $F$ with $F(P)\ne0$.

For a column with exponent $j$, the coefficient in row $i$ (starting at zero) vanishes for $i<j$ and otherwise has absolute value at most $(24B)^{i-j}$. Indeed each individual series has coefficient of degree $k$ at most $(4B)^k$ in magnitude, and there are at most $6^k$ weak compositions of $k$ into at most six parts. In the minor deleting this column, every nonzero determinant term has total exponent
$$
 a+j,\qquad
 a=\frac{m(m-1)}2-\frac{d(d+1)}2-\frac{(d-g-1)(d-g)}2
   =\frac{m^2-2m-g(g+2)}4 .
$$
The coefficient attached to that column in $F$ is thus at most $m!(24B)^{a+j}$ in magnitude.

Put $W(x)=\max(1,K|x|)$. For complex $x$ on either sheet,
$$
 |Y|\le(17/16)^3 W(x)^{g+1}<2W(x)^{g+1},
 \qquad |F(x,Y)|\le 2(m+1)m!(24B)^a W(x)^d\le K^a W(x)^d .
 \tag{3}
$$
For the first inequality use $1+4B|x|\le(17/16)W(x)$. For the last, $2(m+1)m!\le2^{(m^2-2m-8)/4}\le2^a$ for $m\ge16$. At $m=16$ this is a direct integer comparison. In the induction step the two sides of the first comparison grow by factors $m+2$ and $2^{(2m-1)/4}$ respectively, with the latter larger for all $m\ge16$. Also $48B\le K$.

**Local and real estimates.** Write $U$ for the product of the finite weights contributing to $M_{S,\sigma}$ and $V$ for its real factor (one if absent). The integer $I=R^{2d}F(P)$ is nonzero. Its integrality follows from $Ry_i\in\mathbb Z$ and $2j+|S|\le2d$ for each term $x^jY$. At primes contributing to $U$ the chosen Taylor series agrees with the point, and $p\nmid R$. Its first $m$ coefficients vanish, hence $U^m\mid I$.

When $\sigma=-1$, $V=1$ and (3) implies $|F(P)|\le K^{a+m}\max(1,|w|)^d$ since $m\ge d$. When $\sigma=1$, $V^{-1}=\min(1,|w|)$. For $|w|\ge1/K$ one has
$$
 W(w)^d\le K^m\max(1,|w|)^d\min(1,|w|)^m .
$$
For $|w|<1/K$, the analytic branch through $(0,1)$ is defined on a neighbourhood of the closed disk of radius $1/K$ and agrees with the nonnegative real root on its real diameter. Apply the maximum modulus principle to $F/x^m$ on this branch, using (3) on the boundary. In both signs we obtain
$$
 M_{S,\sigma}^{\,m}=(UV)^m\le H^d K^{a+m}.
$$
Consequently,
$$
 \log_K M_{S,\sigma}-\frac h2
 \le \frac{gh}{2m}+\frac m4+\frac12-\frac{g(g+2)}{4m}
 =\frac t2+\frac12+\frac{(m-t)^2-g(g+2)}{4m}
 \le\sqrt{\frac{gh}{2}}+\frac{33}{64}.
 \tag{4}
$$
The same upper bound for the other sign gives a two-sided estimate because $M_{S,+}M_{S,-}=H$.

**Genus zero.** Write $f(x)=(1+4u x)(1+4v x)$ with $u\ne v$, allowing $v=0$ in degree one. Take $F=\sigma Y-1-2(u+v)x$ with $d=1,m=2$. Its norm to the $x$-line is $4(u-v)^2 x^2$, so $F(P)\ne0$, and $F$ has order two at $Q$. The bound $|F|\le3 W(x)$ follows from the triangle inequality. The same divisibility and disk argument yields $M_{S,\sigma}^2\le3K^2 H$, hence
$$
 \left|\log_K M_{S,\sigma}-\frac h2\right|\le1+\frac{\log_K 3}{2}\le\frac98 .
 \tag{5}
$$
The final numerical inequality uses $K\ge81$.

**Inversion.** Orthogonality of the sign characters gives
$$
 \log_K M_s-\frac{h}{2^n}
 =2^{1-n}\sum_{S\ne\varnothing}\chi_S(s)
     \left(\log_K M_{S,+}-\frac h2\right).
$$
Counting the sets of each genus and using (4) and (5) proves (1). For $e=0,1,2$ the sufficient strict inequality in the table is $h/2^n>L_n\sqrt h+C_n+e$. It holds above the larger root in $\sqrt h$. The accompanying integer checks certify each stated threshold, with the floor $h\ge256$.

## 3. Using the fifteen original pair conditions

Suppose now that $t_1,\ldots,t_6$ are a rational Diophantine sextuple, so every $1+t_i t_j$ for $i\ne j$ is a rational square, possibly zero. Let $z$ extend it, with $z$ nonzero and distinct from all six entries. Define $a_0=0$ and $a_j=t_j$ for $1\le j\le6$. Write $a_j=p_j/q_j$ in lowest terms, $q_j>0$, and let $T=\max(2,\mathcal H(t_1),\ldots,\mathcal H(t_6))$.

**Theorem 2.** If
$$
 \mathcal H(z)\ \ge\ (128T^6)^{4460},
 \tag{6}
$$
then the union of the prime divisors of the seven reduced numerators of $z-a_j$ contains at least **249** distinct primes when all fifteen old radicands are nonzero and at least **217** if one is zero. Each counted prime can be assigned a unique centre at which $z$ is strictly closer than the separation from every other centre in the corresponding $p$-adic metric.

**Proof.** At centre $a_j$ take $i\in\{1,\ldots,6\}$ with $i\ne j$ and $1+t_i a_j\ne0$. For each such $i$,
$$
 1+\lambda_{ij}(z-a_j)=\frac{1+t_i z}{1+t_i a_j},
 \qquad
 \lambda_{ij}=\frac{t_i}{1+t_i a_j}=\frac{p_i q_j}{q_i q_j+p_i p_j}.
 \tag{7}
$$
The right side is a rational square by the hypotheses. The slopes are distinct and nonzero since the fractional linear transformation is injective off its pole. A pair with product $-1$ must consist of the least and greatest entries of the sextuple. Indeed a more negative or more positive extreme would make the product less than $-1$. There is therefore at most one such pair. The number $n_j$ of retained slopes is six at zero and five at each other centre except that the two endpoints of a zero pair have four each.

For precision define $Q_j=\prod_i|q_i q_j+p_i p_j|$ over the retained indices. Let $c_j$ be the positive gcd of the integers $Q_j\lambda_{ij}$ and put $b_{ij}=Q_j\lambda_{ij}/c_j$. Define
$$
 w_j=\frac{c_j(z-a_j)}{4Q_j},\qquad
 D_j=c_j\prod_{0\le k\le6,\ k\ne j}|p_jq_k-p_kq_j|.
 \tag{8}
$$
The single-centre theorem applies to these primitive slopes and $z-a_j$. In fact it suffices to check, centre by centre, that
$$
 h_j=\log_{K_j}\mathcal H(w_j)\ge256,\qquad
 \frac{h_j}{2^{n_j}}-L_{n_j}\sqrt{h_j}-C_{n_j}>\log_{K_j}D_j,\qquad
 K_j\ge64(1+\max_i|b_{ij}|).
 \tag{9}
$$
For each label other than all positive, the finite product of assigned prime powers is then larger than $D_j$. It contains some prime $p$ with
$$
 v_p(w_j)>v_p(D_j).
$$
Equation (8) implies $v_p(z-a_j)>0$ and $v_p(z-a_j)>v_p(a_j-a_k)$ for every $k\ne j$, since $v_p(4Q_j)\ge0$ and the other determinants are nonzero integers. This proves divisibility of the reduced numerator. Two different labels at one centre receive disjoint sets of primes. For different centres $j,k$, the ultrametric inequality forbids both $v_p(z-a_j)$ and $v_p(z-a_k)$ from exceeding $v_p(a_j-a_k)$. Thus the primes can all be chosen distinct. The count is $63+6\cdot31=249$ or $63+4\cdot31+2\cdot15=217$.

To see that (6) suffices for (9), put $K_*=128T^6$ and use $K_0=K_*$ and $K_j=K_*^2$ for $j>0$. At zero, $Q_0,c_0,\max_i|b_{i0}|\le T^6$ and $D_0\le T^{12}\le K_0^2$. At each other centre, $Q_j,c_j,\max_i|b_{ij}|\le(2T^2)^5$, and $D_j\le(2T^2)^{11}\le K_j^2$. These bounds follow directly from the products in (7) and (8) and imply the required sizes of $K_j$. Since $\mathcal H(uv)\le\mathcal H(u)\mathcal H(v)$ and $\mathcal H(u+v)\le2\mathcal H(u)\mathcal H(v)$,
$$
 \mathcal H(z)\le4T^6\mathcal H(w_0)\le K_0\mathcal H(w_0),\qquad
 \mathcal H(z)\le8T(2T^2)^5\mathcal H(w_j)\le K_j\mathcal H(w_j)\quad(j>0).
$$
Now $h_0\ge4459$ and $h_j\ge2229$ for $j>0$, so the last column of the table applies. This proves the theorem.

**Scope.** The count concerns a union of seven sets of prime divisors. Only the 63 primes from the zero centre are guaranteed to occur in the reduced numerator of $z$ itself. Neither theorem gives an absolute height cutoff, excludes unbounded prime support, or proves existence or nonexistence of a rational Diophantine septuple. The condition (9) can be used in place of the coarser sufficient condition (6). The method in Theorem 1 requires no old pair conditions. Equation (7) is where Theorem 2 uses them.

## 4. Verification

Run the standard-library Python script [fourier.py](fourier.py) with Python 3.10 or later using the command below.

~~~sh
python3 -B fourier.py
~~~

The script checks the integer constants and sign transform, computes jet ranks and evaluation ranks in small finite fields, tests local sign choices including 2, and verifies the translated identities on exact rational examples. These examples test the arithmetic and do not replace the proof by Riemann–Roch. No formal verification of these two theorems is claimed.
