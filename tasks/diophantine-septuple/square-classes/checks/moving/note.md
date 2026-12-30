# Arbitrary marked fourth elements and a moving order-three orbit

Work over the rationals. Fix a Diophantine triple of distinct nonzero anchors
$a,b,c$ with nonzero pair roots. Write $q=abc$, $(A,B,C)=(ab,ac,bc)$ and assume
$$E:\quad Y^2=\prod(X+A)=(X-1)^3+(mX+k)^2,\quad s=m+k\ne0.$$
Here and below products indexed by $A$ run over the three products.
Then $S=(1,s)$ has order three. Fix any distinct nonzero fourth element $y$
admissible for the anchors, even allowing zero roots. Set
$r=y/q,\ L=1+r,\ Z=1+rX,\ \ell_A=(X+A)/A$,
$x_A=X(S+(-A,0))=-A+(B-A)(C-A)/(1+A)$.
Exclude $L\prod(1+rx_A)=0$. These are at most four marked values.

We seek a septuple where the three remaining elements are $X_i/q$, the
abscissas of $T,T+S,T-S$ divided by $q$. This is a restriction on the
septuple, with no bound on $T$. Prior work on the signed parameter of
the orbit gives a genus-17 necessary curve. We instead retain one marked
abscissa and all its anchor roots. No literature priority is claimed.

## A quadratic for two unmarked vertices

Writing $\xi_i=X_i-1$, the orbit abscissas are roots of
$(X-1)^2(X-V)+4ms(X-1)+4s^2$ for some $V$ by the addition law
(or compare the sum and product of the two companions by their slopes).
Distinct finite positions exclude $X_i=1,-A,-B,-C$, since torsion
of order two would make the other two abscissas equal. Thus
$H=\xi_j\xi_k/(2s)=-2s/\xi_i$, $\xi_j+\xi_k=H^2-2mH$.
Consequently
$$p(X)=L^2(X-1)^2+4sr(m-kr)(X-1)+4s^2rL,\qquad
 p(X_i)=\xi_i^2 Z_j Z_k.$$
Every $X_i$ therefore lifts to the cover adjoining roots of
$\ell_A,\ell_B,\ell_C,Z,p$. Direct substitution gives
$$p(-A)=(1+A)^2(1+rx_A)^2,\quad
 F(Z)=r^2p((Z-1)/r)/L^2=Z^2+\alpha Z+\beta,$$
$$\alpha=-2L+4sr^2(m-kr)/L^2,\quad
 \beta=L^2-4sr^2(m-(s+k)r)/L=\prod(1+rx_A)/L,$$
$$D=\alpha^2-4\beta=-16s^2r^3\prod(1-rA)/L^4.$$
Since $y$ differs from the anchors all factors have disjoint simple finite
zeros. The degree-32 cover has seven branch points including infinity,
each of inertia two, hence genus 25. The quadratic subcovers have 15
elliptic characters (three or four linears, or $p$ times one or two
linears) and five genus-two characters ($p$ times three or four linears).
This leaves one more square condition for the two individual roots,
$2L+r(H^2-2mH)\pm2\sqrt{p(X_i)}/\xi_i$ square for some sign.
Indeed the sum or difference of roots then determines both roots
by the difference of their squares, which is nonzero. Usual distinctness
and all other pair conditions must still be checked.

## Four effective elliptic tests

The first curve is $W^2=ZF(Z)$. For each $A$ take
$W^2=ZF(Z)\ell_A$, put $u=rA,\ h=1-u,\ c_0=F(h)$, a nonzero square,
$d=uZ/(Z-h)$, $x=c_0d,\ w=c_0(d-u)^2W/h$. Substitution gives
$$w^2=x(x^2-u(\alpha h+2\beta)x+c_0\beta u^2).$$
The quadratic discriminant is $u^2h^2D$. Each curve necessarily has three
distinct finite rational abscissas, all squares, since $d=Z/\ell_A$.
Therefore rank zero and torsion order two on any one curve excludes
the marked configuration at every height, even with zero roots.

More generally if $D,\beta$ are both nonsquares, all four curves must have
positive rank. No $Z_i$ can vanish, since then $F(Z_j)=0$ for another
vertex. Each monic cubic has a unique nontrivial rational two-torsion
point. The usual two-isogeny descent homomorphism to square classes sends
a point to its abscissa, the origin to 1, and $(0,0)$ to the linear
coefficient class $\beta$. Its kernel contains at least seven rational
points including the origin. Rank zero would imply cyclic even torsion
of order at most 12 by Mazur, with kernel of order at most six.

For fixed anchors, only finitely many admissible $y$ violate these
nonsquare hypotheses. The degree-eight cover adjoining all three anchor
roots in $y$ branches at $-1/a,-1/b,-1/c,\infty$. The character of $D$
adds the four new points $0,a,b,c$. For $\beta$, apply the coordinate
$-q/y$ to the old and new branch loci, obtaining $\{0,AB,AC,BC\}$ and
$\{1,x_A,x_B,x_C\}$. The latter are distinct by the group law
($2S$ is not two-torsion). Their sums are $3+2mk$ and $4$ respectively,
by substituting the displayed formula for $x_A$ and comparing
coefficients. They differ since $m^2=3+\sum A>1$ and $k^2=1+q^2>1$.
Thus either extra character gives a connected degree-16 cover with at
least five branch points of inertia two, genus at least five. Apply
Faltings. This argument is ineffective.

## Why the remaining eleven characters are different

For any of the five elliptic covers with only linear factors, assume
$D$ nonsquare so that no vertex is a branch point. The six distinct
signed points over the three positions have the same Kummer class for
descent by two. Indeed the three differences from the roots in a monic
cubic model have fixed square classes, as each linear value is square.
For quartics move one branch $b$ to infinity by $T=1/(X-b)$ first.
The new linear factors are constants times ratios of old factors.
Rank zero would give only four points per class by the Kummer injection,
since all two-torsion is rational. These tests thus require positive rank.

The six covers $W^2=\ell_A g p$, where $g=1$ or another $\ell_B$, have
positive rank automatically outside a finite set for each fixed seed.
Indeed the collision $X=q^2r$ gives the square
$$p(q^2r)=(k^2r^2-k^2r-2kmr-r^2-2r-1)^2.$$
Both linear factors are squares by anchor admissibility. This section
over the anchor-root cover has infinite order. To see it, take the
branch $-A$ as origin and use $T=1/(X+A)$. The cubic for $(T^2 W)^2$
has leading coefficient $g(-A)p(-A)/A$, a unit at
$r_0=-A/q^2=-1/(BC)$ since
$x_A-BC=-A(1+B)(1+C)/(1+A)\ne0$.
Scale to a monic integral model locally. The section has a pole of its
abscissa there, so it lies in the formal kernel at infinity over a
characteristic-zero residue field. This kernel has no nonzero torsion
(the multiplication series starts with an invertible linear term).
By Mazur only finitely many multiples need testing at rational
specializations, and each can specialize to zero at only finitely many
places. Together the arguments force all 15 elliptic ranks positive
outside finitely many admissible fourth elements per fixed seed if the
desired orbit exists.

## Replay

Run the Sage environment's Python with cypari2, using
`python -B replay.py </dev/null` in this directory. The supplied inputs are two finite
lists of marked quadruples, starting with their source row labels in the
4388-row sextuple bank. The first list consists of 79 distinct cases
of maximum numerator/denominator height at most 1000, all with
$y=X(P\pm S)/q$ for $P=(0,q)$. PARI ellrank
bounds are paired digits for the four curves in order 0,A,B,C,
followed by torsion orders. Of 79, the first test alone excludes 21
and their union excludes 56, including five cases with zero anchor root.
For $(-55/36,-27/20,5/9;13/20)$ the ranks are $(1,1,1,0)$.
For $(-27/20,5/9,13/20;-32/45)$ all are one. Survival proves nothing
about existence. The second list uses 85 other marked quadruples.
None has $y=X(P\pm S)/q$. In this list 48 are excluded,
18 by the first curve. A letter or 0 records a sufficient rank-zero witness, a dash makes
no claim. These are individual exclusions, not a census of all possible
quadruples. None of the obstructions addresses unrestricted septuples.
