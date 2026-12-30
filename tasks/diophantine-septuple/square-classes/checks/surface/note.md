# A general-type quotient of the order-three anchor problem

Write $k=A^2-1$, $r=(A-2)^2$, $s=(A+2)^2$ and
$$
 F=k(b-1)+4,\quad G=(k+2)(b+1)-4,\quad J=k(b-1)(b-r)(b-s).
$$
The anchor tests ask for $b,F,G,J$ to be nonzero rational squares. The ordered real chart also imposes $A>3$ and $1<b<r$. We use the larger open set $bFGJ\ne0$.

**Results.** A smooth projective model of $z^2=bFGJ$ is of general type. On the explicit model below $K^2=8$ and $c_2=76$. Every rational section of this double cover over $A$ satisfies $\deg b\le215$. There is no $b\in\mathbb Q(A)$ for which both $J$ and $bFG$ are nonzero squares. The last assertion uses 109 independently replayable rank-zero calculations. These statements require neither the arithmetic Bombieri–Lang conjecture nor the abc conjecture.

## Resolving all branch intersections

On $P=\mathbb P^1_A\times\mathbb P^1_b$ the reduced branch locus $D$ consists of the two verticals $A=\pm1$ and the six graphs
$$
 b=0,\ 1,\ r,\ s,\ f=\frac{A^2-5}{A^2-1},\
 g=\frac{3-A^2}{A^2+1}.
$$
The pole orders along the two divisors at infinity are 10 and 6. Thus there are no other branch components. All eight components are smooth and rational, with total bidegree $(10,6)$. The double cover is geometrically integral since $b$ has odd multiplicity along the first graph in the product $bFGJ$.

The only triple coincidences among these graphs are $(1,r,g)$ at $A=1$ and $(1,s,g)$ at $A=-1$. Indeed the parabolas meet one another at $0,\infty$ in the $A$-line, with respective $b$-values $4,\infty$, and no third graph there. At $b=0$ the two parabolas, $f,g$ vanish over $A=2,-2,\pm\sqrt5,\pm\sqrt3$ respectively. At $b=1$ the parabolas take that value over $1,3$ and $-1,-3$, while $f$ does so only at infinity and $g$ only at $\pm1$. Finally
$$
 F(A,r)=(A^2-2A-1)^2,\quad G(A,r)=(A-1)^4,
$$
with the reflected identities for $s$. Thus there is no further triple involving $f,g$ and one parabola. At each vertical the only coincident graphs are the three just listed. This gives exactly two quadruple points $P_\pm=(\pm1,1)$ and no other points of multiplicity above two.

Blow up these two points. At each, the vertical and the graph $b=1$ have distinct tangents, both different from the common tangent of the parabola and $g$, whose intersection multiplicity is four. The exceptional curves have even branch multiplicity and disappear from the reduced branch. Hence only pairs of smooth branches can still meet. Blow up these intersections repeatedly until the branches are disjoint. Each such blowup decreases contact order by one, including for the order-three contact of $r,s$ at infinity. All centres have even multiplicity. Conjugate centres can be blown up together over $\mathbb Q$.

Write $2L\sim D$. At a blowup $\sigma$ of multiplicity $2m$ with exceptional $E$, dividing the square-root variable by a local exceptional equation to power $m$ gives $L'=\sigma^*L-mE$. Thus $K+L$ changes to $\sigma^*(K+L)+(1-m)E$. This is the canonical resolution of the double cover, as in [Calabri–Ferraro](https://arxiv.org/abs/math/9911183). On the final base $T$, $K_T+L_T$ is pulled back from
$$
 D_0=(3,1)-E_+-E_-
$$
on the first two blowups. The double cover $\pi:Y\to T$ now has smooth disjoint branch curves. By ramification $K_Y=\pi^*(K_T+L_T)$. Since $D_0^2=6-2=4$, one obtains $K_Y^2=8$. Forms of degree $(3n,n)$ vanishing to order $n$ at the two points yield
$$
 h^0(Y,nK_Y)\ \ge\ (3n+1)(n+1)-n(n+1)=(2n+1)(n+1).
$$
This proves general type.

The sum of pairwise intersection numbers on $P$ is $(D^2-\sum_i D_i^2)/2=(120-16)/2=52$. Each initial quadruple blowup removes six and each later double blowup removes one. Hence there are $2+52-12=42$ geometric blowups, $e(T)=46$, and $c_2(Y)=e(Y)=2e(T)-8\cdot2=76$.

## An independent exclusion of rational sections with two square tests

A rational point over $\mathbb Q(A)$ on the generic fibre gives a section by properness. Its image $C$ is a smooth rational curve on $Y$. Write $d$ for the degree of the map $b:\mathbb P^1_A\to\mathbb P^1_b$, allowing constant maps. Its graph is smooth. By the projection formula
$$
 K_Y\cdot C=3+d-\#\{P_\pm\text{ on the graph}\}\ge d+1.
$$
The smooth pair $(Y,C)$ is log canonical and $K_Y+C$ is big. Apply [Langer, Theorem 0.3](https://arxiv.org/pdf/math/0012180#page=2) with one smooth component of coefficient one. By adjunction,
$$
 6+K_Y\cdot C=(K_Y+C)^2\le3(c_2(Y)-2)=222.
$$
Consequently $d\le215$.

Suppose now that $b\in\mathbb Q(A)$ makes **both** $J$ and $bFG$ nonzero squares. Their product gives the above section. The 109 positive, distinct values in the accompanying table are drawn from the previous atlas of 419 slice exclusions. They are checked afresh. For each value $a$ and its negative, $2k$ and $k+2$ are nonsquares, $k\ne0$, $1,r,s$ are distinct, and the smooth cubic $y^2=J$ has rank zero and torsion order four. The replay uses the monic model
$$
 y'^2=x(x-k(r-1))(x-k(s-1)),\quad x=k(b-1),\quad y'=ky.
$$
Changing the sign of $a$ exchanges the last two roots.

At any of these 218 specializations a pole of $b$ is impossible. The square $bFG/J$ would have nonzero limiting value $k+2$, a nonsquare. Thus $b$ is finite, and the only finite points on the specialized cubic have $b=1,r,s$. The first would give $bFG=8k$, again a nonsquare. In either remaining case $b-r$ or $b-s$ vanishes to positive even order, since $J$ is a square with the other factors nonvanishing there. Neither difference is identically zero. Together their zero divisors have degree at most $2(d+2)$, so there can be at most $d+2\le217$ such specializations. This contradicts 218.

This rules out a full four-square family parametrized rationally by $A$ itself. Writing $b=B^2$, the expressions $F,G$ and
$$
 J=(A^2-1)(B^2-1)((A+B)^2-4)((A-B)^2-4)
$$
are symmetric in $A,B$. Thus the same exclusion applies to a parametrization by $B$ itself. Curves mapping with higher degree to each line are still possible.

## Arithmetic consequences and precedents

For each rational $A>3$, the six displayed graph values are distinct. The fibre of $z^2=bFGJ$ is a double cover of a projective line branched in six points, of genus two. [Faltings](https://doi.org/10.1007/BF01388432) implies finiteness for that fixed $A$.

Assuming weak Bombieri–Lang for $Y$, its rational points lie in a proper closed subset. The projection to $P$ has closed image of dimension at most one on that subset. Every admissible rational pair lifts to $Y$ away from the branch. By normalizing the finitely many curve components and applying Faltings, all but finitely many such pairs lie on finitely many curves of geometric genus at most one. This statement does not give the curves or decide whether any admissible pair exists. One can apply the same implication to the full cover, since the four functions are independent by their distinct simple zeros and the full cover dominates $Y$ generically finitely. The conclusion about degree-one projections concerns the full cover. An exceptional curve on the quotient alone need not carry individual square roots.

[DKMS, p. 2](https://arxiv.org/pdf/1507.00569#page=2) use a different genus-two curve to discuss a uniform bound on tuple size. [Dujella, Kazalicki and Petričević, p. 3](https://web.math.pmf.unizg.hr/~vpetrice/radovi/D0-quintuples.pdf#page=3) discuss a general-type double cover for exotic quintuples. [rStation 151 v2](https://rstation.ai/problems/diophantine_septuple/papers/151/v2) concerns the ambient tuple varieties. General type of an ambient space alone gives no such conclusion for a specific surface inside it. [OpenAI family 383](https://github.com/openai/math/blob/main/lean/docs/383.md) reports a stronger arithmetic theorem. Its Lean development has not been replayed here. The geometric and section calculations above are independent of that development.

## Reproduction

In a Python environment containing SymPy and cypari2 run `python -B check.py` without disabling assertions. The script checks homogeneous determinants of all graph pairs, all triple coincidences, intersection counts, and the 109 specialized curves using [PARI ellrank and elltors](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellrank). It uses the rank upper bound. The geometric proof and the application of log BMY are mathematical arguments, not Lean formalizations.
