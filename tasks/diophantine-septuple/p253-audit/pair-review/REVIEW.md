# Two Jacobian checks for S2529 and S1566

The calculation assumes that the two indicated five-factor Jacobians for each row have rank at most two. The two independent logarithms at each working prime then make the rank exactly two. This review covers the projection, first variation and the logic of using finite correction sets. It does not derive the rank upper bounds.

## Projection

For a working prime $p$ with $p$ prime to the order of the reduced Jacobian, logarithms of all rational classes lie in $p\mathbb Z_p^2$. The matrix $M$ with columns $\log(D_i)/p$ is invertible modulo $p$. Hence $D_0,D_1$ form a basis modulo torsion over $\mathbb Z_{(p)}$. Rational torsion has order prime to $p$ by good reduction. If $x=pt$, choose the point over $x$ on the branch near $D_0$. Integration of $dx/y,x\,dx/y$ on that disc gives
$$
 D(x)\equiv D_0+t(rD_0+sD_1)\pmod{pJ(\mathbb Q)},\qquad
 (r,s)^t=M^{-1}(1,0)^t\bmod p .
$$
For $q\ne p$ the map obtained by reducing at $q$ and multiplying by $\#J(\mathbb F_q)/p$ therefore factors through this congruence. It remains valid when that multiplier annihilates some of the image. No assumption that the auxiliary group is cyclic is necessary.

The verification uses polynomial Cantor addition on $y^2=\prod(1+t_i x)$, with both signs, independently of the Kummer grid. The finite-field cardinality routine is shared. The working logarithms use the exact finite orders of the marked points and a Padé norm. The determinant pairs, in the order of the two quotients, are $(31,42),(86,61),(58,162)$ for S2529 at 43, 127 and 199. They are $(50,19),(37,35)$ for S1566 at 59 and 47. See [all.log](all.log) for all survivors.

For S1566, at 47 the two possible residues are 0 and 43. The preceding calculation at 59 forces $t=0$. On quotient 12345 over the field of order 47, multiplication by $1888/59=32$ gives the Mumford polynomial $u^2+34u+15$ for the base point. Both points over 43 have polynomial $u^2+31u+26$ after multiplication. This excludes 43. The reductions at 181 and 569 then force divisibility by $47^2$.

## Finite corrections and precision

For a ball of integral abscissae of radius $\ell^{-m}$ around $w$ with $z^2=f(w)\ne0$, the condition $2m>v_\ell(f(w))+2v_\ell(2)$ suffices. Given any point $(w',z')$ in the ball, one sign satisfies $v_\ell(z'+z)\le v_\ell(2z)<m$. If the abscissae agree, the Kummer lifts agree. Otherwise the fourth coordinate of the difference has a summand $(z'+z)^2/(w'-w)^2$ of negative valuation and the remaining summand is integral. At a root $w$ the analogous inequality follows from $2v_\ell(z')=v_\ell(w'-w)+\sum_{a\ne w}v_\ell(w-a)$ when the depth exceeds that sum. Thus the difference reduces projectively to the origin and local constancy applies. At odd primes where the abscissa reduces away from multiple roots the theta duplication is primitive. At negative valuation the contribution is twice the abscissa valuation. These arguments justify the subdivision without any extra stopping rule on open discs.

The lists of correction values in the two supplied runs agree at all 54 row–prime occurrences. The initial arithmetic of the full subdivisions was not regenerated in this review. Their possible nonzero differences are the inputs of the final filter in [projection.py](projection.py).

If $n=v_p(x)\ge2$, both coordinates of $D(x)-D_0$ in the marked basis have valuation at least $n-1$. The heights of the marked classes and their sum are in $p\mathbb Z_p$. The global change is divisible by $p^n$, as is the change of the local logarithmic term at the working prime. The height error changes by an element of $p^{n+1}\mathbb Z_p$ by the all-depth estimate. This gives the necessary congruence
$$
 \sum_{\ell} c_\ell\log_p(\ell)/p\equiv 0\pmod p
$$
for the differences of finite corrections relative to zero. The same rational tuple occurs at every working prime, because those primes are good with unit parameter scales. For S2529, 72 possibilities reduce to two at 43 and one at 127. For S1566, 60 possibilities reduce to two at 59 and one at 47. Both final tuples are identically zero. Only now is the division by $x$ justified for arbitrarily deep points. The resulting error has valuation at least one, as does the quadratic remainder after division.

## First variations

[slopes.py](slopes.py) reads the specialized forms and marked lifts from the supplied model initialization. It uses consecutive addition at the exact reduction orders, dual numbers, and 18-step correction intervals from the biquadratic forms. It shares the underlying coefficient tables and the height estimates with the primary implementation.

| Row | Quotient | Prime | Global | Local | Difference |
|---|---|---:|---:|---:|---:|
| S2529 | 12356 | 43 | 14 | 37 | 20 |
| S2529 | 12345 | 43 | 16 | 37 | 22 |
| S1566 | 12346 | 59 | 55 | 4 | 51 |
| S1566 | 12345 | 59 | 2 | 58 | 3 |

The two differences must agree within each row. Neither pair agrees. The result is conditional on the specified rank, local enumeration and height inputs.

Run with assertions enabled, from this directory, with the supporting arithmetic in the adjacent `fullcurve` directory. Set `MODEL` to the directory containing `two_jacobians.py`, `rows.json` and `alt/`.

```sh
python3 -B projection.py
python3 -B slopes.py "$MODEL"
```
