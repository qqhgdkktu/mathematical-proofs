# Exact geodesics and curvature checks for Brinkmann pp-waves

Mikita Aharodni with OpenAI Codex assisting in derivation, implementation and testing.

This is a reproducible example of established general relativity for
[EinsteinPy issue #16](https://github.com/einsteinpy/einsteinpy/issues/16).
It covers the symbolic metric and an exact family of trajectories. A matter
simulation and a general numerical geodesic solver lie outside this example.

## What distinguishes a vacuum wave from flat space?

In coordinates $`(u,v,x,y)`$ take the smooth real profile $`H(u,x,y)`$ and line
element

```math
ds^2=-2\,du\,dv + H\,du^2 + dx^2 + dy^2.
```

The determinant is $`-1`$. The inverse of the $`(u,v)`$ block has rows
$`(0,-1)`$ and $`(-1,-H)`$. The Levi-Civita connection has only the following
potentially nonzero entries, up to exchange of the lower indices, with
$`i\in\{x,y\}`$.

```math
\Gamma^i_{uu}=-H_{,i}/2,\qquad
\Gamma^v_{ui}=-H_{,i}/2,\qquad
\Gamma^v_{uu}=-H_{,u}/2.
```

Thus $`\partial_v`$ is null and parallel. Substitution in the curvature
formula gives $`R_{uiuj}=-H_{,ij}/2`$ up to the Riemann symmetries.
Only $`R_{uu}=-(H_{,xx}+H_{,yy})/2`$ can contribute to the Ricci tensor.
The Ricci scalar vanishes for **every** profile because $`g^{uu}=0`$.
This makes the tensor components useful checks.

| Profile | Ricci component $`R_{uu}`$ | Tidal components $`(R_{uxux},R_{uyuy})`$ |
| --- | ---: | --- |
| $`0`$ | $`0`$ | $`(0,0)`$ |
| $`a^2(x^2-y^2)`$ | $`0`$ | $`(-a^2,a^2)`$ |
| $`-u(x^2+y^2)`$ | $`2u`$ | $`(u,u)`$ |

The conventions follow Harte and Drivas, *Caustics and wave propagation in
curved spacetimes*, [Eqs. (2.1)–(2.5)](https://arxiv.org/pdf/1202.0540#page=4).

## Solving the longitudinal coordinate from the norm

The geodesic Lagrangian is half the squared speed. Its conserved momentum
conjugate to $`v`$ is $`-\dot u`$. When $`\dot u=0`$ the equations give straight
lines in $`(v,x,y)`$ for any profile. Otherwise rescale the affine parameter
to $`t=u-u_0`$, and measure the squared speed $`\epsilon`$ in this parameter.
Primes denote $`t`$ derivatives. For $`H=a^2(x^2-y^2)`$, with constant real
$`a\ne0`$, initial transverse position $`(x_0,y_0)`$ and velocity $`(p,r)`$, the
two transverse equations $`x''=a^2x`$ and $`y''=-a^2y`$ have solutions

```math
x=x_0\cosh(at)+p\,\sinh(at)/a,\qquad
y=y_0\cos(at)+r\,\sin(at)/a.
```

Since $`(xx'+yy')'=x'^2+y'^2+H`$, integrating the norm equation gives

```math
v=v_0+\frac{xx'+yy'-x_0p-y_0r-\epsilon t}{2}.
```

Differentiating again yields $`v''=2a^2(xx'-yy')`$, the remaining geodesic
equation. This is the constant diagonal profile in
[Harte and Drivas, Eqs. (3.14)–(3.19)](https://arxiv.org/pdf/1202.0540#page=8).
At $`a=0`$ the continuous limits are $`x=x_0+pt`$, $`y=y_0+rt`$ and
$`v=v_0+(p^2+r^2-\epsilon)t/2`$.

For a concrete null ray choose $`a=x_0=y_0=1`$ and $`u_0=v_0=p=r=\epsilon=0`$.
Then $`x=\cosh u`$, $`y=\cos u`$ and $`v=(\sinh(2u)-\sin(2u))/4`$.
One transverse direction spreads while the other focuses.

## Reproduce

[verify.py](verify.py) needs only SymPy. Tested with Python 3.11.9 and SymPy 1.14.0.

```sh
python3 -m pip install sympy==1.14.0
python3 verify.py
```

The script derives the metric from the velocity Hessian of the Lagrangian
and compares all 256 lowered Riemann entries with the transverse Hessian
prediction. It checks the Ricci tensor, scalar and parallel field, then
derives the Euler–Lagrange equations before substituting the trajectories.
It checks all four equations, the squared speed, the initial values, the
explicit null ray, the flat limit and the constant-$`u`$ branch. Successful
execution prints two summaries after the version and exits with status zero.
These are symbolic checks of the displayed formulas. The script runs
independently of EinsteinPy and makes no claim of a new gravitational solution.
