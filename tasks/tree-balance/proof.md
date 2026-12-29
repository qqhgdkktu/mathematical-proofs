# Counting tree shapes by the Sackin–Colless difference

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex · 29 December 2026

[Scope and sources](README.md) · [Algorithms](balance.py) · [Finite checks](check.py)

We count isomorphism classes of finite rooted full binary trees with unordered children and unlabelled leaves. The single vertex is allowed. For a tree with $`n`$ leaves, let $`S`$ be the sum of leaf depths with root depth zero and let $`C`$ be the sum of the absolute differences of the two child leaf counts at each internal vertex. These are the raw Sackin and Colless indices.

Each internal vertex contributes one to the depth of every leaf below it. Thus if its two child sizes are $`a\le b`$, its contributions to $`S,C`$ are $`a+b,b-a`$. Write

```math
B(T)=(S(T)-C(T))/2=\sum_v \min(a_v,b_v).
```

This is the statistic $`N_b`$ of [Knüver and Fischer, Lemma 1](https://arxiv.org/pdf/2509.04995v3). We study two counting questions. The first fixes a distance in score from the minimum. The second counts maximizers while fixing a distance in leaf count from a power of two.

## 1. Fixed excess above the minimum

There are $`n-1`$ internal vertices by counting edges. Hence the excess $`k=B(T)-(n-1)`$ is a nonnegative integer. It vanishes exactly when every internal vertex has a leaf child. This gives one shape at every size, the caterpillar including its small cases. Let $`L_k(n)`$ count shapes of excess $`k`$.

**Theorem 1.** For every $`k\ge 1`$ there is a polynomial $`P_k`$ of degree $`k`$ with leading coefficient $`1/k!`$ such that

```math
L_k(n)=P_k(n)\quad(n\ge 2k+1),\qquad
L_k(2k)=P_k(2k)+1.
```

In particular the start of the polynomial range is sharp. In the basis $`\binom{n-2k-1}{i}`$ the two highest coefficients, in descending order, are $`1`$ and $`2(k-1)`$.

**Proof.** Set $`P_0=1`$. At the root the excesses of the branches add with a toll of $`a-1`$. A split with $`a=1`$ contributes $`L_k(n-1)`$. For $`n\ge 2k+2`$ this gives

```math
L_k(n)-L_k(n-1)
=\sum_{a=2}^{k+1}\sum_{j=0}^{k+1-a}
 L_j(a)L_{k+1-a-j}(n-a).
```

For unequal sizes the smaller child is distinguished by size. The only possible equal split in the sum is $`n=2k+2`$, $`a=k+1`$. Then both branches are caterpillars and the product correctly counts the single unordered pair.

For $`h=k+1-a-j`$ the inequality $`n-a\ge 2h+1`$ holds even at $`n=2k+1`$, since $`a\ge2`$. Thus induction replaces the second factor by $`P_h(n-a)`$ throughout the stated recurrence. The right side becomes a polynomial of degree $`k-1`$ with leading coefficient $`1/(k-1)!`$ from $`a=2,j=0`$ alone. Taking a polynomial antidifference and matching $`L_k(2k+1)`$ fixes $`P_k`$ uniquely. Existence follows, for instance, from the forward difference of $`\binom{x}{i+1}`$ being $`\binom{x}{i}`$. This proves the claimed degree, leading coefficient and equality for the full range.

At $`n=2k+1`$ the same polynomial for the backward difference includes one extra term $`a=k+1,j=0`$ of value 1. This split violates $`a\le n-a`$. All other terms still count correctly. Therefore $`P_k(2k+1)-P_k(2k)`$ exceeds $`L_k(2k+1)-L_k(2k)`$ by one, as claimed.

Finally put $`F_k(x)=P_k(2k+1+x)`$. Its top binomial coefficient is 1. For $`k=1`$ we have $`F_1(x)=x`$. For $`k\ge2`$ its forward difference has terms $`F_{k-1}(x+1)`$ and $`F_{k-2}(x+2)`$ from $`a=2,3`$ with $`j=0`$. All remaining terms have degree at most $`k-3`$ because $`L_j(2)=0`$ for $`j>0`$. By Pascal's identity, the coefficient of $`\binom{x}{k-2}`$ in this difference equals the second highest coefficient of $`F_{k-1}`$ plus two. Induction proves the last assertion. $`\square`$

For example $`L_2(n)=2(n-5)+\binom{n-5}{2}`$ for $`n\ge5`$. At four leaves the polynomial gives $`-1`$ and the actual count is zero.

## 2. Maximizers at a fixed offset from a power of two

Let $`A(n)`$ count shapes maximizing $`B`$ among all shapes with $`n`$ leaves. For an integer $`d\ge1`$ put $`r=\lfloor\log_2 d\rfloor+1`$.

**Theorem 2.** Throughout $`m\ge r`$ the counts

```math
A(2^m+d)\quad\text{and}\quad A(2^m-d)
```

are polynomials in $`m`$ of degrees exactly $`2d-1`$ and $`d-1`$, respectively, with positive leading coefficients.

**Comparison with earlier work.** The [Formal Phylogenetics draft, 4 December 2026](https://github.com/vltanh/phylogenetics-open-questions/blob/b8a8db48d67b7c5d78af957a56ead8d14f898edc/answers/packages/knuver2026.1-extremal-shape-count/docs/paper.tex#L157-L175) counts the same maximizers by minimizing $`C-S`$. It gives the same degrees, with starting exponents $`1+\lfloor\log_2 d\rfloor`$ for the plus sign and $`1+\lceil\log_2 d\rceil`$ for the minus sign. When $`d`$ is a power of two these agree. Otherwise our minus range adds exactly $`m=r`$. Both polynomials on that side agree at all larger integers, so they are identical. The issue is whether the same polynomial gives the actual count at the additional argument.

For example, when $`d=3`$, the minus counts at $`m=3,4,5`$ are 2, 4 and 7. Their quadratic extrapolates back to 1 at $`m=2`$, agreeing with the single leaf. The proof below treats every offset. In the split argument the minus case uses only $`H>d`$, including $`H/2<d<H`$.

### Optimal splits

Write $`s_2(i)`$ for the number of ones in the binary expansion of $`i`$, and put

```math
D(t)=\sum_{0\le i\lt t}s_2(i),\qquad
E(a,b)=D(a+b)-D(a)-D(b).
```

The binary cut description is known. See [Agnarsson, Theorem 2.9](https://arxiv.org/pdf/1106.4997#page=6) and [He, §2](https://worldresearchstate.com/research/papers/WRS-P011299/v/1/). Here is a derivation sufficient for the argument.

Separating even and odd arguments gives $`D(2u)=2D(u)+u`$ and $`D(2u+1)=D(u)+D(u+1)+u`$. We have $`E(a,b)\ge\min(a,b)`$ on nonnegative integers. If one input is zero this is immediate. Otherwise induct on the sum using symmetry and

```math
\begin{aligned}
E(2u,2v)&=2E(u,v),
\\ E(2u,2v+1)&=E(u,v)+E(u,v+1),
\\ E(2u+1,2v+1)&=1+E(u,v+1)+E(u+1,v).
\end{aligned}
```

In each case the corresponding sum of lower bounds is at least the smaller input. Equality holds when the two inputs differ by at most one by the same formulas for $`D`$. It follows by induction from the root toll $`\min(a,b)`$ that $`\max B=D(n)`$, attained by splitting as evenly as possible. The two branches must both be optimal and the set of allowable smaller child sizes is

```math
J(n)=\{a:1\le a\le n/2,\ E(a,n-a)=a\}.
```

For $`n=1`$ this set is empty. For a power of two $`H=2^h`$ and $`0\le t\le H`$ the binary complement and the leading bit give

```math
D(H-t)=D(H)-ht+D(t),\qquad
D(H+t)=D(H)+t+D(t).
```

For $`H\ge2`$ and $`1\le a\le H/2`$ the split deficit $`E(a,H-a)-a`$ is $`(h-1)a-2D(a)`$. Applying the complement formula at $`H/2`$ identifies this with $`E(a,H/2-a)`$, positive unless $`a=H/2`$. Consequently $`A(H)=1`$ by repeated halving, with $`A(1)=1`$.

### How the splits change under a shift

When $`H=2^h>d\ge1`$,

```math
\begin{aligned}
J(2H+d)&=\{d,H\}\cup\{H+i:i\in J(d)\},
\\ J(2H-d)&=\{H-d\}\cup\{H-d+i:i\in J(d)\}.
\end{aligned}
```

To see this, take a smaller part $`a`$ and compute $`E(a,n-a)-a`$ by the two identities for $`D(H\pm t)`$ and their counterparts at $`2H`$.

* For $`n=2H+d`$ and $`1\le a\le d`$ the deficit is $`E(a,d-a)`$, which vanishes exactly at $`a=d`$.
* For $`n=2H+d`$ and $`a=H-t`$ with $`0\lt t\lt H-d`$, or $`n=2H-d`$ and $`a=H-d-t`$ in that same range, it is

```math
ht-D(t)+D(d)-D(d+t)=E(t,H-d-t)>0.
```

* In the remaining range write $`a=H+i`$ for the plus case or $`a=H-d+i`$ for the minus case. Then $`0\le i\le d/2`$, and the deficit is $`E(i,d-i)-i`$. This vanishes exactly at zero and the members of $`J(d)`$.

These disjoint ranges exhaust the smaller part. The equal split occurs only in the last range when $`2i=d`$.

### Counting the pairs

For a sequence $`X`$ define

```math
Q_d(X)=\sum_{i\in J(d),\ 2i\lt d} X_i X_{d-i}
+\begin{cases}
\binom{X_{d/2}+1}{2}, & d\text{ even},
\\ 0, & d\text{ odd}.
\end{cases}
```

The binomial counts unordered pairs with repetition, including two copies of the same shape. This is the pairing rule of [Knüver and Fischer, Corollary 2](https://arxiv.org/pdf/2509.04995v3#page=23). Put $`X^\pm_d(m)=A(2^m\pm d)`$. The split identities with $`H=2^{m-1}`$ and $`A(H)=A(2H)=1`$ imply for $`m>r`$

```math
\begin{aligned}
X^+_d(m)-X^+_d(m-1)&=A(d)+Q_d(X^+(m-1)),
\\ X^-_d(m)-X^-_d(m-1)&=Q_d(X^-(m-1)).
\end{aligned}
```

For $`d=1`$ the two sequences are $`m`$ and $`1`$ starting at $`m=1`$. For $`d\ge2`$, all subscripts in $`Q_d`$ are positive and smaller than $`d`$. By induction the input polynomials are valid since $`m-1\ge r`$. Every pair contributes a polynomial of degree $`(2i-1)+(2(d-i)-1)=2d-2`$ on the plus side and $`(i-1)+(d-i-1)=d-2`$ on the minus side. This includes the equal case because $`x(x+1)/2`$ doubles the degree of a nonconstant polynomial and preserves a positive constant. Each leading coefficient is positive and $`J(d)`$ contains the most even split. Taking polynomial antidifferences and matching the values at $`m=r`$ proves Theorem 2. $`\square`$

For $`d=2`$ the increments are $`1+\binom{m}{2}`$ and 1, with initial values $`A(6)=2`$ and $`A(2)=1`$. Thus $`A(2^m+2)=m-1+\binom{m+1}{3}`$ and $`A(2^m-2)=m-1`$ for $`m\ge2`$. Since $`J(4)=\{2\}`$, the minus increment for $`d=4`$ is $`\binom{m-1}{2}`$. The initial value $`A(4)=1`$ at $`m=3`$ gives $`A(2^m-4)=\binom{m}{3}`$ for $`m\ge3`$.
