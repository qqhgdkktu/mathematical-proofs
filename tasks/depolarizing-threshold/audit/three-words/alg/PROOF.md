# Two words at every length and a complexified obstruction

All channels are independent qubit depolarizing channels, with the conventions of §1 of the accompanying README. The proof below concerns the quadratic test only.

## Restricted threshold

For all n, if the input is supported on at most two words in some tensor product of local orthonormal bases, the exact threshold of that whole class at each fixed length is
q₁ = 3(1−1/√2)/4. W is unrestricted. In particular at q₃ there are no nonscalar kernel vectors for such physical inputs.

By covariance, phases, bit flips and permutation, remove common positions using the product-site identity in §1 of the accompanying README. At t=1/√2 all terms there are nonnegative if the shorter input is nonnegative. It suffices to handle u=e₀+√s e_last, s≥0. The missing endpoint is a product. For one site the product identity suffices, and W=|1><0| on |0> gives 1−2t², proving optimality by padding. For q>q₁ the extra output channel Ψ gives strict Schwarz on nonscalars. Indeed the variance of Ψ, a positive mixture including full replacement, dominates the replacement weight times normalized Hilbert–Schmidt variance times I, by the square of the difference of the component means. Thus f increases strictly relative to f at Ψ(W).

Put L(X)=ρX+Xρ and C(y)=Φ(yu†). By Schur complementation it suffices to check S=I−2C†L⁻¹C≥0. Write

    a_i=k^(n−i)h^i, d_i=a_i+s a_(n−i), j=t^n, c=(kh)^n, A_i=a_i+a_(n−i).

ρ has diagonal d_i by weight i, and only two extra entries √s j between extremes. S is diagonal apart from that same pair. Indeed simultaneous one-site phases with sum zero fix u, and only the extreme words have the same character. Permutations identify equal weights.

### Outer block

S u=0 by L(I)=2C(u). Its other eigenvalue G=(1+s)S_last,last is, for x=s/(1+s)^2,

    G= c(A₀²−j²)/[A₀(c+((a₀−a_n)²−j²)x)] − j²/A₀
       + Σ_{i=1}^{⌊n/2⌋} b_i c A_i/[c+(a_i−a_(n−i))² x],

where b_i=binom(n,i) except for half that value when 2i=n.
To verify, solve LW=C(e_last) whose diagonal is √s a_(n−i), plus sole extra entry j at (last,0). Interior W_ii=√s a_(n−i)/(2d_i). With D=d₀d_n−s j² the sum of the two outer off-diagonal entries is Z=j c(1−s)/(A₀D), and their difference W_last,0−W_0,last=j/[(1+s)A₀]. Both outer diagonal entries are √s(a_(n−i)−jZ)/(2d_i). Substituting into (1+s)(1−2〈C,W〉) and pairing complementary weights gives G.

Since k^n−h^n ≥ (k−h)^n, G decreases in x. Its minimum at x=1/4 is

    2 L_n − j²/A₀,   L_N=(kh)^N Σ_{i=0}^N binom(N,i)/(a'_i+a'_(N−i)),

where a'_i=k^(N−i)h^i. For 2≤n≤64 ghz.py checks this exactly. For larger n use the central term as below.

### Interior weights

Fix a word supported on B with m=|B|, 1≤m≤n/2 by reflection s↦1/s. The column C(e_B) has entries at (B∪J,J) of size t^m k^(n−m−i)h^i for J⊆Bᶜ, i=|J|. Also at (J,J∪Bᶜ) of size √s t^(n−m)k^i h^(m−i) for J⊆B. Every non-endpoint subset contributes the square of the entry divided by the sum of the two d's to T=〈C,L⁻¹C〉. The empty and full subsets give two pairs, one on row B and one on column Bᶜ. For each triple (i,x,y)

    (m, t^m k^(n−m), √s t^(n−m) k^m),
    (n−m, √s t^(n−m) h^m, t^m h^(n−m)),

add (x²R+y²L−2√s jxy)/(LR−s j²), where L=d₀+d_i, R=d_n+d_i. This follows by inverting the two by two blocks of the Sylvester operator. We require 1−2T≥0.

For 2≤n≤64 ghz.py multiplies by the positive denominators and, only at (n,m)=(3,1),(5,1), by (1+s)^97,(1+s)^3 respectively. All coefficients are nonnegative over Z[√2]. The code scales k,h,t by four, thus T by 4^n. Reflection includes s=0 by continuity.

### Tail n≥65

Set β=t/k=2(√2−1)<.83 and α=t²/k<.59. The normalized off-diagonal entry √s j/√(LR) is ≤β^n because LR≥s k^(2n). For m≥2 discarding off-diagonal entries costs at most 1/(1−β^n) by matrix order. Each remaining denominator can be bounded below using just the input word producing its numerator. Summing the resulting binomial gives

    T ≤ (t^(2m)/(k^m+h^m)+ t^(2(n−m))/(k^(n−m)+h^(n−m)))/(1−β^n)
      ≤ (.59²+.59^32)/(1−.83^65) < 1/2.

For m=1 put N=n−1, K=k^N, H=h^N, J=t^N. In the first pair separate x²/L and in the second y²/R. Including all singleton entries, these separated terms give

    T₀=½ Σ binom(N,i) (a'_i)²/(a'_i+s a'_(N−i)),
    ½−T₀ ≥ s L_N/[2(1+s)].

The two remaining nonnegative terms are exactly

    s J²(k−K/[2(K+sH)])² / [(h+sk)(K+H)−s j²/(K+sH)],
    s J²(h−H/[2(H+sK)])² / [(k+sh)(K+H)−s j²/(H+sK)].

Both squared parentheses are ≤1, both denominators ≥(1−β^(2n))h(1+s)K ≥ (1+s)K/14. Thus their sum is ≤28 s α^N/(1+s). The central binomial term alone gives L_N ≥ (1/√2)^N/[3(N+1)] since kh=1/8, the central binomial coefficient is at least 2^N/(N+1), and the corresponding denominator is at most √8 (kh)^(N/2). Now 168(N+1)(.83)^N<1 for N≥64 by the ratio of successive terms. Since √2 α=β, the loss dominates the two remaining terms. This same estimate gives 2L_n>α^n≥j²/A₀ for the outer block.

## Complexified equations

Replace † by transpose on the real slice, then allow its coordinates to range over C. For n=5 modular.py checks modulo 19 the simple root H(t²)=0 at t=3 (derivative 6), r=3, u=e₀+r e_last. W has diagonal by weights [5,3,18,0,1,0] and extra entries 4,16 at (0,last),(last,0). H_u W=0, uᵀu=10, tr(WᵀW)=15, A=7, detρ=7; f_x=2, f_y=6 for the two slices. All five slopes equal 2. With the last diagonal coordinate removed the principal cofactor at coordinate W₀₀ is 4, implying rank 1022. Jacobi gives ∂r det M = 4·(2·2/3)/5² = 3 mod 19.

Lift t by Hensel, then lift r using that simple determinant root. The lifted quantities are algebraic, and W is recovered with W₀₀=5 by the unit minor. The same nonzero quantities remain nonzero. Since H(t²) is irreducible, embed the resulting number field into C taking t to t₃. Normalization of u,W is possible by nonzero bilinear lengths. Thus even the product of all five slice differences fails to lie in the ordinary radical of the kernel equations, including on the regular normalized locus. This is not a physical counterexample. The preceding theorem rules out physical nonscalar kernels on precisely this family at q₃.

## Checks

Run python3 -B ghz.py 64, python3 -B modular.py H.txt, python3 -B control.py. The last uses trial.py and is an independent numerical check of the formulas for 120 cases at n=2…6. Only ghz.py and modular.py are exact.
