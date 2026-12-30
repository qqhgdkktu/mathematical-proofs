# A product of sixteen signed determinants

This is an independent deduction motivated by questions about matrix rank. Priority is unknown. The argument is elementary and uses no recent conjecture or computer verification.

Let A and B be triples of rationals. Work in an algebraic closure and choose roots r_ij of 1+a_i b_j. Let R(s,t,u,v) be their array with independent multipliers s,t,u,v in positions (2,2), (2,3), (3,2), (3,3), respectively, and the original first row and first column. Use Δ(A)=∏_{i<j}(a_j−a_i).

**Identity.** The product over the sixteen choices of signs is

    ∏ det R(s,t,u,v) = 256 Δ(A)^4 Δ(B)^4.

**Proof.** First regard the nine roots as independent variables. Signs on entries can be normalized to + on the first row and column by multiplying entire rows and columns by signs. Flipping any one root permutes the sixteen normalized sign assignments and changes all sixteen determinant signs by one common factor. Thus their product is a polynomial in the nine squares. It has degree at most eight in the three squares of any one row taken together, since the total degree in the original entries of that row was sixteen. The same holds for columns. On setting the squares equal to 1+a_i b_j we get a polynomial P with degree at most eight in each individual a_i and b_j.

To see divisibility along a_i=a_k, write a_i=a_k+h, keeping all other parameters algebraically independent. Over the algebraic closure of their rational function field all nine square roots admit formal power series in h because their constant terms are nonzero. Choose matching constant terms for rows i and k. Exactly four of the sixteen normalized sign patterns make these two rows identical at h=0. This count holds both when one row is the first row and when the two lower rows are compared. Each of these four determinants is divisible by h, so P has the factor (a_i−a_k)^4. By transposition the analogous assertion holds for every pair of columns. Distinct linear factors are relatively prime, and the product Δ(A)^4 Δ(B)^4 already attains the degree bound in every variable. The quotient is a constant.

At A=B=(−1,0,1) take nonnegative roots. A signed determinant is 2sv−√2(tu+v). Pairing s=±1 gives 2(tu+v)^2−4, which is ±4, each sign occurring four times. The product is 4^8, whereas Δ(A)^4 Δ(B)^4=4^4. This gives the constant 256. The polynomial identity specializes even to zero roots and repeated entries. ∎

**Rational consequence.** With rational roots and pairwise distinct entries in each triple all signed determinants are nonzero. For D a common positive denominator, put x=DA and y=DB. The integer matrix DR has entries whose squares are D²+x_i y_j. Then

    ∏ det(DR(s,t,u,v)) = 256 D^24 Δ(x)^4 Δ(y)^4.

In particular an odd prime dividing any one determinant must divide D or a difference inside x or y. If an odd prime p does not divide D and divides just one difference, say x_i−x_k, to order e, and the three corresponding roots in row i are units modulo p, then exactly four determinants have p-adic order e and twelve have order zero. Indeed choose matching signs in the two rows modulo p. Since p is odd and the matched roots are units, their sums are units and the corresponding differences are divisible by p^e. Four determinants vanish to at least order e, exhausting the total order 4e. Other collisions and zero roots are covered by the product, without this finer claim.

**Use and limit.** A septuple gives 70 unordered disjoint triple splits, ten for each omitted vertex. A configuration missing one edge also has many complete rectangular blocks. The identity certifies a consistency check and describes possible prime support. It does not impose a new obstruction on a block whose nine rational roots have already been checked. Prime support varies with the entries, so no uniform bound on the seventh entry follows. With two fixed entries b₁,b₂ and a moving third b, the right side is a constant times (b−b₁)^4(b−b₂)^4. A useful further step would need control independent of these moving differences.

**Exact replay.** Run `python3 -B signed_det.py` in this directory or pass an input .csv.xz with an entries field. The default uses ../graph/sextuples.csv.xz. The 4,388 input rows yield 43,880 unordered splits and 702,080 exact integer determinants. Separate controls evaluate the constant and append zero to Euler's quintuple. The proof covers all parameters independently of this finite replay.
