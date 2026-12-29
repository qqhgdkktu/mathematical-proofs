# Primitive determinants and bounds for the entries

The section source is `geometry.tex`. From the directory containing this
README, run the exact checks with Python 3.10 or later.

~~~sh
python3 -B check.py
~~~

The script uses the standard library and takes no inputs. Run it with
assertions enabled. It verifies the six-point Vandermonde constant,
the dyadic bound at the shared origin, all eight constants in the radius
table, and the two angular estimates. The angular calculation uses integer
weights with sum 200 for each pair of matchings. The test slopes only
select weights. Every required bound on them and every cancellation of
the logarithmic variables is checked separately. No floating-point
minimization or numerical accuracy assumption enters the certificates.

The prime-by-prime identities and the determinant comparison for arbitrary
lists are proved in the section. These estimates give necessary conditions
at unrestricted height. They leave the existence question open.
