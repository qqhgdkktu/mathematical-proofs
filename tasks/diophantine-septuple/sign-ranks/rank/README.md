# Reproducing the rank and fixed-face calculations

Use Python 3.10 or later with assertions enabled. All three scripts use the standard library only and read no input files. From the directory containing this README run

    python3 -B joint_rank.py
    python3 -B check_points.py
    python3 -B check_face.py

## Rank bound

The proof in rank.tex reduces the six Jacobian bounds to finite-dimensional binary data. The script joint_rank.py enumerates all projected choices of the three free cancellation vectors. It sets the other three by the four vertex equations, computes ranks by binary elimination and tests every permissible choice of a partition of rank one. The final column omits the extra sign condition on that partition.

    delta cases no_low one_low min_face max_face relaxed
    0 524 194 192 28 35 192
    1 524 224 226 34 39 222
    3 520 224 240 35 40 222
    8 4108 242 240 37 43 240

The four encodings represent the zero class, a singleton class, a partition class and an independent class. The face columns give separate minima for the smallest and largest face. The cases include projected assignments that may have no arithmetic realization. These are lower bounds on ranks required by the four-factor construction.

The script check_points.py is a diagnostic on rational data. It constructs six odd multiples on the curve with parameter 7 and checks the quartic argument on 72 oriented face choices, 216 half-point doublings and 648 paired character identities. It also checks the partial configuration from indices 3 and 5. The proof of the character identity at arbitrary valuations and of the bound on eleven self-cubics is in rank.tex.

## The individual face

The proof in face.tex fixes 1081/119 and 289/23. The script check_face.py recomputes the following data.

* The three split two-descent computations have 26, 24 and 22 columns and constraint ranks 23, 21 and 19. At each relevant place the script finds independent witnesses up to the exact local image dimension.
* The catalogue has 768 possible correction vectors. A separate diagnostic compares the closed correction formula to ten duplications in 968 cases.
* The sieve at 29 and 61 has 841 and 3752 distinct parameter residues, giving 29 and 92 images. The vector counts drop to 20 and then one. Classical division polynomials and the homogeneous multiplication recurrence are compared at every tested residue.
* The base vector forces divisibility by 29 squared. The two derivatives are 27 and 28 modulo 29.

The final exclusion of nonzero parameters at all greater depths uses the variation estimate and the derivative argument in face.tex. Neither the finite enumeration nor the diagnostic point checks alone prove the theorem. No general existence or nonexistence conclusion for rational Diophantine septuples follows from these calculations.
