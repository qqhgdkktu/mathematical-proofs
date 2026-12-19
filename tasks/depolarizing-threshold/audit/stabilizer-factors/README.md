# Verifying stabilizer spectators and the one-qubit code calculation

Mikita Aharodni, 17 December 2026. Research code prepared with OpenAI Codex. The materials are supplied for review and reproduction under rStation's publication terms. No additional software license is granted. NumPy and python-flint are third-party dependencies distributed separately.

Use CPython 3.12 with assertions enabled. From the directory containing this file run

    python3.12 -m venv .venv
    . .venv/bin/activate
    python -m pip install -r requirements.txt
    python -B replay.py

The replay needs no network and ends with REPLAY PASS. It checks SHA256SUMS first. All paths below are relative to this directory.

* envelope.py is the new test at visibility 1/sqrt(2). It traverses 309 representatives, checks the signed mass arrays by two methods and certifies the moment inequalities on 60,845 sectors. In order, the output columns are block length, graph representatives, labeled graphs (extensions before grouping for eight), nonzero sectors and exact ties. It certifies G below 999/1000 and a strictly negative sum of the first and second moments for every nonzero sector. It also checks a sector where bounding the one-sided norm by 1/sqrt(2) fails. The required final line is ENVELOPE PASS.
* control.py runs floating-point regression tests including a noise value on the violating side. These tests are separate from the proof.
* orbits.py, extend.py, graph.py and direct_cosets.py generate the graph records and signed weights without stored orbit data.
* symbolic.py checks the general Bloch formula. audit.py checks the small graph enumeration, weights and negative controls. cover.py checks the polynomial inequalities over the entire simplex, delegating 99 sectors to the analytic calculation. The required last lines include TOTAL 49 33867 2097 56592 99 and COVER PASS.
* sharp/sharp.py checks the determinant identities, endpoint signs, minimizer and isolating polynomial. sharp/graph_check.py solves the full physical problem for selected exact controls. sharp/small.py checks the phase-sensitive example. The additional background in sharp/README.md is in Russian. The paper gives the argument in English.

The finite core and graph routines are from the author's [previous computational notes](https://github.com/qqhgdkktu/mathematical-proofs/tree/71215368ed09f99d6063a68e8cac1111fed15fe3/tasks/depolarizing-threshold/audit/update-20261216). The product theorem, moment test, tensor controls and combined replay are specific to this submission.
