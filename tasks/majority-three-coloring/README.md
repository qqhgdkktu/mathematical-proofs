# Majority choice at minimum outdegree 73

Research by Mikita Aharodni with OpenAI Codex assisting in the argument, implementation and computational audit. [Research PR #2705](https://github.com/1337isnot1337/solved-conjectures/pull/2705) · [Issue #2572](https://github.com/1337isnot1337/solved-conjectures/issues/2572)

[Question 4 of Kreutzer, Oum, Seymour, van der Zypen and Wood](https://arxiv.org/abs/1608.03040) asks whether every finite regular digraph has a three-coloring in which each vertex matches at most half its out-neighbors.

**Partial result.** The [written proof](CAPACITY-REPAIR.md) gives majority choice from arbitrary lists of three colors through order **4,874** for every finite loopless digraph of minimum outdegree at least 73 without parallel arcs. Opposite arcs are allowed. At larger orders one can satisfy any prescribed set of 4,874 vertices of outdegree at least 73, with no bound on matches elsewhere. The note also gives seven sufficient block conditions and a bound for growing minimum outdegree. **The unrestricted 73-regular case remains open.** No Lean formalization or independent mathematical review.

The argument starts with independent random colors. Each vertex that fails has two alternatives. The slack at predecessors determines an order in which the initially failing vertices can change colors without creating a new violation. The probability estimate handles overlapping neighborhoods.

## Regular degree 73 at arbitrary order

The [second proof](OVERLAP.md) uses three common colors. It gives at least 2.9434^n valid colorings if every pair has at most four common successors or if every pair of closed outgoing neighborhoods intersects in at most five vertices. A separate bound of 1.8^n applies if a single partition into blocks of size at most three puts each outgoing neighborhood in at most 47 blocks. Without either type of restriction, the proof gives a starting coloring permitting any one violation to be repaired individually.

Run the [five standard-library scripts](OVERLAP.md#reproducible-checks-and-scope) with Python 3.9 or later from this directory. The normalized bounds are below 0.905 and 0.932. The second calculation checks all 36 ordered terms for each cap. The block calculation checks 341 profiles. The tests cover 360,452 small colorings and all nine assignments to the two bad vertices of the 897-vertex example.

## Reproduction

Run in this directory with assertions enabled. All inputs are generated internally. The local runs used CPython 3.14.2 and only the standard library.

```sh
python3 -I -B check_capacity_repair.py
python3 -I -B audit/direct_powers.py
python3 -I -B audit/baselines.py
python3 -I -B audit/small_cases.py
python3 -I -B audit/small_cases.py --local
```

- [Integer checker](check_capacity_repair.py). The last line is `PASS, total comparisons 3911`. The seven rows give order bounds 4,874, 2,653, 1,430, 763, 406, 217 and 118. At minimum outdegree 73 the upper bound on the expected total score plus danger count is below 0.99983916 at order 4,874.
- [Second calculation](audit/direct_powers.py). The final count is `3911`. It computes the binomial tails by recurrence, uses direct powers with directed rounding, and sums by parts twice. The decimal summaries are for display. In these seven rows two alternatives cannot both attain the danger threshold when the initial color violates the test, so counting their union reproduces the bound in the proof.
- [Baselines](audit/baselines.py). The simple independent-color first moment works through order 614 and the common-palette equitable first moment through 966 for outdegree 73. These are limits of the indicated calculations.
- [Small cases](audit/small_cases.py). Both modes evaluate 1,284,012 initial colorings over 4,540 test systems. They enumerate all choices of two successors per vertex on four vertices and three successors per vertex on five vertices for two list assignments and two caps. Another 120 systems on seven vertices use seed 137. For a fixed tie order, all eligible recoloring branches are explored when the criterion applies. The global and local modes check 420,403 and 420,693 nonempty terminal branches respectively. Each mode also checks the expected score inequality by exact counting. These runs test the repair argument on small examples. They do not enumerate degree-73 graphs.
