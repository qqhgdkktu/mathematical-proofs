# Rainbow bicliques in balanced eight-colorings

[Mikita Aharodni](https://github.com/qqhgdkktu) with OpenAI Codex · 29 December 2026

[Proof and reproduction](fifteen.md) · [C++ checker](fifteen.cpp) · [Python replay](replay_fifteen.py) · [Separating example](fifteen_example.py)

**Partial theorem for [Erdős 811](https://www.erdosproblems.com/forum/thread/811).**
There are constants $\delta>0$ and $d_0$ such that for every even $d\ge d_0$
the following holds. Color the edges of $K_{8d+1}$ so that each vertex has
degree $d$ in each of eight colors. If at most $\delta d^2$ recolorings
produce a partition into at most fifteen twin classes, the original
coloring has at least $\delta d^6$ rainbow copies of $K_{2,4}$.
A twin class has one internal color and each outside vertex sends a single
color into it. The eight cross edges of a rainbow copy all differ in color.

The [earlier two-full-class theorem](https://github.com/1337isnot1337/solved-conjectures/pull/3847)
takes care of up to fourteen classes. With fifteen, the remaining case has
one full class and seven pairs in each row. Counting agreements between
rows forces a sum of at least ten. Two implementations give a maximum of
eight over all 52 representative cases. The [construction](fifteen.md#why-the-extra-case-matters)
shows why the earlier two-class hypothesis need not hold.

This research note is open to review in the [eight-color discussion](https://github.com/1337isnot1337/solved-conjectures/issues/3074).
The two programs test the same mathematical reduction. The argument has
no external referee report or Lean proof. It leaves unrestricted colorings open.
