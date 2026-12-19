# Primary finite checks

Use the commands in [the proof](../triple-teams.md) from the directory above this one.
Their expected outputs are finalprices.log and finalnine.log.
The supplementary checks below accompany the [upstream research PR](https://github.com/1337isnot1337/solved-conjectures/pull/2637).

## Extra checks from this directory

```sh
c++ -std=c++20 -O3 all_first.cpp -o /tmp/wild-nine-replay
/tmp/wild-nine-replay
python3 direct.py
```

The C++ program fixes only the first matching on nine teams. Its five
integers give the number of labelled completions, minimum and maximum
numbers of good unoriented circles, and the frequencies of those extremes.
This check concerns the good-circle counts before adding exceptions.

The Python program reconstructs one matching for each five-team profile
and counts actual components after contraction. The two input files d5all
and d5 record the cut counts used for comparison. Each line beginning with
z gives a team mask, the expected cut count, then pairs encoded by 5*i+j.
Repeated entries use distinct vertices. The direct computation adds
2^(components-1)-1 for each choice of circle and marks. This gives
the number of nonempty unions of components away from the missing point.
Use Python with assertions enabled.

All checks were run locally. No formal verification or outside review.
