# Wild number of complete graphs with three-point teams

Research by Mikita Aharodni with OpenAI Codex assisting in the argument, implementation and computational audit. [Research PR #2637](https://github.com/1337isnot1337/solved-conjectures/pull/2637) · [Problem #155](https://github.com/1337isnot1337/solved-conjectures/issues/155)

[Conjecture 6.1 of Dawkins, Nappo, Tong and Zimbizi](https://arxiv.org/abs/2610.22142) asks how few shared edges suffice to connect each colour separately in every minimum proper edge colouring of a complete graph. The [proof and hypotheses](triple-teams.md) extend the circle construction in [Boruszewski’s work](https://github.com/NOELOO6/wild-number/tree/94729409d8ef452d4998e4e6e83ae3c95839bf37/cases/k15).

The note gives the conjectured values 10, 14, 18 and 22 under explicit team hypotheses at orders 15, 21, 27 and 33. A suitable vertex deletion transfers the last three conclusions to orders 22, 28 and 34. All seven unrestricted cases remain open. The argument is computer-assisted and has no independent review or Lean formalization.

## Reproduce the checks

Run in this directory with a C++20 compiler and Python 3.10 or later. The local runs used Apple Clang 21.0.0 and Python 3.14.2. The two programs generate their inputs internally. The [audit directory](audit/REPLAY.md) includes expected outputs and two supplementary checks.

```sh
out=$(mktemp -d)
c++ -O3 -std=c++20 team_prices.cpp -o "$out/check"
"$out/check" > "$out/prices"
python3 nine_teams.py > "$out/nine"
diff -u audit/finalprices.log "$out/prices"
diff -u audit/finalnine.log "$out/nine"
```
