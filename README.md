<!-- schedule: dev ends 2026-12-11T22:00Z (05:00 WIB 12 Des), final heat net-null cpu_us, paid Top 3 -->
# Exact Knapsack v5 — Core-Fixed BnB, Packed Pareto MITM, SWAR DP

[![make.fun competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![make.fun rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v5/rank.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![make.fun reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hioraeriska/knapsack-blitz-v5/reward.svg)](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
Python 3.13, standard library only. Reads `/input/<id>.in`, writes
`/output/<id>.out`, one exact optimum per case.

Dispatch per published shape: flat integer parse; all-fit fast exit via
C-level sums; cached-pattern SWAR capacity DP for tiny and small-capacity
grouped cases; reduced-cost core fixing around the LP break item with an
exact integer threshold, then core SWAR / Dantzig branch-and-bound /
packed Pareto meet-in-the-middle by core size and capacity; correlated
small cases go straight to meet-in-the-middle with per-doubling frontier
cuts and a packed-threshold combine walk.

MIT licensed; see `LICENSE`.
