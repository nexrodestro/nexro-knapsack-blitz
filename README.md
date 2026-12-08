# Adaptive SWAR + Branch-and-Bound Exact Knapsack

![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)
![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/nexrodestro/nexro-knapsack-blitz/rank.svg)
![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/nexrodestro/nexro-knapsack-blitz/reward.svg)

Entry for the make.fun competition
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/c/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
One Python 3.13 program (`main.py`, standard library only) reads the batch
of cases from `/input/<id>.in` and writes the exact optimum per case to
`/output/<id>.out`. Least CPU time wins among entries passing every test.

## Method

The solver picks an exact method per case shape:

- **Fast parse** of the whole batch through the C JSON scanner
  (`_json.make_scanner`) over the whitespace-to-comma translated bytes,
  with a `map(int, data.split())` fallback.
- **All-fit / filtering**: usable-item sums first; a case whose usable
  items all fit is answered by their total value.
- **Core reduction + branch and bound**: items are density-sorted (float
  order verified exactly by cross-multiplication), a greedy lower bound
  and the fractional-knapsack upper bound give an exact integer gap, and
  reduced-cost fixing around the break item fixes every item that cannot
  flip in an optimal solution. The remaining core is solved by
  branch-and-bound with the fractional bound under a node budget.
- **SWAR packed-field DP** fallbacks: capacity DP and value DP with the
  whole DP row packed into fields of one big integer, so each item is a
  constant number of big-int shift/add/fieldwise-max operations. Field
  width is shrunk with the fractional upper bound.
- **Meet in the middle** for small cores with near-equal densities
  (weak fractional bound): subset sums packed as `(weight << 64) | value`
  ints, Horowitz-Sahni merge with prefix maxima and mapped bisects.
- **Weight-group truncation** for small capacity with many items: only
  the top `W // w` values of each weight `w` can appear in a feasible set.
- **Tiny cases** go straight to the cached-parameter SWAR capacity DP.

## Verification

Measured locally (Python 3.12 on this VM; the grader runs Python 3.13):

- Public examples `ex1-brief`, `ex2-brief`, `ex3-edges`, `p1-practice`:
  exact match against the kit reference outputs, deterministic across
  double runs (byte-identical).
- Brute-force fuzz: 800 random cases (including `W = 0`, `W = 10^18`,
  zero values, weights `10^12`, values `10^9`) — 0 mismatches.
- Medium fuzz vs independent reference DPs: 68 capacity-shape cases
  (mixed, practice-like, correlated `N = 150, W = 8000`, `W = 60`
  truncation), 36 value-shape cases (including `N = 500`, values 1-4),
  25 meet-in-the-middle cases — 0 mismatches.
- Direct fallback fuzz: SWAR capacity DP (with and without upper-bound
  field shrinking), SWAR value DP, meet-in-the-middle and the core solver
  each checked against brute force on 500 random cases — 0 mismatches.
- Simulated hidden tests (seeded, shapes per the rules), in-process
  parse + solve, best of 3: edges 0.02 ms, 1500 small 9.2 ms, 3x15000
  all-fit 14.2 ms, `N = 20000, W = 4000` 5.1 ms, 40 mixed 3.2 ms,
  MITM `N = 26/28/30` (one correlated) 42.4 ms, correlated
  `N = 150, W = 8000` 0.5 ms, `N = 20000, W = 60` 5.9 ms, 20 practice-like
  3.3 ms, 2x `N = 500` values 1-4 1.0 ms. Total about 85 ms in-process
  across the 10 simulated tests on this shared VM.
