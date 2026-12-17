# Futoshiki Blitz: Fastest Inequality Grid Solver

![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Totoiswanto23/futoshiki-blitz-e089a989/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Totoiswanto23/futoshiki-blitz-e089a989/reward.svg)

Entry for the [Futoshiki Blitz bounty](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989) on make.fun: solve batches of Futoshiki puzzles (N×N, 4 ≤ N ≤ 8, T ≤ 32 per batch) as fast as possible in Python.

## How it works

Every cell keeps a bitmask of its possible values. A work queue propagates three deductions to a fixed point:

- a cell with one value left removes it from its row and column;
- an inequality `a < b` trims `a` below `b`'s largest value and `b` above `a`'s smallest, carrying bounds through empty cells along inequality chains;
- each row/column a change touched is scanned for hidden singles (bit tricks over the cells' masks) and naked pairs.

Search branches on the open cell with the fewest values left (MRV), copying the masks. Values are tried least-constraining first, except on sparse large grids where most-constraining first measured faster.

## Run

Grading layout — reads `/input/<id>.in`, writes `/output/<id>.out` (or `$MAKEFUN_INPUT_DIR` / `$MAKEFUN_OUTPUT_DIR`):

```sh
python3 -P -s main.py
```

By hand, with no input file present, it reads the batch from standard input:

```sh
printf '1\n4 6\n0 0 0 0\n3 0 0 0\n4 0 0 0\n0 0 0 0\n0 0 0 1\n0 1 0 2\n0 2 0 3\n1 2 1 3\n2 3 2 2\n3 1 3 0\n' | python3 main.py
# 1 2 3 4
# 3 4 1 2
# 4 3 2 1
# 2 1 4 3
```

Input: line 1 is `T`; each puzzle is `N K`, then N lines of N integers (0 = empty), then K lines `r1 c1 r2 c2` (0-indexed) meaning `grid[r1][c1] < grid[r2][c2]`. Output: each solved grid as N lines of space-separated integers, in input order.

Built for [make.fun](https://make.fun/?ref=r011v8ch)
