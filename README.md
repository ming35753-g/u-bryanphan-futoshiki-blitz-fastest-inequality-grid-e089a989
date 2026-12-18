# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/ming35753-g/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/ming35753-g/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast Python solver for batches of Futoshiki puzzles (grid sizes
4×4 to 8×8): fill each grid with 1..N so every row and column holds
each number once, givens are kept, and every inequality holds.

## How it works

Every cell keeps a bitmask of its still-possible values. A work queue
propagates every shrinkage:

- a cell reduced to one value removes that value from its row and
  column peers (naked singles, cascading);
- an inequality `a < b` trims `b` to values above `a`'s smallest
  remaining value and `a` to values below `b`'s largest remaining
  value — because the queue re-fires whenever either side shrinks,
  bounds travel through chains of still-empty cells, not only past
  filled ones;
- once the queue drains, each row/column that changed since its last
  scan is checked for hidden singles (a value fitting in exactly one
  cell of the unit, found with a two-accumulator bit trick) and naked
  pairs (two cells holding the same two values claim them).

Search branches on the open cell with the fewest remaining values
(ties broken by inequality degree), trying first the value that
appears in the most peer domains, copying the small domain list per
branch.

These choices were measured, not guessed, on locally generated
minimal-clue puzzles (random Latin squares, clues removed one at a
time while the solution stayed unique — the same recipe the bounty
describes for its hidden tests): hidden singles cut search nodes by
roughly 45× versus queue propagation alone, dirty-unit tracking cut
total CPU by about a fifth, naked pairs cut nodes by a quarter, and
the most-constraining value order beat plain ascending/descending.
Root probing and hidden pairs cut nodes but cost more time than they
saved, so they are not used.

## Run

The program reads the batch from the single `.in` file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes the solved grids
to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default
`/output`). With no input file present it falls back to stdin/stdout:

```sh
python3 main.py < sample.txt
```

## Test / benchmark

```sh
python3 test_bench.py
```

generates random puzzles of every size, validates every solution
against the rules (rows/columns are permutations, givens kept,
inequalities hold), times a hard 8×8 batch, and runs a plain
backtracking baseline (fixed cell order, inequalities checked only
against filled cells) under a node cap for comparison.

## License

MIT — see [LICENSE](LICENSE).
