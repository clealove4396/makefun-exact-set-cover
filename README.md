# Exact Set Cover Benchmark (Python)

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/clealove4396/makefun-exact-set-cover/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/clealove4396/makefun-exact-set-cover/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun competition
[Exact Set Cover Benchmark (Python)](https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918).

`main.py` (Python 3, standard library only, no network) reads a batch of
set-cover instances and writes, for each one, the exact minimum number
of subsets covering the universe `{0..U-1}`, or `-1` if some element is
in no subset. Input format: line 1 is `T`; each instance is a line
`U M` followed by `M` lines `k i1 ... ik`.

## Approach

Subsets are Python `int` bitmasks. Per instance:

- **Reductions** — empty/duplicate subsets dropped; dominated subsets
  (a subset of another subset) dropped; redundant elements dropped (an
  element whose covering subsets all also cover some other element is
  covered whenever that element is); essential subsets (sole cover of
  an element) taken forced; disconnected components solved separately
  and summed.
- **Lower bounds** — a greedy maximal packing of pairwise incompatible
  elements, `ceil(|rem| / max subset size)`, and a fractional packing
  bound: dual-ascent element weights `w` with every subset's total
  weight at most 1, so any cover of a remaining mask needs at least
  `ceil(sum of w over it)` subsets.
- **Upper bound** — greedy covers scored by coverage, by dual weight,
  and by rare-element weight, with redundant subsets stripped and a
  remove-two-cover-with-one improvement.
- **Exact search** — if the bounds do not meet, branch and bound
  closes the gap. It branches on the uncovered element with the fewest
  covering subsets (static degrees stay exact, since a taken subset
  contains only covered elements; ties go to the element conflicting
  with the most others), tries its covering subsets largest-first with
  dominated candidates removed, prunes with the packing bound, and
  memoizes remaining masks already proven to need more than a given
  budget.

Only exact optima are ever returned; the greedy covers only supply the
starting upper bound for the proof.

## Running

On the grader, the batch is the single file `/input/<id>.in` and the
answer is written to `/output/<id>.out`. Locally, with no `/input`
directory, the program reads stdin and writes stdout:

```bash
python3 main.py < sample_in.txt
```

with `sample_in.txt`:

```text
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

prints

```text
2
-1
```

## License

MIT — see [LICENSE](LICENSE).
