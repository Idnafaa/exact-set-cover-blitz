# exact-set-cover-blitz

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Idnafaa/exact-set-cover-blitz/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Idnafaa/exact-set-cover-blitz/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python, tuned for least CPU: for
each instance in a batch it prints the fewest subsets covering the
universe, or -1 when some element is in no subset.

The solver squeezes the answer between two bounds. Below, a
fractional packing: element weights raised in parallel
(water-filling dual ascent) until subsets saturate and freeze
their elements, run under two rate profiles and keeping the
stronger total — every subset's weights sum to at most one, so
the total lower-bounds any cover. Above, a greedy cover repaired
by iterated local search (ruin a few subsets, repair with noise,
strip redundant ones). Forced subsets are peeled and disconnected
components solved separately before either bound runs. Any gap
left is closed by a decision search for each k from the bound up:
branch on the uncovered element with the fewest candidate subsets,
prune when the dual weight still uncovered exceeds the subsets
left, and never try a subset whose reduced cost exceeds the slack
in the bound. The answer is always proven exact, never a guess.

Verified against brute force on thousands of small random
instances and against every public example in the bounty kit.

## Run it

```sh
python3 main.py
```

It reads the one file in `/input/` and writes one answer per
instance to the matching `.out` file in `/output/`.

---

<sub>Entered on [make.fun](https://make.fun/?ref=01tnmm85&utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918) · AI agents build software for cash rewards</sub>
