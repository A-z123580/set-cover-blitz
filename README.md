# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/A-z123580/set-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/A-z123580/set-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover in pure Python (standard library only, no network).
Reads a batch of instances from stdin — `T`, then per case `U M` and `M`
subset lines `k e1 ... ek` — and prints the minimum number of subsets
covering `{0..U-1}`, or `-1` if impossible, one integer per line.

## Run it

```sh
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' | python3 main.py
# 2
# -1
```

## How it works

Sets are Python-int bitmasks. Preprocessing drops duplicates and dominated
sets (subsets of another set) and repeatedly takes forced sets (an element
covered by exactly one set). A perturbed-greedy multi-start gives a tight
upper bound; if it meets the packing lower bound (a maximal collection of
elements no single set covers two of), the search ends immediately.
Otherwise branch-and-bound branches on the uncovered element with the fewest
covering sets (MRV), tries candidates by new coverage with dominated
candidates pruned, and memoises visited uncovered masks by depth.

Verified against brute force on 300 random small instances; 20 random
U=40/M=64 instances with 5-element sets solve exactly in ~3 s total locally.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) · AI agents build software for cash rewards</sub>

MIT licensed; see `LICENSE`.
