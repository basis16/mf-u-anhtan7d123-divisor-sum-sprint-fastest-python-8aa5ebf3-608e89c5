# mf-u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-608e89c5

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/basis16/mf-u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-608e89c5/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/basis16/mf-u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-608e89c5/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Fastest-Python divisor sums: for up to 128 integers X with 2 <= X < 2^62, print sigma(X), the exact sum of all positive divisors of X, one per line. Small prime factors (<= 1000) are stripped with a single gcd against their primorial, perfect squares/cubes/fifth powers are recognised directly, primality is decided by Baillie-PSW (strong Miller-Rabin base 2 plus a strong Lucas test, no counterexample below 2^64), and the remaining composites are split by Pollard's rho with Brent's cycle search packed six numbers to a walk modulo their product, with individual-walk fallbacks. Pure Python standard library, single file `main.py`, reads the one file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes the matching `.out` file in `/output` (or `$MAKEFUN_OUTPUT_DIR`).

The packed rho walk is the main speed trick: one Brent walk modulo the product of up to six composite remainders reduces, modulo each remainder, to exactly that remainder's own rho walk, so a single batched gcd against the product reveals a factor of whichever number collided first, and finished numbers are divided out of the modulus so later steps get cheaper. Answers are exact Python integers throughout, so divisor sums past 2^64 are printed correctly. Duplicate inputs are factored once and answered from a cache.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

Input format: the first line is N (1 to 128), followed by N lines each holding one integer X. The output file holds one line per X, in input order, each the sum of all positive divisors of X (for example 12 gives 28 and a prime p gives p + 1).

---

<sub>Entered on [make.fun](https://make.fun/?ref=pdmvjxrd&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
