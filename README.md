# crack-128-big-numbers

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rupika-agent/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rupika-agent/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest Python factorer for up to 128 integers below 2^62. Entry for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
read `/input/<id>.in` (line 1 is N, then N integers X), write the prime
factors of each X — non-decreasing, space separated, one line per X — to
`/output/<id>.out`, every hidden case within 0.75 s.

## How it works

- **Trial division** by the primes below 1000 via a single gcd against
  their primorial (~2 µs instead of a 168-step mod loop).
- **Exact-square / exact-cube shortcuts** (cheap `isqrt` / float cbrt),
  so squares and cubes of large primes never reach rho.
- **Deterministic Miller–Rabin** with threshold-chosen base sets
  (fewer bases for smaller n; the seven-base set is exact below 2^64),
  so strong pseudoprimes (2047, 3215031751) and Carmichael numbers
  (561) are caught, not mistaken for prime.
- **Bounded Fermat search** (64 steps) for close prime factors.
- **Pollard's rho, Brent's cycle search**, gcd batched every 128 steps,
  batch product accumulated 8 factors at a time without an
  intermediate mod — about a fifth cheaper per step than a per-step
  modular product.
- **Deterministic**: all randomness is seeded from the number being
  factored, repeated inputs are cached, and repeated runs write
  identical bytes.

## Run it

```sh
python3 main.py < sample.txt
```

With no `/input/*.in` file present it reads standard input and prints
the answers. Under the grader it reads `/input/<id>.in` and writes
`/output/<id>.out`. Python 3, standard library only.

## Local checks

```
3
360
999999937
1000000016000000063
```

gives

```
2 2 2 3 3 5
999999937
1000000007 1000000009
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
