#!/usr/bin/env python3
"""Build hidden-test-like stress inputs (deterministic, seeded) and time
main.py on them, verifying every answer against construction."""
import random, subprocess, sys, time
sys.path.insert(0, ".")
from main import is_prime

rng = random.Random(20261215)

def next_prime(lo, hi):
    while True:
        n = rng.randrange(lo, hi) | 1
        if is_prime(n):
            return n

def semi(lo, hi):
    return next_prime(lo, hi) * next_prime(lo, hi)

def _f(n):
    # factor by trial division (small n only in this generator)
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d); n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out

tests = {}

# T1: worst-case mix per the rules: 5 hard semiprimes (both factors
# > 2^28, near 2^31), 6 medium (both > 2^24), rest mixed.
xs, ans = [], []
for _ in range(5):
    p, q = next_prime(2**30, 2**31), next_prime(2**30, 2**31)
    xs.append(p * q); ans.append(sorted([p, q]))
for _ in range(6):
    p, q = next_prime(2**24, 2**25), next_prime(2**24, 2**25)
    xs.append(p * q); ans.append(sorted([p, q]))
for _ in range(40):  # small prime x large prime
    p = next_prime(10**3, 10**9)
    q = next_prime(10**6, (2**62 - 1) // p)
    xs.append(p * q); ans.append(sorted([p, q]))
for _ in range(30):  # primes of every size
    xs.append(next_prime(2, 2**62 - 1)); ans.append([xs[-1]])
for _ in range(20):  # smooth / small factors
    n = 1
    for _ in range(rng.randrange(2, 12)):
        n *= rng.choice([2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31])
    xs.append(n); ans.append(sorted(_f(n)))
for _ in range(10):  # prime powers
    p = next_prime(10**3, 2**20)
    e = rng.choice([2, 2, 3])
    xs.append(p ** e); ans.append(sorted([p] * e))
for _ in range(17):  # products of 3-4 primes of 2^12..2^20, kept < 2^62
    k = rng.choice([3, 4])
    facs = [next_prime(2**12, 2**15) for _ in range(k)]
    n = 1
    for f in facs:
        n *= f
    xs.append(n); ans.append(sorted(facs))
tests["T1 worst-case mix (128)"] = (xs, ans)

# T2: pure hard case, 5 semiprimes near 2^31 only (isolates rho cost)
xs, ans = [], []
for _ in range(5):
    p, q = next_prime(2**30, 2**31), next_prime(2**30, 2**31)
    xs.append(p * q); ans.append(sorted([p, q]))
tests["T2 5x near-2^31 semiprime"] = (xs, ans)

# T3: 128 large primes (MR cost)
xs = [next_prime(2**60, 2**62 - 1) for _ in range(128)]
tests["T3 128 large primes"] = (xs, [[x] for x in xs])

# T4: 128 semiprimes near 2^31 (NOT a legal hidden test; measures ceiling)
xs, ans = [], []
for _ in range(128):
    p, q = next_prime(2**30, 2**31), next_prime(2**30, 2**31)
    xs.append(p * q); ans.append(sorted([p, q]))
tests["T4 128x near-2^31 semiprime (ceiling)"] = (xs, ans)

for name, (xs, ans) in tests.items():
    inp = f"{len(xs)}\n" + "\n".join(map(str, xs)) + "\n"
    t0 = time.perf_counter()
    r = subprocess.run([sys.executable, "main.py"], input=inp.encode(),
                       capture_output=True)
    dt = time.perf_counter() - t0
    assert r.returncode == 0, r.stderr.decode()
    lines = r.stdout.decode().strip().split("\n")
    assert len(lines) == len(xs), (name, len(lines), len(xs))
    bad = 0
    for x, line, exp in zip(xs, lines, ans):
        facs = list(map(int, line.split()))
        prod = 1
        for f in facs:
            prod *= f
            assert is_prime(f), f"{name}: {x} factor {f} not prime"
        assert prod == x, f"{name}: {x} product mismatch"
        if exp is not None and facs != exp:
            bad += 1
    print(f"{name}: {dt:.3f}s wall (incl. startup), exact={sum(1 for e in ans if e is not None) - bad}/{sum(1 for e in ans if e is not None)}")
