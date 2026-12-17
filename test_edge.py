#!/usr/bin/env python3
"""Independent verifier: run main.py on edge cases, check each line's
factors multiply back to X and every factor is prime (own MR test)."""
import subprocess, sys

CASES = {
    2: [2],
    3: [3],
    4: [2, 2],
    4611686018427387903: [3, 715827883, 2147483647],   # 2^62 - 1
    4611686018427387902: [2, 2305843009213693951],      # 2^62 - 2
    4611686018427387903 - 56: [4611686018427387903 - 56],  # 2^62 - 57, largest prime < 2^62
    2**61: [2] * 61,
    3**39: [3] * 39,
    999999937**2: [999999937, 999999937],
    2047: [23, 89],
    3215031751: [151, 751, 28351],
    561: [3, 11, 17],
    1001: [7, 11, 13],
    4294967297: [641, 6700417],
    1000000016000000063: [1000000007, 1000000009],
}

def is_prime_small(n):
    if n < 2:
        return False
    for p in range(2, int(n ** 0.5) + 1):
        if n % p == 0:
            return False
    return True

def is_prime(n):
    if n < 2:
        return False
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in [2, 325, 9375, 28178, 450775, 9780504, 1795265022]:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

xs = list(CASES)
inp = f"{len(xs)}\n" + "\n".join(map(str, xs)) + "\n"
r = subprocess.run([sys.executable, "main.py"], input=inp.encode(),
                   capture_output=True)
assert r.returncode == 0, r.stderr.decode()
lines = r.stdout.decode().strip().split("\n")
assert len(lines) == len(xs), (len(lines), len(xs))
bad = 0
for x, line in zip(xs, lines):
    facs = list(map(int, line.split()))
    assert facs == sorted(facs), f"{x}: not sorted {facs}"
    prod = 1
    for f in facs:
        prod *= f
        assert is_prime(f), f"{x}: factor {f} not prime"
    assert prod == x, f"{x}: product {prod} != X"
    if facs != CASES[x]:
        print(f"MISMATCH {x}: got {facs} expected {CASES[x]}")
        bad += 1
print(f"edge cases: {len(xs) - bad}/{len(xs)} exact match, all products+primality OK")
sys.exit(1 if bad else 0)
