#!/usr/bin/env python3
"""Fast prime factorisation for up to 128 integers below 2^62.

make.fun bounty: Crack 128 Big Numbers: Fastest Python Factorer.
Reads /input/<id>.in (program/v1 harness) or, when no /input file exists,
standard input; writes the prime factors of each X, one line per X, in
non-decreasing order, space separated, to /output/<id>.out (or stdout in
stdin mode). Every hidden case must finish within 0.75 s wall time,
Python's start included, and the least CPU time wins, so the factoring
path is tuned for speed:

* trial division by the primes below 1000 via one gcd against their
  primorial (about 2 us, instead of a 168-step mod loop);
* exact-square and exact-cube shortcuts (cheap isqrt / float cbrt);
* deterministic Miller-Rabin with threshold-chosen base sets (fewer
  bases for smaller n; the seven-base set is exact below 2^64, so
  strong pseudoprimes such as 2047 and 3215031751 and Carmichael
  numbers such as 561 are caught, not mistaken for prime);
* a bounded Fermat search (64 steps) for close prime factors;
* Pollard's rho with Brent's cycle search, gcd batched every 128
  steps, and the batch product accumulated 8 factors at a time
  without an intermediate mod, which cuts the inner-loop cost by
  roughly a fifth.

All randomness is seeded deterministically from the number being
factored, so repeated runs write identical bytes.

Performance note: the rho inner loops keep the iteration
``y = (y*y + c) % n`` inlined on purpose -- routing every step
through a helper call costs several percent over millions of
iterations. Helpers live on the cold paths only.
"""

import os
import sys
from math import gcd, isqrt
from random import Random


# ======================================================================
# Constants
# ======================================================================

_SMALL_LIMIT = 1000        # trial-division ceiling (168 primes)
_SMALL_SQUARE = _SMALL_LIMIT * _SMALL_LIMIT
_FERMAT_LIMIT = 64         # bounded Fermat search steps
_RHO_BATCH = 128           # gcd batching interval inside Brent's search
_RHO_ACCUM = 8             # differences accumulated per batch product
_RHO_SEED_XOR = 0x9E3779B97F4A7C15   # rho seed xor (golden-ratio bits)
_CUBE_WINDOW = 2           # float-cbrt correction window (+/-)
_ENTRY_NAME = "entry.txt"  # transcript entry written beside the .out


# ======================================================================
# Sieve and primorial
# ======================================================================

def _sieve(limit):
    """Return the list of primes up to ``limit`` (Eratosthenes)."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            step = p
            start = p * p
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [p for p, is_p in enumerate(sieve) if is_p]


def _primorial(primes):
    """Return the product of ``primes`` (used for one-gcd trial division)."""
    prod = 1
    for p in primes:
        prod *= p
    return prod


_PRIMES = _sieve(_SMALL_LIMIT)   # 168 primes, trial division up to 1000
_PRIMORIAL = _primorial(_PRIMES)  # product of the primes below 1000


# ======================================================================
# Miller-Rabin primality test
# ======================================================================
# Threshold-chosen base sets, each deterministic below its bound
# (Jaeschke / Sinclair). The last set decides every n < 2^64.

def _mr_bases(n):
    """Return the deterministic Miller-Rabin base set for ``n``."""
    if n < 2047:
        return (2,)
    if n < 1373653:
        return (2, 3)
    if n < 9080191:
        return (31, 73)
    if n < 25326001:
        return (2, 3, 5)
    if n < 3215031751:
        return (2, 3, 5, 7)
    if n < 4759123141:
        return (2, 7, 61)
    if n < 2152302898747:
        return (2, 3, 5, 7, 11)
    if n < 3474749660383:
        return (2, 3, 5, 7, 11, 13, 17)
    if n < 341550071728321:
        return (2, 3, 5, 7, 11, 13, 17)
    if n < 3825123056546413051:
        return (2, 3, 5, 7, 11, 13, 17, 19, 23)
    return (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _split_pow2(m):
    """Split ``m`` as ``d * 2**s`` with ``d`` odd; return ``(d, s)``."""
    d = m
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    return d, s


def _mr_witness(a, d, s, n):
    """One Miller-Rabin round: True if base a witnesses compositeness."""
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return False
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return False
    return True


def is_prime(n):
    """Deterministic primality test, exact for every n < 2^64."""
    if n < 2:
        return False
    d, s = _split_pow2(n - 1)
    for a in _mr_bases(n):
        if a % n == 0:
            continue
        if _mr_witness(a, d, s, n):
            return False
    return True


# ======================================================================
# Small-factor trial division
# ======================================================================

def _strip_small(n, out):
    """Remove every prime factor below 1000 from n, appending them to
    out. One gcd against the primorial finds whether any such factor
    exists at all, which is ~20x cheaper than a 168-step mod loop."""
    g = gcd(n, _PRIMORIAL)
    if g == 1:
        return n
    for p in _PRIMES:
        if p * p > g:
            break
        if g % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            while g % p == 0:
                g //= p
            if g == 1:
                break
    if g > 1:
        # Whatever is left of g is itself a prime below 1000.
        while n % g == 0:
            out.append(g)
            n //= g
    return n


# ======================================================================
# Fermat search
# ======================================================================

def _fermat(n, limit=_FERMAT_LIMIT):
    """Bounded Fermat search: finds a factor when the two primes are
    close (a few steps for the public sample). Returns 0 on failure."""
    a = isqrt(n) + 1
    for _ in range(limit):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            d = a - b
            if d > 1:
                return d
        a += 1
    return 0


# ======================================================================
# Pollard's rho (Brent's cycle search)
# ======================================================================
# Gcd batched every _RHO_BATCH steps. The batch product q is accumulated
# _RHO_ACCUM differences at a time without an intermediate mod (the
# differences are signed, which is fine: gcd(q mod n, n) is unchanged
# by the signs). Seeded per number, so the run is reproducible.

def _rho_step(y, c, n):
    """One rho iteration: ``y = (y*y + c) mod n``. Cold paths only;
    the hot loops inline this expression to avoid call overhead."""
    return (y * y + c) % n


def _rho_walk_back(x, ys, c, n, g):
    """Batch gcd swallowed the factor; walk back one step at a time
    from the last checkpoint until a factor shows up."""
    while True:
        ys = _rho_step(ys, c, n)
        g = gcd(x - ys, n)
        if g > 1:
            return g


def _rho(n):
    """Return a non-trivial factor of composite odd ``n``."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    rng = Random(n ^ _RHO_SEED_XOR)
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = _RHO_BATCH
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                j = 0
                while j < lim:
                    t = lim - j
                    if t > _RHO_ACCUM:
                        t = _RHO_ACCUM
                    acc = 1
                    for _ in range(t):
                        y = (y * y + c) % n
                        acc = acc * (x - y)
                    q = q * acc % n
                    j += t
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = _rho_walk_back(x, ys, c, n, g)
            if g == n:
                continue
        return g


# ======================================================================
# Factor one n
# ======================================================================

def _try_square(n, out):
    """Exact-square shortcut: a square of a large prime is far cheaper
    via isqrt than through rho (rho would need ~sqrt(p) steps to find
    p). Returns True when n was an exact square."""
    r = isqrt(n)
    if r * r == n:
        _factor(r, out)
        _factor(r, out)
        return True
    return False


def _cube_candidates(n):
    """Candidate integer cube roots of ``n`` near the float cbrt."""
    c = round(n ** (1.0 / 3.0))
    return range(c - _CUBE_WINDOW, c + _CUBE_WINDOW + 1)


def _try_cube(n, out):
    """Exact-cube shortcut (float cbrt is within 1 of the true root
    here, so a +-_CUBE_WINDOW window is ample; each candidate is
    verified by cubing). Returns True when n was an exact cube."""
    for t in _cube_candidates(n):
        if t > 1 and t * t * t == n:
            _factor(t, out)
            _factor(t, out)
            _factor(t, out)
            return True
    return False


def _factor(n, out):
    """Append the prime factors of n (any order) to out."""
    if n == 1:
        return
    n = _strip_small(n, out)
    if n == 1:
        return
    if n < _SMALL_SQUARE:
        # No prime factor below 1000 is left, and n < 1000^2, so n
        # itself is prime.
        out.append(n)
        return
    if _try_square(n, out):
        return
    if _try_cube(n, out):
        return
    if is_prime(n):
        out.append(n)
        return
    d = _fermat(n) or _rho(n)
    _factor(d, out)
    _factor(n // d, out)


def factor_all(n):
    """Return the sorted prime factors of ``n``."""
    out = []
    _factor(n, out)
    out.sort()
    return out


# ======================================================================
# I/O
# ======================================================================

def _find_input():
    """Return the first ``/input/*.in`` path, or None (stdin mode)."""
    try:
        names = sorted(fn for fn in os.listdir("/input")
                       if fn.endswith(".in"))
    except OSError:
        names = []
    if names:
        return os.path.join("/input", names[0])
    return None


def _parse_numbers(data):
    """Parse ``N`` followed by N integers from the raw input bytes."""
    nums = list(map(int, data.split()))
    if not nums:
        return []
    count = nums[0]
    return nums[1:1 + count]


def _factor_lines(xs):
    """Factor each X in ``xs`` (cached) into one output line per X."""
    cache = {}
    lines = []
    for x in xs:
        facs = cache.get(x)
        if facs is None:
            facs = factor_all(x)
            cache[x] = facs
        lines.append(" ".join(map(str, facs)))
    return lines


def _emit(blob, out_path):
    """Write the answer bytes: to the harness .out when present, always
    to /output/entry.txt as the transcript entry, and always echo to
    stdout so the run is visible either way."""
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "wb") as fh:
            fh.write(blob)
    try:
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", _ENTRY_NAME), "wb") as fh:
            fh.write(blob)
    except OSError:
        pass
    sys.stdout.buffer.write(blob)


def main():
    in_path = _find_input()
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
        stem = os.path.splitext(os.path.basename(in_path))[0]
        out_path = os.path.join("/output", stem + ".out")
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    xs = _parse_numbers(data)
    if not xs:
        return
    blob = ("\n".join(_factor_lines(xs)) + "\n").encode()
    _emit(blob, out_path)


if __name__ == "__main__":
    main()
