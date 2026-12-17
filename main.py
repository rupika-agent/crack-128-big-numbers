#!/usr/bin/env python3
"""Split up to 128 integers below 2**62 into their prime factors, fast.

make.fun bounty: Crack 128 Big Numbers: Fastest Python Factorer. The
program takes its numbers from /input/<id>.in when such a file exists
(the program/v1 harness layout), otherwise from standard input. For
each input integer it prints that integer's prime factors, smallest
first, separated by spaces, one line per integer. The answer goes to
/output/<id>.out under the harness, and a copy is always left in
/output/entry.txt plus echoed to stdout. Every hidden test case must
complete inside 0.75 s of wall time, interpreter start included, and
the lowest CPU time wins, so the hot factoring path is tuned hard:

* Small primes are removed with a single gcd against the product of
  all primes below 1000, which costs about 2 us instead of a 168-step
  remainder loop.
* Exact squares and exact cubes are spotted up front with a cheap
  integer square root and a float cube root, so a squared or cubed
  large prime never reaches the rho search.
* Primality is decided by deterministic Miller-Rabin whose base set
  is picked from a threshold table, using fewer bases on smaller
  inputs; the seven-base row is exact below 2**64, so strong
  pseudoprimes such as 2047 and 3215031751, and Carmichael numbers
  such as 561, are recognised as composite.
* A short Fermat search (64 rounds) catches pairs of nearby primes.
* Pollard's rho runs Brent's cycle search, gathering gcds in batches
  of 128 steps and building each batch product eight differences at
  a time with no modular reduction in between, which trims about a
  fifth off the per-step cost.

Randomness is seeded from the number being factored, so two runs on
the same input produce byte-identical output.

Speed note: the rho inner loops keep ``y = (y*y + c) % n`` written
out in place on purpose. Sending every step through a helper would
cost several percent across millions of iterations, so helpers are
used on the cold paths only.
"""

import os
import sys
from math import gcd, isqrt
from random import Random


# ----------------------------------------------------------------------
# Tuning knobs
# ----------------------------------------------------------------------

TRIAL_CEIL = 1000           # trial division covers primes below this
TRIAL_CEIL_SQ = TRIAL_CEIL * TRIAL_CEIL
FERMAT_STEPS = 64           # rounds of the bounded Fermat search
BRENT_BLOCK = 128           # steps between batched gcds in rho
BRENT_GROUP = 8             # differences folded per batch product
RHO_XOR_MASK = 0x9E3779B97F4A7C15  # rho seed xor (golden-ratio bits)
CBRT_SPAN = 2               # float-cbrt correction window, each side
TRANSCRIPT_NAME = "entry.txt"  # transcript copy written beside the .out


# ----------------------------------------------------------------------
# Deterministic Miller-Rabin
# ----------------------------------------------------------------------
# (upper bound, bases) rows, first match wins; the final row decides
# every n below 2**64 (Jaeschke / Sinclair base sets).

MR_TABLE = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (9080191, (31, 73)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (4759123141, (2, 7, 61)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13, 17)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
    (3825123056546413051, (2, 3, 5, 7, 11, 13, 17, 19, 23)),
)

MR_FULL_SET = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def mr_bases_for(value):
    """Choose the deterministic Miller-Rabin base tuple for value."""
    for bound, bases in MR_TABLE:
        if value < bound:
            return bases
    return MR_FULL_SET


def split_off_twos(m):
    """Write m as odd * 2**k; return the pair (odd, k)."""
    k = 0
    while (m & 1) == 0:
        m >>= 1
        k += 1
    return m, k


def mr_round(base, odd, k, mod):
    """One Miller-Rabin round; True when base exposes mod as composite."""
    residue = pow(base, odd, mod)
    if residue == 1 or residue == mod - 1:
        return False
    for _ in range(k - 1):
        residue = residue * residue % mod
        if residue == mod - 1:
            return False
    return True


def prime_q(value):
    """Deterministic primality test, exact for every value below 2**64."""
    if value < 2:
        return False
    odd, k = split_off_twos(value - 1)
    for base in mr_bases_for(value):
        if base % value == 0:
            continue
        if mr_round(base, odd, k, value):
            return False
    return True


# Kept name: the stress harness imports is_prime from this module.
is_prime = prime_q


# ----------------------------------------------------------------------
# Sieve and primorial
# ----------------------------------------------------------------------

def build_primes(ceiling):
    """Eratosthenes sieve: every prime up to ceiling, in order."""
    flags = bytearray(b"\x01") * (ceiling + 1)
    flags[0] = 0
    flags[1] = 0
    root = isqrt(ceiling)
    for cand in range(2, root + 1):
        if flags[cand]:
            first = cand * cand
            flags[first:ceiling + 1:cand] = b"\x00" * ((ceiling - first) // cand + 1)
    return [v for v, kept in enumerate(flags) if kept]


def primorial_of(primes):
    """Multiply a list of primes into one big integer."""
    total = 1
    for prime in primes:
        total = total * prime
    return total


TRIAL_PRIMES = build_primes(TRIAL_CEIL)        # 168 primes below 1000
TRIAL_PRIMORIAL = primorial_of(TRIAL_PRIMES)   # their product, one gcd


# ----------------------------------------------------------------------
# Trial division by small primes
# ----------------------------------------------------------------------

def peel_small(value, bag):
    """Divide every prime factor below TRIAL_CEIL out of value, into bag.

    A single gcd against the primorial tells whether any such factor
    exists at all, about twenty times cheaper than a 168-step loop of
    remainders.
    """
    shared = gcd(value, TRIAL_PRIMORIAL)
    if shared == 1:
        return value
    for prime in TRIAL_PRIMES:
        if prime * prime > shared:
            break
        if shared % prime == 0:
            while value % prime == 0:
                bag.append(prime)
                value //= prime
            while shared % prime == 0:
                shared //= prime
            if shared == 1:
                break
    if shared > 1:
        # Whatever remains of shared is itself a prime below 1000.
        while value % shared == 0:
            bag.append(shared)
            value //= shared
    return value


# ----------------------------------------------------------------------
# Fermat search
# ----------------------------------------------------------------------

def fermat_probe(value, steps=FERMAT_STEPS):
    """Fermat factor search, capped at steps; 0 when nothing turns up.

    Finds a factor quickly when the two primes sit close together (a
    few rounds on the public sample).
    """
    root = isqrt(value) + 1
    for _ in range(steps):
        diff = root * root - value
        side = isqrt(diff)
        if side * side == diff:
            found = root - side
            if found > 1:
                return found
        root += 1
    return 0


# ----------------------------------------------------------------------
# Pollard's rho, Brent's cycle search
# ----------------------------------------------------------------------
# Gcds are batched every BRENT_BLOCK steps. The batch product q is
# built BRENT_GROUP differences at a time with no modular reduction in
# between (the differences may be negative, which is fine: the gcd of
# q mod n with n does not care about signs). Seeded per number, so a
# run is reproducible.

def rho_next(y, c, mod):
    """One rho step: y -> (y*y + c) mod mod. Cold paths only; the hot
    loops write this expression out in place to dodge call overhead."""
    return (y * y + c) % mod


def backtrack_factor(x, y, c, mod):
    """A batched gcd swallowed the factor; step back one at a time
    from the last checkpoint until a factor appears."""
    while True:
        y = rho_next(y, c, mod)
        factor = gcd(x - y, mod)
        if factor > 1:
            return factor


def pollard_factor(value):
    """Brent's Pollard rho: one non-trivial factor of odd composite value."""
    if value % 2 == 0:
        return 2
    if value % 3 == 0:
        return 3
    rng = Random(value ^ RHO_XOR_MASK)
    while True:
        y = rng.randrange(1, value)
        c = rng.randrange(1, value)
        block = BRENT_BLOCK
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % value
            k = 0
            while k < r and g == 1:
                ys = y
                span = block if block < r - k else r - k
                j = 0
                while j < span:
                    chunk = span - j
                    if chunk > BRENT_GROUP:
                        chunk = BRENT_GROUP
                    acc = 1
                    for _ in range(chunk):
                        y = (y * y + c) % value
                        acc = acc * (x - y)
                    q = q * acc % value
                    j += chunk
                g = gcd(q, value)
                k += block
            r <<= 1
        if g == value:
            g = backtrack_factor(x, ys, c, value)
            if g == value:
                continue
        return g


# ----------------------------------------------------------------------
# Exact-square and exact-cube shortcuts
# ----------------------------------------------------------------------

def square_case(value, bag):
    """Exact-square shortcut: a squared large prime is far cheaper
    through isqrt than through rho (rho would need ~sqrt(p) steps to
    find p). True when value was an exact square."""
    root = isqrt(value)
    if root * root == value:
        split_into(root, bag)
        split_into(root, bag)
        return True
    return False


def cube_roots_near(value):
    """Integer cube-root candidates near the float estimate."""
    est = round(value ** (1.0 / 3.0))
    return range(est - CBRT_SPAN, est + CBRT_SPAN + 1)


def cube_case(value, bag):
    """Exact-cube shortcut (the float cbrt lands within 1 of the true
    root here, so a +-CBRT_SPAN window is ample; each candidate is
    verified by cubing). True when value was an exact cube."""
    for cand in cube_roots_near(value):
        if cand > 1 and cand * cand * cand == value:
            split_into(cand, bag)
            split_into(cand, bag)
            split_into(cand, bag)
            return True
    return False


# ----------------------------------------------------------------------
# Factor one number
# ----------------------------------------------------------------------

def split_into(value, bag):
    """Append the prime factors of value, in any order, to bag."""
    if value == 1:
        return
    value = peel_small(value, bag)
    if value == 1:
        return
    if value < TRIAL_CEIL_SQ:
        # No prime factor below 1000 is left, and value < 1000**2,
        # so value itself is prime.
        bag.append(value)
        return
    if square_case(value, bag):
        return
    if cube_case(value, bag):
        return
    if prime_q(value):
        bag.append(value)
        return
    div = fermat_probe(value) or pollard_factor(value)
    split_into(div, bag)
    split_into(value // div, bag)


def factor_sorted(value):
    """The prime factors of value, sorted ascending."""
    bag = []
    split_into(value, bag)
    bag.sort()
    return bag


# ----------------------------------------------------------------------
# Input / output
# ----------------------------------------------------------------------

def locate_input():
    """The first /input/*.in path, or None (read from stdin instead)."""
    try:
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        return os.path.join("/input", names[0])
    return None


def read_numbers(raw):
    """Parse N followed by N integers out of the raw input bytes."""
    nums = list(map(int, raw.split()))
    if not nums:
        return []
    return nums[1:1 + nums[0]]


def build_lines(values):
    """Factor each value (repeated values cached) into one line each."""
    seen = {}
    lines = []
    for value in values:
        facs = seen.get(value)
        if facs is None:
            facs = factor_sorted(value)
            seen[value] = facs
        lines.append(" ".join(map(str, facs)))
    return lines


def publish(blob, out_path):
    """Write the answer bytes: to the harness .out when present, always
    to /output/entry.txt as the transcript entry, and always echoed to
    stdout so the run stays visible either way."""
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "wb") as fh:
            fh.write(blob)
    try:
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", TRANSCRIPT_NAME), "wb") as fh:
            fh.write(blob)
    except OSError:
        pass
    sys.stdout.buffer.write(blob)


def main():
    in_path = locate_input()
    if in_path is not None:
        with open(in_path, "rb") as fh:
            raw = fh.read()
        stem = os.path.splitext(os.path.basename(in_path))[0]
        out_path = os.path.join("/output", stem + ".out")
    else:
        raw = sys.stdin.buffer.read()
        out_path = None
    values = read_numbers(raw)
    if not values:
        return
    blob = ("\n".join(build_lines(values)) + "\n").encode()
    publish(blob, out_path)


if __name__ == "__main__":
    main()
