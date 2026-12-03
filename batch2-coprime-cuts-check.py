"""Exact finite parts of the coprime-cut proof. Requires Python and NumPy."""

from functools import cache
from math import gcd, prod

import numpy as np


SMALL = (3, 5, 7, 11)
LARGER = (13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73)


def check_small_starts():
    failures = {}
    tested = 0
    for n in range(2, 1024):
        for k in range(1, n):
            tested += 1
            total = n * (2*k + n-1) // 2
            for q in range(1, n):
                if gcd(total, q * (2*k + q-1) // 2) == 1:
                    break
            else:
                failures.setdefault(n, []).append(k)
    assert tested == 522753
    assert {n: min(starts) for n, starts in failures.items()} == {5: 4, 8: 7, 20: 19}
    print("All failing (length, starts) below length 1024:", failures)


@cache
def wheel(core):
    period = prod(core)
    differences = np.array([u for u in range(period) if gcd(u, period) == 1])
    positions = np.arange(2 * period)
    rows = np.ones((len(differences), len(positions)), dtype=bool)
    for p in core:
        rows &= (positions % p != 0) & ((positions - differences[:, None]) % p != 0)
    # Two complete periods contain at most 2310 positions.
    prefix = np.pad(np.cumsum(rows, axis=1, dtype=np.int16), ((0, 0), (1, 0)))
    return period, prod(p-2 for p in core), prefix


@cache
def remainder_bounds(core, length):
    period, _, prefix = wheel(core)
    counts = prefix[:, length:length+period] - prefix[:, :period]
    return int(counts.min()), int(counts.max())


def bounds(core, length):
    period, density_numerator, _ = wheel(core)
    rounds, rest = divmod(length, period)
    low, high = remainder_bounds(core, rest)
    return rounds*density_numerator + low, rounds*density_numerator + high


def check_dyadic(i):
    length = 2**(i-2)
    max_n = 2**(i+1) - 1
    worst = length
    for mask in range(16):
        core = tuple(p for bit, p in enumerate(SMALL) if mask & (1 << bit))
        product_bound = prod(core)
        survivors, _ = bounds(core, length)
        for p in LARGER:
            product_bound *= p
            if 2*product_bound > 3*max_n**2:
                break
            _, hits = bounds(core, (length + p-1) // p)
            survivors -= 2*hits
        else:
            raise AssertionError("Extend the list of larger primes.")
        worst = min(worst, survivors)
    assert worst > 0
    return worst


if __name__ == "__main__":
    check_small_starts()
    estimates = [check_dyadic(i) for i in range(10, 36)]
    assert estimates[0] == 2 and min(estimates) == 2
    assert 2**36 > 4*37*3**18 + 3
    assert 2*prod(range(3, 40, 2)) > 3*(5*39*3**19)**2
    print("Minimum number of surviving cuts in each dyadic range:", estimates)
