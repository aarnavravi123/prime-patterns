"""
sieve.py — fast prime generation with NumPy.

The core routine is a *segmented, odd-only* Sieve of Eratosthenes.  Only odd
numbers are stored (index i <-> integer 2*i + 1), which halves memory, and the
range is processed in fixed-size segments so the working set stays in cache.

Typical use
-----------
>>> from primelab.sieve import primes_upto
>>> p = primes_upto(10**6)
>>> len(p)            # pi(10^6)
78498

Complexity: O(N log log N) time, O(sqrt N + segment) working memory, plus
the output array (4 bytes per prime as uint32, valid for N < 2^32).
"""
from __future__ import annotations

import os
import numpy as np

__all__ = ["small_primes", "primes_upto", "is_prime_table", "cached_primes"]


def small_primes(n: int) -> np.ndarray:
    """Simple (non-segmented) odd-only sieve; returns all primes <= n as int64.

    Used for the sieving primes up to sqrt(N) and for small experiments.
    """
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    size = (n - 1) // 2 + 1            # odd numbers 1,3,5,...,<=n
    s = np.ones(size, dtype=bool)
    s[0] = False                       # 1 is not prime
    r = int(n ** 0.5)
    for i in range(1, (r - 1) // 2 + 1):
        if s[i]:
            p = 2 * i + 1
            s[(p * p - 1) // 2:: p] = False
    odd = 2 * np.flatnonzero(s).astype(np.int64) + 1
    return np.concatenate(([2], odd)).astype(np.int64)


def primes_upto(n: int, segment: int = 1 << 24, verbose: bool = False) -> np.ndarray:
    """All primes <= n as a uint32 array, via a segmented odd-only sieve.

    Parameters
    ----------
    n        : upper bound (inclusive), must be < 2**32.
    segment  : number of odd integers handled per segment.
    verbose  : print progress.
    """
    if n >= 2 ** 32:
        raise ValueError("n must be < 2^32 for uint32 output")
    if n < 2:
        return np.zeros(0, dtype=np.uint32)
    base = small_primes(int(n ** 0.5) + 1)[1:]          # odd sieving primes
    chunks = [np.array([2], dtype=np.uint32)]
    total_odd = (n - 1) // 2 + 1                         # indices 0..total_odd-1
    for lo in range(0, total_odd, segment):
        hi = min(lo + segment, total_odd)
        seg = np.ones(hi - lo, dtype=bool)
        lo_val = 2 * lo + 1                              # first odd in segment
        hi_val = 2 * (hi - 1) + 1
        for p in base:
            p = int(p)
            pp = p * p
            if pp > hi_val:
                break
            # first odd multiple of p that is >= max(p*p, lo_val)
            start = max(pp, ((lo_val + p - 1) // p) * p)
            if start % 2 == 0:
                start += p
            seg[(start - lo_val) // 2:: p] = False
        if lo == 0:
            seg[0] = False                               # the integer 1
        idx = np.flatnonzero(seg).astype(np.uint32)
        chunks.append((2 * (idx + np.uint32(lo)) + np.uint32(1)).astype(np.uint32))
        if verbose and (lo // segment) % 8 == 0:
            print(f"  sieved up to {hi_val:,}")
    return np.concatenate(chunks)


def is_prime_table(n: int) -> np.ndarray:
    """Boolean lookup table T with T[k] == (k is prime) for 0 <= k <= n."""
    t = np.zeros(n + 1, dtype=bool)
    t[primes_upto(n).astype(np.int64)] = True
    return t


def cached_primes(n: int, cache_dir: str = "data") -> np.ndarray:
    """Load primes <= n from a .npy cache, sieving and saving on first call."""
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, f"primes_{n}.npy")
    if os.path.exists(path):
        return np.load(path, mmap_mode=None)
    p = primes_upto(n, verbose=True)
    np.save(path, p)
    return p
