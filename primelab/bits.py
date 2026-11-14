"""
bits.py — a compact primality lookup table (1 bit per odd integer).

For N = 2^32 the table occupies 2^31 bits = 256 MiB, small enough to keep in
RAM while still answering ~10^8 vectorised queries per second.
"""
from __future__ import annotations

import numpy as np

__all__ = ["PrimeBits"]


class PrimeBits:
    """Bit-packed primality table for integers 0..limit.

    Parameters
    ----------
    primes : sorted array of all primes <= limit (as produced by `primes_upto`).
    limit  : the bound the primes were sieved to.
    """

    def __init__(self, primes: np.ndarray, limit: int):
        self.limit = int(limit)
        n_odd = (self.limit - 1) // 2 + 1
        flags = np.zeros(n_odd, dtype=bool)
        odd = primes[1:].astype(np.int64)            # drop the prime 2
        flags[(odd - 1) // 2] = True
        self.bits = np.packbits(flags)              # big-endian bit order
        del flags

    def contains(self, values, offset: int = 0, chunk: int = 1 << 23) -> np.ndarray:
        """Vectorised test 'values + offset is prime'.

        Values outside [0, limit] give False.  Work is done in chunks so that
        arrays of 10^8+ entries can be tested with bounded extra memory.
        """
        vals = np.asarray(values)
        flat = vals.ravel()
        out = np.zeros(flat.shape, dtype=bool)
        for s in range(0, flat.size, chunk):
            v = flat[s:s + chunk].astype(np.int64) + offset
            ok = (v >= 3) & (v <= self.limit) & (v & 1 == 1)
            idx = (v[ok] - 1) >> 1
            res = np.zeros(v.shape, dtype=bool)
            res[ok] = (self.bits[idx >> 3] >> (7 - (idx & 7)).astype(np.uint8)) & 1 == 1
            res |= v == 2
            out[s:s + chunk] = res
        return out.reshape(vals.shape)
