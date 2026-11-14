"""
wheel.py — the *wheel random model* for consecutive primes (original analysis).

Model M(W, ρ)
-------------
Fix a "wheel" modulus W (e.g. a primorial 2·3·5·…).  The candidates are the
integers coprime to W, listed in increasing order c_1 < c_2 < … .  Declare
each candidate "prime" independently with probability ρ.  Because a fraction
φ(W)/W of integers are candidates, matching the prime density 1/ln x requires

        ρ = ρ_W(x) = (W / φ(W)) / ln x.                                   (1)

For q | W we study the transition matrix T_W(ρ)[a, b] = P(next model-prime ≡ b
mod q | current model-prime ≡ a mod q).  The index distance K between
consecutive model-primes is Geometric(ρ), and residues of candidates mod q are
periodic in the index with period n = φ(W).  Summing the geometric series over
complete periods gives the exact finite formula

    T_W(ρ) = ρ / (1 - u^n) · Σ_{k=1}^{n} u^{k-1} M_k ,    u = 1 - ρ,       (2)

where M_k[a, b] is the fraction of candidates c_i ≡ a (mod q) (over one period)
with c_{i+k} ≡ b (mod q).  See the paper (Theorems 1 and 2) for proofs.
"""
from __future__ import annotations

import math
import numpy as np

__all__ = ["candidates", "reduced_residues", "kernel", "wheel_T", "wheel_T_many",
           "wheel_T_first_order", "simulate_wheel_model"]


def reduced_residues(q: int) -> np.ndarray:
    return np.array([a for a in range(1, q + 1) if math.gcd(a, q) == 1] or [0])


def candidates(W: int) -> np.ndarray:
    """Integers in [1, W] coprime to W, ascending (one period of the wheel)."""
    r = np.arange(1, W + 1)
    return r[np.gcd(r, W) == 1]


def kernel(W: int, q: int) -> np.ndarray:
    """Return M with M[k-1, a, b] = M_k[a, b] for k = 1..φ(W) (see (2)).

    Rows/columns are indexed by the reduced residues mod q in ascending order.
    M_k[a, b] is a cyclic cross-correlation of the class-indicator sequences of
    one wheel period, so all k are computed at once with FFTs (O(n log n)).
    """
    if W % q:
        raise ValueError("q must divide W")
    c = candidates(W)
    n = len(c)
    res = reduced_residues(q)
    m = len(res)
    lut = np.full(q, -1)
    for i, a in enumerate(res):
        lut[a % q] = i
    cls = lut[c % q]
    ind = np.zeros((m, n))
    ind[cls, np.arange(n)] = 1.0
    F = np.fft.rfft(ind, axis=1)
    counts_a = ind.sum(1)
    M = np.zeros((n, m, m))
    for a in range(m):
        for b in range(m):
            # corr[k] = Σ_i ind_a[i] · ind_b[i+k]  (cyclic)
            corr = np.fft.irfft(np.conj(F[a]) * F[b], n)
            M[:, a, b] = np.roll(np.rint(corr), -1) / counts_a[a]   # k = 1..n
    return M


def wheel_T(M: np.ndarray, rho: float) -> np.ndarray:
    """Exact model transition matrix T_W(ρ) from the kernel M, formula (2)."""
    n = M.shape[0]
    u = 1.0 - rho
    w = rho * u ** np.arange(n) / (1.0 - u ** n)
    return np.tensordot(w, M, axes=1)


def wheel_T_first_order(M: np.ndarray) -> np.ndarray:
    """Coefficient B with T_W(ρ) = J/φ(q) + ρ B + O(ρ²).

    Expanding (2):  B = (1/n) Σ_k M_k ((n+1)/2 - k).
    Theorem 2 of the paper: diag(B) = -(φ(q)-1)/(2φ(q)) for *every* wheel W.
    """
    n = M.shape[0]
    k = np.arange(1, n + 1)
    return np.tensordot(((n + 1) / 2 - k) / n, M, axes=1)


def simulate_wheel_model(W: int, q: int, x_lo: float, x_hi: float,
                         rng: np.random.Generator) -> np.ndarray:
    """Monte-Carlo simulation of M(W, ρ) on [x_lo, x_hi].

    Each candidate c in the window is declared 'prime' with probability
    W/(φ(W) ln c).  Returns the empirical transition-count matrix mod q.
    Used to validate the closed form (2) independently.
    """
    c0 = candidates(W)
    n_lo, n_hi = int(x_lo // W), int(x_hi // W) + 1
    blocks = np.arange(n_lo, n_hi, dtype=np.int64)[:, None] * W
    cand = (blocks + c0[None, :]).ravel()
    cand = cand[(cand >= x_lo) & (cand < x_hi)]
    rho = (W / len(c0)) / np.log(cand.astype(float))
    pr = cand[rng.random(cand.size) < rho]
    res = reduced_residues(q)
    m = len(res)
    lookup = np.full(q + 1, -1)
    for i, a in enumerate(res):
        lookup[a % q] = i
    cls = lookup[pr % q]
    h = np.bincount(cls[:-1] * m + cls[1:], minlength=m * m).reshape(m, m)
    return h


def wheel_T_many(W: int, q: int, rhos) -> np.ndarray:
    """T_W(ρ) for several ρ at once without materialising the full kernel.

    Memory is O(φ(W)) instead of O(φ(W)·φ(q)²), which allows wheels with
    φ(W) ~ 4·10^7 (e.g. W = 23# = 223092870).  Returns array (len(rhos), m, m).
    """
    c = candidates(W)
    n = len(c)
    res = reduced_residues(q)
    m = len(res)
    lut = np.full(q, -1)
    for i, a in enumerate(res):
        lut[a % q] = i
    cls = lut[c % q].astype(np.int8)
    del c
    rhos = np.asarray(rhos, dtype=float)
    k = np.arange(1, n + 1, dtype=float)
    out = np.zeros((len(rhos), m, m))
    F = [np.fft.rfft((cls == b).astype(np.float64)) for b in range(m)]
    counts = np.bincount(cls, minlength=m).astype(float)
    for a in range(m):
        for b in range(m):
            corr = np.roll(np.fft.irfft(np.conj(F[a]) * F[b], n), -1)  # index k-1
            for j, rho in enumerate(rhos):
                u = 1.0 - rho
                w = rho * np.exp((k - 1) * np.log(u)) / (1.0 - u ** n)
                out[j, a, b] = np.dot(w, corr) / counts[a]
    return out
