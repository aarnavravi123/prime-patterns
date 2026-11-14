"""
numtheory.py — classical analytic functions and constants used as baselines.

Everything here is a *known* result or a standard definition; the
experiments compare data against these functions.
"""
from __future__ import annotations

import math
import numpy as np
from scipy.special import expi
from scipy.integrate import quad

__all__ = [
    "li", "Li", "riemann_R", "twin_prime_constant", "singular_series",
    "hl_pair_integral", "goldbach_integral", "bateman_horn_constant",
    "factor_small", "euler_phi", "primorial_ratio",
]


def li(x):
    """Logarithmic integral li(x) = PV ∫_0^x dt / ln t  (= Ei(ln x))."""
    return expi(np.log(np.asarray(x, dtype=float)))


def Li(x):
    """Offset logarithmic integral Li(x) = li(x) - li(2)."""
    return li(x) - li(2.0)


def riemann_R(x: float) -> float:
    """Riemann's R(x) = Σ μ(n)/n · li(x^{1/n}), via mpmath's Gram series."""
    import mpmath
    return float(mpmath.riemannr(x))


def twin_prime_constant(primes: np.ndarray) -> float:
    """C2 = Π_{p>2} (1 - 1/(p-1)^2), truncated at the supplied primes."""
    p = primes[primes > 2].astype(np.float64)
    return float(np.exp(np.sum(np.log1p(-1.0 / (p - 1.0) ** 2))))


def factor_small(n: int) -> list[int]:
    """Distinct prime factors of a (small) integer by trial division."""
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def euler_phi(n: int) -> int:
    r = n
    for p in factor_small(n):
        r = r // p * (p - 1)
    return r


def primorial_ratio(y: int) -> tuple[int, float]:
    """For W = Π_{p<=y} p return (W, W/φ(W))."""
    W, ratio = 1, 1.0
    for p in range(2, y + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            W *= p
            ratio *= p / (p - 1)
    return W, ratio


def singular_series(h: int, C2: float) -> float:
    """Hardy–Littlewood singular series 𝔖(h) for prime pairs (p, p+h).

    𝔖(h) = 2 C2 Π_{p | h, p > 2} (p-1)/(p-2)  for even h, and 0 for odd h.
    """
    if h % 2:
        return 0.0
    s = 2.0 * C2
    for p in factor_small(h):
        if p > 2:
            s *= (p - 1) / (p - 2)
    return s


def hl_pair_integral(x: float, h: int = 2) -> float:
    """∫_2^x dt / (ln t · ln(t+h)), the integral in the Hardy–Littlewood
    prime-pair conjecture  π_h(x) ~ 𝔖(h) ∫_2^x dt / (ln t ln(t+h))."""
    # substitute t = e^u for numerical stability over many decades
    f = lambda u: math.exp(u) / (u * math.log(math.exp(u) + h))
    val, _ = quad(f, math.log(2.0), math.log(x), limit=400)
    return val


def goldbach_integral(N: float) -> float:
    """∫_2^{N-2} dt / (ln t · ln(N - t)) — the Goldbach main-term integral."""
    val, _ = quad(lambda t: 1.0 / (math.log(t) * math.log(N - t)), 2.0, N - 2.0,
                  limit=400)
    return val


def bateman_horn_constant(primes: np.ndarray, roots_mod_p) -> float:
    """C = Π_p (1 - w(p)/p) / (1 - 1/p), with w(p) = #roots of f mod p.

    `roots_mod_p` is a vectorised function returning w(p) for an array of p.
    The product converges conditionally; it is truncated at max(primes).
    """
    p = primes.astype(np.float64)
    w = roots_mod_p(primes.astype(np.int64)).astype(np.float64)
    return float(np.exp(np.sum(np.log1p(-w / p) - np.log1p(-1.0 / p))))
