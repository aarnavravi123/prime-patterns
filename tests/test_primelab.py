"""
Unit tests for primelab.  Run:  python -m pytest tests -q

They check the computational building blocks against independent
references, and the theorems of §9 numerically.
"""
import math
import numpy as np
import pytest

from primelab.sieve import primes_upto, small_primes
from primelab.bits import PrimeBits
from primelab.numtheory import singular_series, twin_prime_constant, euler_phi
from primelab.wheel import (candidates, reduced_residues, kernel, wheel_T,
                            wheel_T_many, wheel_T_first_order, simulate_wheel_model)

KNOWN_PI = {10: 4, 100: 25, 1000: 168, 10 ** 4: 1229, 10 ** 5: 9592,
            10 ** 6: 78498, 10 ** 7: 664579}


def brute_is_prime(n):
    if n < 2:
        return False
    return all(n % d for d in range(2, int(n ** 0.5) + 1))


# ---------------------------------------------------------------- sieve / bits
@pytest.mark.parametrize("n,pi", KNOWN_PI.items())
def test_pi_known_values(n, pi):
    assert len(primes_upto(n)) == pi


def test_segmented_matches_simple():
    for n in (2, 3, 50, 9973, 123457, 10 ** 6 + 3):
        assert np.array_equal(primes_upto(n, segment=1 << 10).astype(np.int64),
                              small_primes(n))


def test_bit_table_vs_trial_division():
    p = primes_upto(20000)
    bits = PrimeBits(p, 20000)
    xs = np.arange(-5, 20010)
    got = bits.contains(xs)
    want = np.array([brute_is_prime(int(x)) and x <= 20000 for x in xs])
    assert np.array_equal(got, want)
    assert np.array_equal(bits.contains(xs, offset=2), np.array(
        [brute_is_prime(int(x) + 2) and x + 2 <= 20000 for x in xs]))


def test_twin_constant():
    assert abs(twin_prime_constant(small_primes(10 ** 6)) - 0.6601618158) < 1e-6
    C2 = 0.6601618158
    assert singular_series(6, C2) == pytest.approx(4 * C2)
    assert singular_series(30, C2) == pytest.approx(2 * C2 * 2 * 4 / 3)
    assert singular_series(7, C2) == 0.0


# ---------------------------------------------------------------- wheel model
def brute_kernel(W, q):
    c = candidates(W); n = len(c)
    res = list(reduced_residues(q)); m = len(res)
    cls = [res.index(int(x % q)) for x in c]
    cnt = np.bincount(cls, minlength=m)
    M = np.zeros((n, m, m))
    for k in range(1, n + 1):
        for i in range(n):
            M[k - 1, cls[i], cls[(i + k) % n]] += 1 / cnt[cls[i]]
    return M


@pytest.mark.parametrize("W,q", [(10, 10), (30, 10), (30, 3), (12, 4), (210, 7)])
def test_fft_kernel_matches_brute(W, q):
    assert np.allclose(kernel(W, q), brute_kernel(W, q))


@pytest.mark.parametrize("rho", [0.05, 0.2, 0.5])
def test_formula_2_vs_geometric_series(rho):
    M = kernel(210, 10); n = M.shape[0]
    direct = sum(rho * (1 - rho) ** (k - 1) * M[(k - 1) % n] for k in range(1, 5000))
    assert np.allclose(wheel_T(M, rho), direct, atol=1e-12)
    assert np.allclose(wheel_T(M, rho).sum(1), 1.0)
    assert np.allclose(wheel_T_many(210, 10, [rho])[0], wheel_T(M, rho))


@pytest.mark.parametrize("q", [3, 4, 5, 7, 8, 10, 12])
def test_theorem1_cyclic_closed_form(q):
    m = euler_phi(q)
    for rho in (0.1, 0.3, 0.7):
        T = wheel_T(kernel(q, q), rho)
        u = 1 - rho
        for j in range(m):
            for d in range(1, m + 1):
                assert T[j, (j + d) % m] == pytest.approx(rho * u ** (d - 1) / (1 - u ** m))


WHEELS = [(10, 10), (30, 10), (210, 10), (2310, 10), (6, 3), (30, 3), (210, 3),
          (12, 4), (60, 4), (420, 4), (210, 7), (2310, 7), (120, 8), (840, 12),
          (30, 5), (30030, 10)]


@pytest.mark.parametrize("W,q", WHEELS)
def test_theorem2_universal_diagonal(W, q):
    B = wheel_T_first_order(kernel(W, q))
    m = euler_phi(q)
    assert np.allclose(np.diag(B), -(m - 1) / (2 * m))
    assert np.allclose(B.sum(1), 0.0)
    # and the expansion really is first-order accurate
    rho = 1e-4
    T = wheel_T(kernel(W, q), rho)
    assert np.abs(T - (1 / m + rho * B)).max() < 50 * rho ** 2 * len(candidates(W)) ** 2


@pytest.mark.parametrize("W,q", [(30, 10), (210, 10), (2310, 7), (60, 12)])
def test_proposition4_reflection(W, q):
    res = list(reduced_residues(q))
    T = wheel_T(kernel(W, q), 0.27)
    for i, a in enumerate(res):
        for j, b in enumerate(res):
            ia, ib = res.index((-b) % q), res.index((-a) % q)
            assert T[i, j] == pytest.approx(T[ia, ib])


def test_proposition5_two_class_balance_on_primes():
    p = primes_upto(10 ** 7)
    for q in (3, 4, 6):
        r = p[p > q] % q
        ab = np.sum((r[:-1] == 1) & (r[1:] == q - 1))
        ba = np.sum((r[:-1] == q - 1) & (r[1:] == 1))
        assert abs(int(ab) - int(ba)) <= 1


def test_theorem3_truncated_singular_series():
    # exact pair density on the wheel W = 30: P(n, n+h both candidates)
    W = 30
    for h in (2, 4, 6, 10, 30):
        c = set(candidates(W).tolist())
        frac = sum(((n % W or W) in c) and (((n + h) % W or W) in c) for n in range(W)) / W
        prod = 1.0
        for p in (2, 3, 5):
            nu = len({0, h % p})
            prod *= 1 - nu / p
        assert frac == pytest.approx(prod)


def test_monte_carlo_agrees_with_closed_form():
    rng = np.random.default_rng(1)
    h = simulate_wheel_model(30, 10, 1e6, 6e6, rng)
    Tsim = h / h.sum(1, keepdims=True)
    T = wheel_T(kernel(30, 10), (30 / 8) / math.log(3.5e6))
    assert np.abs(Tsim - T).max() < 0.01
