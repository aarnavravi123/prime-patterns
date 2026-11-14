"""
experiments.py — the numerical experiments of the paper.

Each `exp_*` function takes the prime array (and helpers) and returns a
JSON-serialisable dict.  `run_all.py` calls them in order and stores the
results in results/<name>.json; `figures.py` turns those into plots.

Experiments
-----------
E1  prime counting      π(x) vs x/ln x, li(x), R(x); RH-style error envelope
E2  prime races         Chebyshev bias mod 4 and mod 3, lead changes, log density
E3  prime gaps          gap spectrum, jumping champion, record gaps, Cramér ratio
E4  prime pairs         π_h(x) for h = 2..120 vs the Hardy–Littlewood conjecture
E5  consecutive residues transition matrices mod q; Lemke Oliver–Soundararajan;
                        the wheel model (original)
E6  Goldbach            r(2n) comet vs Hardy–Littlewood; minimal Goldbach prime
E7  polynomials         n²+1 and n²+n+41 vs Bateman–Horn; Ulam spiral
E8  explicit formula    ψ(x) rebuilt from zeros of ζ(s)
"""
from __future__ import annotations

import math
import numpy as np

from .numtheory import (li, riemann_R, twin_prime_constant, singular_series,
                        hl_pair_integral, goldbach_integral, bateman_horn_constant,
                        euler_phi, factor_small)
from .wheel import kernel, wheel_T, wheel_T_many, wheel_T_first_order, reduced_residues, \
    simulate_wheel_model, candidates

LIMIT = 2 ** 32 - 1


def log_grid(lo: float, hi: float, n: int) -> np.ndarray:
    return np.unique(np.round(np.geomspace(lo, hi, n)).astype(np.int64))


def pi_at(primes: np.ndarray, xs) -> np.ndarray:
    """π(x) for each x in xs (vectorised binary search)."""
    return np.searchsorted(primes, np.asarray(xs, dtype=np.int64), side="right")


# --------------------------------------------------------------------------- E1
def exp_counting(primes):
    xs = [10 ** k for k in range(1, 10)] + [2 ** 32]
    table = []
    for x in xs:
        pi = int(pi_at(primes, [min(x, LIMIT)])[0])
        L, R = float(li(x)), riemann_R(x)
        table.append(dict(x=x, pi=pi, x_over_logx=x / math.log(x), li=L, R=R,
                          li_minus_pi=L - pi, R_minus_pi=R - pi,
                          rh_bound=math.sqrt(x) * math.log(x) / (8 * math.pi)))
    grid = log_grid(100, LIMIT, 1500)
    pis = pi_at(primes, grid)
    lis = li(grid.astype(float))
    Rs = np.array([riemann_R(float(x)) for x in grid[::5]])
    norm = np.sqrt(grid) / np.log(grid)
    return dict(table=table, grid=grid.tolist(),
                li_err_norm=((lis - pis) / norm).tolist(),
                R_grid=grid[::5].tolist(),
                R_err_norm=((Rs - pis[::5]) / norm[::5]).tolist(),
                rh_env_norm=(np.log(grid) ** 2 / (8 * math.pi)).tolist())


# --------------------------------------------------------------------------- E2
def _race(primes, q, a, b):
    """Track D(x) = π(x;q,a) - π(x;q,b) at every prime (memory-lean)."""
    r = (primes % q).astype(np.int8)
    D = np.cumsum((r == a).astype(np.int8) - (r == b).astype(np.int8), dtype=np.int32)
    del r
    lead = D > 0
    behind = D < 0
    first_b_lead = int(primes[np.argmax(behind)]) if behind.any() else None
    starts = np.flatnonzero(behind[1:] & ~behind[:-1]) + 1
    ends = np.flatnonzero(~behind[1:] & behind[:-1]) + 1
    # logarithmic density of {x : a strictly ahead}; D is constant on [p_n, p_{n+1}).
    # Also the log-weighted mean of E(x) = (ln x / sqrt x) D(x) over x > 10^3.
    # Both are accumulated chunk by chunk to bound memory.
    k0 = int(np.searchsorted(primes, 1000))
    num = den = 0.0
    lead_w = 0.0
    CH = 1 << 22
    for s in range(0, len(primes) - 1, CH):
        e = min(s + CH, len(primes) - 1)
        lp = np.log(primes[s:e + 1].astype(np.float64))
        w = np.diff(lp)
        lead_w += float(np.dot(w, lead[s:e]))
        lo = max(k0, s)
        if lo < e:
            j = lo - s
            Ev = D[lo:e] * lp[j:-1] / np.exp(0.5 * lp[j:-1])
            num += float(np.dot(Ev, w[j:]))
            den += float(np.sum(w[j:]))
    logdens = lead_w / (math.log(float(primes[-1])) - math.log(2.0))
    meanE = num / den
    grid_idx = np.unique(np.round(np.geomspace(10, len(primes) - 1, 4000)).astype(np.int64))
    xs = primes[grid_idx].astype(np.float64)
    E = D[grid_idx] * np.log(xs) / np.sqrt(xs)
    negative_regions = []
    for s_ in starts:
        j = np.searchsorted(ends, s_, side="right")
        negative_regions.append([int(primes[s_]), int(primes[ends[j]]) if j < len(ends) else int(primes[-1])])
    # clusters of reversals (regions closer than a factor 3 are merged)
    clusters = []
    for a_, b_ in negative_regions:
        if clusters and a_ < 3 * clusters[-1][1]:
            clusters[-1][1] = b_; clusters[-1][2] += 1
        else:
            clusters.append([a_, b_, 1])
    return dict(q=q, a=a, b=b, first_x_b_ahead=first_b_lead,
                n_regions_b_ahead=int(len(starts) + (1 if behind[0] else 0)),
                negative_regions=negative_regions[:100], clusters=clusters,
                log_density_a_ahead=logdens, log_mean_normalised=meanE,
                xs=xs.tolist(), E=E.tolist(), final_D=int(D[-1]))


def exp_races(primes):
    return dict(mod4=_race(primes, 4, 3, 1), mod3=_race(primes, 3, 2, 1))


# --------------------------------------------------------------------------- E3
KNOWN_RECORD_GAPS = [1, 2, 4, 6, 8, 14, 18, 20, 22, 34, 36, 44, 52, 72, 86, 96,
                     112, 114, 118, 132, 148, 154, 180, 210, 220, 222, 234, 248,
                     250, 282, 288, 292, 320, 336]  # OEIS A005250, gaps below 2^32


def exp_gaps(primes):
    g = np.diff(primes).astype(np.uint16)
    p = primes[:-1]
    # full gap spectrum
    spectrum = np.bincount(g)
    # record (maximal) gaps
    runmax = np.maximum.accumulate(g)
    is_rec = np.empty(len(g), dtype=bool)
    is_rec[0] = True
    is_rec[1:] = runmax[1:] > runmax[:-1]
    rec_idx = np.flatnonzero(is_rec)
    records = [dict(gap=int(g[i]), p=int(p[i]),
                    cramer=float(g[i] / math.log(int(p[i])) ** 2) if p[i] > 2 else None)
               for i in rec_idx]
    # jumping champion (most common gap among primes <= x) at checkpoints
    champs = []
    for k in range(2, 10):
        n = int(np.searchsorted(primes, 10 ** k))
        bc = np.bincount(g[:n - 1])
        top = np.flatnonzero(bc == bc.max()).tolist()
        champs.append(dict(x=10 ** k, champions=top, count=int(bc.max())))
    # normalised-gap distribution in the window [2^31, 2^32)
    lo = int(np.searchsorted(primes, 2 ** 31))
    gn = g[lo:].astype(np.float64) / np.log(p[lo:].astype(np.float64))
    hist, edges = np.histogram(gn, bins=np.linspace(0, 8, 81), density=True)
    # residue structure of gaps (mod 6) in the same window
    gw = g[lo:]
    share_mod6 = {str(r): float(np.mean(gw % 6 == r)) for r in (0, 2, 4)}
    # gap spectrum in the window for g <= 120 (shows mod-6 & mod-30 resonance)
    spec_w = np.bincount(gw, minlength=121)[:121]
    return dict(spectrum=spectrum.tolist(), records=records,
                records_match_known=[r["gap"] for r in records] == KNOWN_RECORD_GAPS,
                jumping_champions=champs,
                norm_hist=hist.tolist(), norm_edges=edges.tolist(),
                window=[2 ** 31, 2 ** 32], window_mean_logp=float(np.mean(np.log(p[lo:]))),
                share_mod6=share_mod6, spectrum_window=spec_w.tolist(),
                n_window=int(len(gw)))


# --------------------------------------------------------------------------- E4
def exp_pairs(primes, bits):
    C2 = twin_prime_constant(primes[primes < 10 ** 8])
    p = primes
    checkpoints = [10 ** k for k in range(3, 10)] + [2 ** 32 - 200]
    hs = list(range(2, 121, 2))
    counts = {}
    for h in hs:
        ok = bits.contains(p, offset=h)
        cs = np.cumsum(ok)
        idx = np.searchsorted(p, checkpoints, side="right") - 1
        counts[h] = [int(cs[i]) for i in idx]
    X = checkpoints[-1]
    I = hl_pair_integral(X, 2)
    ratio = {h: counts[h][-1] / (singular_series(h, C2) * hl_pair_integral(X, h))
             for h in hs}
    twin_table = []
    for j, x in enumerate(checkpoints):
        pred = singular_series(2, C2) * hl_pair_integral(x, 2)
        twin_table.append(dict(x=x, pi2=counts[2][j], hl=pred,
                               ratio=counts[2][j] / pred))
    return dict(C2=C2, hs=hs, checkpoints=checkpoints,
                counts={str(h): counts[h] for h in hs},
                singular={str(h): singular_series(h, C2) for h in hs},
                ratio_at_X={str(h): ratio[h] for h in hs}, X=X, I2=I,
                twin_table=twin_table)


# --------------------------------------------------------------------------- E5
MODULI = [3, 4, 5, 7, 8, 10, 12]


def _class_index(primes, q):
    res = reduced_residues(q)
    lut = np.full(q, 255, dtype=np.uint8)
    for i, a in enumerate(res):
        lut[a % q] = i
    return lut[primes % np.uint32(q)], res


def lo_s_c2_diag(q: int) -> float:
    """c2(q;(a,a)) from Lemke Oliver–Soundararajan's conjecture (2016)."""
    ph = euler_phi(q)
    s = sum(math.log(p) / (p - 1) for p in factor_small(q))
    return (ph * math.log(q / (2 * math.pi)) + math.log(2 * math.pi) - ph * s) / 2


def exp_residues(primes):
    """Transition statistics of consecutive primes mod q, in log-windows.

    For each window [x, x·r) we record the empirical matrix T(x)[a,b] and the
    'effective sieve factor'
        Λ_eff(x) = (1/φ(q) - mean_a T_aa) · ln x · 2φ(q)/(φ(q)-1),
    which equals W/φ(W) in the wheel model M(W, ρ) to first order (Theorem 2)
    and ln ln x - 2 c2/(φ(q)-1) under the Lemke Oliver–Soundararajan conjecture.
    """
    start = int(np.searchsorted(primes, 10 ** 5))
    edges_x = np.geomspace(1e5, 2 ** 32 - 1, 26)
    edges = np.searchsorted(primes, edges_x)
    out = {}
    lnmid = []
    for i in range(len(edges) - 1):
        a, b = edges[i], edges[i + 1]
        lnmid.append(float(np.mean(np.log(primes[a:b:97].astype(float)))))
    for q in MODULI:
        cls, res = _class_index(primes, q)
        m = len(res)
        mats, lam, diag, rows = [], [], [], []
        for i in range(len(edges) - 1):
            a, b = edges[i], min(edges[i + 1] + 1, len(primes))
            c = cls[a:b].astype(np.int64)
            h = np.bincount(c[:-1] * m + c[1:], minlength=m * m).reshape(m, m)
            T = h / h.sum(1, keepdims=True)
            mats.append(T.tolist())
            rows.append(h.sum(1).tolist())
            d = float(np.mean(np.diag(T)))
            diag.append(d)
            lam.append((1 / m - d) * lnmid[i] * 2 * m / (m - 1))
        # whole-range counts (for the 'famous' table)
        c = cls[int(np.searchsorted(primes, q + 1)):]   # skip primes dividing q
        H = np.bincount((c[:-1] * np.uint8(m) + c[1:]), minlength=m * m).reshape(m, m)
        out[str(q)] = dict(residues=res.tolist(), phi=m, mats=mats, diag=diag,
                           lam_eff=lam, c2_diag=lo_s_c2_diag(q), row_counts=rows,
                           counts_total=H.tolist())
        del cls, c
    return dict(window_lnx=lnmid, window_edges=edges_x.tolist(), moduli=out)


def exp_wheel(primes, res_results, rng):
    """Compare the wheel model M(W, ρ) with the data (original analysis).

    For each modulus q and each sieving level y we take W = lcm(q, y#) and set
    ρ = (W/φ(W)) / ln x at the centre of every log-window.  We record the model
    matrix, its max/RMS deviation from the empirical matrix, and the diagonal.
    """
    lnx = res_results["window_lnx"]
    ys = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    out = {"ys": ys, "moduli": {}}
    for qs, dat in res_results["moduli"].items():
        q = int(qs)
        mats = [np.array(T) for T in dat["mats"]]
        rows = [np.array(r, dtype=float) for r in dat["row_counts"]]
        # binomial sampling s.d. of each empirical entry, per window
        sds = [np.sqrt(T * (1 - T) / r[:, None]) for T, r in zip(mats, rows)]
        per_y = {}
        W0 = 1
        for y in ys:
            W0 *= y
            W = W0 * q // math.gcd(W0, q)
            n = euler_phi(W)
            m = len(dat["residues"])
            if n * m > 8e7:                      # memory/time cap
                continue
            ratio = W / n
            rhos = [ratio / L for L in lnx]
            P_all = wheel_T_many(W, q, rhos)
            maxe, rmse, diag, zmax = [], [], [], []
            for P, T, sd in zip(P_all, mats, sds):
                maxe.append(float(np.abs(P - T).max()))
                rmse.append(float(np.sqrt(np.mean((P - T) ** 2))))
                diag.append(float(np.mean(np.diag(P))))
                zmax.append(float(np.max(np.abs(P - T) / sd)))
            entry = dict(W=W, ratio=ratio, max_err=maxe, rms_err=rmse,
                         diag=diag, zmax=zmax, pred_last=P_all[-1].tolist())
            if n <= 200_000:
                entry["first_order"] = wheel_T_first_order(kernel(W, q)).tolist()
            per_y[str(y)] = entry
        out["moduli"][qs] = dict(levels=per_y,
                                 noise_rms=[float(np.sqrt(np.mean(sd ** 2))) for sd in sds])
    # Monte-Carlo validation of the closed form (2) for W = 30, q = 10
    h = simulate_wheel_model(30, 10, 1e8, 1.4e8, rng)
    Tsim = h / h.sum(1, keepdims=True)
    Tcf = wheel_T(kernel(30, 10), (30 / 8) / math.log(1.2e8))
    out["monte_carlo"] = dict(W=30, T_sim=Tsim.tolist(), T_closed=Tcf.tolist(),
                              n=int(h.sum()), max_diff=float(np.abs(Tsim - Tcf).max()))
    return out


# --------------------------------------------------------------------------- E6
def exp_goldbach(primes, bits, N_comet=2_000_000, N_min=10 ** 9):
    # (a) Goldbach comet via FFT: r(2n) = #{(p, q) ordered, p + q = 2n}
    ind = np.zeros(N_comet + 1)
    small = primes[primes <= N_comet].astype(np.int64)
    ind[small] = 1.0
    L = 1 << (2 * N_comet + 2).bit_length()
    f = np.fft.rfft(ind, L)
    conv = np.rint(np.fft.irfft(f * f, L)[:N_comet + 1]).astype(np.int64)
    evens = np.arange(4, N_comet + 1, 2)
    r = conv[evens]
    C2 = twin_prime_constant(primes[primes < 10 ** 7])
    # HL prediction r(N) ~ 2 C2 Π_{p|N, p>2} (p-1)/(p-2) · ∫ dt/(ln t ln(N-t))
    gridN = np.unique(np.round(np.geomspace(100, N_comet, 200)).astype(int) // 2 * 2)
    Ivals = np.array([goldbach_integral(float(n)) for n in gridN])
    I_interp = np.interp(evens, gridN, Ivals)
    # singular factor for every even N via a sieve over odd primes
    fac = np.ones(N_comet + 1)
    for p in small[1:]:
        if p > N_comet // 2:
            break
        fac[::p] *= (p - 1) / (p - 2)
    pred = 2 * C2 * fac[evens] * I_interp
    sel = evens >= 1000
    rat = r[sel] / pred[sel]
    # subsample for plotting
    idx = np.unique(np.round(np.linspace(0, len(evens) - 1, 6000)).astype(int))
    comet = dict(N=evens[idx].tolist(), r=r[idx].tolist(),
                 pred=pred[idx].tolist(), fac=fac[evens][idx].tolist())
    # (b) minimal Goldbach prime  p_min(2n) for all 2n <= N_min
    odd_primes = primes[1:2000].astype(np.int64)
    best = []            # running records (2n, p_min)
    record = 0
    hist = np.zeros(int(odd_primes[-1]) + 1, dtype=np.int64)
    block = 25_000_000
    for lo in range(6, N_min + 1, 2 * block):
        hi = min(lo + 2 * block, N_min + 2)
        E = np.arange(lo, hi, 2, dtype=np.int64)
        pmin = np.zeros(len(E), dtype=np.int64)
        todo = np.arange(len(E))
        for p in odd_primes:
            if len(todo) == 0:
                break
            ok = bits.contains(E[todo] - p)
            pmin[todo[ok]] = p
            todo = todo[~ok]
        assert len(todo) == 0, "Goldbach check failed (would be a counterexample!)"
        hist += np.bincount(pmin, minlength=len(hist))[:len(hist)]
        # records inside this block
        rm = np.maximum.accumulate(pmin)
        newrec = np.flatnonzero((rm > record) & (np.r_[True, rm[1:] > rm[:-1]]))
        for i in newrec:
            if pmin[i] > record:
                record = int(pmin[i])
                best.append(dict(n2=int(E[i]), pmin=record,
                                 ratio=record / math.log(E[i]) ** 2,
                                 ratio2=record / (math.log(E[i]) ** 2 * math.log(math.log(E[i])))))
    dist = {int(k): int(v) for k, v in enumerate(hist) if v}
    return dict(C2=C2, comet=comet,
                ratio_stats=dict(mean=float(rat.mean()), std=float(rat.std()),
                                 min=float(rat.min()), max=float(rat.max())),
                verified_up_to=N_min, pmin_records=best, pmin_distribution=dist)


# --------------------------------------------------------------------------- E7
def _legendre_vec(a: int, p: np.ndarray) -> np.ndarray:
    """Legendre symbol (a|p) for odd primes p (vectorised Euler criterion)."""
    out = np.empty(len(p), dtype=np.int64)
    for i, pp in enumerate(p.tolist()):
        if pp == 2:
            out[i] = 0
            continue
        t = pow(a % pp, (pp - 1) // 2, pp)
        out[i] = 0 if t == 0 else (1 if t == 1 else -1)
    return out


def exp_polynomials(primes, bits):
    Pc = primes[primes < 3_000_000].astype(np.int64)
    leg_m1 = _legendre_vec(-1, Pc)
    leg_163 = _legendre_vec(-163, Pc)
    w1 = np.where(Pc == 2, 1, 1 + leg_m1)                 # roots of n^2+1
    w2 = np.where(Pc == 2, 0, np.where(Pc == 163, 1, 1 + leg_163))  # n^2+n+41
    C1 = float(np.exp(np.sum(np.log1p(-w1 / Pc) - np.log1p(-1.0 / Pc))))
    C2 = float(np.exp(np.sum(np.log1p(-w2 / Pc) - np.log1p(-1.0 / Pc))))
    n = np.arange(1, 65536, dtype=np.int64)
    f1 = n * n + 1
    n0 = np.arange(0, 65536, dtype=np.int64)
    f2 = n0 * n0 + n0 + 41
    ok1 = bits.contains(f1)
    ok2 = bits.contains(f2)
    Ns = [100, 1000, 10000, 65535]
    rows = []
    for N in Ns:
        c1 = int(ok1[:N].sum()); c2 = int(ok2[:N].sum())
        t = np.arange(2, N + 1, dtype=float)
        bh1 = C1 * np.sum(1 / np.log(t * t + 1))            # Σ ≈ ∫ dt / ln f(t)
        t0 = np.arange(0, N, dtype=float)
        bh2 = C2 * np.sum(1 / np.log(t0 * t0 + t0 + 41))
        rows.append(dict(N=N, n2p1=c1, bh_n2p1=bh1, euler=c2, bh_euler=bh2))
    # first failure of Euler's polynomial and density of composites
    first_fail = int(n0[np.argmax(~ok2)])
    # Ulam spiral grid (side 401): value at each cell, prime flag
    side = 401
    grid = np.zeros((side, side), dtype=np.int64)
    x = y = side // 2
    v, step, dirs = 1, 1, [(1, 0), (0, -1), (-1, 0), (0, 1)]
    grid[y, x] = 1
    d = 0
    while v < side * side:
        for _ in range(2):
            dx, dy = dirs[d % 4]
            for _ in range(step):
                if v >= side * side:
                    break
                x += dx; y += dy; v += 1
                grid[y, x] = v
            d += 1
        step += 1
    ulam = bits.contains(grid).astype(np.uint8)
    cum1 = np.cumsum(ok1)[::64].tolist()
    cum2 = np.cumsum(ok2)[::64].tolist()
    return dict(C_n2p1=C1, C_euler=C2, table=rows, first_fail_euler=first_fail,
                ulam=ulam.tolist(), ulam_side=side, cum_n2p1=cum1, cum_euler=cum2)


# --------------------------------------------------------------------------- E8
def exp_explicit_formula(primes, K_list=(10, 50, 200), xmax=50.0):
    import mpmath
    mpmath.mp.dps = 20
    Kmax = max(K_list)
    zeros = [complex(mpmath.zetazero(k)) for k in range(1, Kmax + 1)]
    xs = np.linspace(2.0, xmax, 1200)
    # true psi(x) (Chebyshev), value at jumps = midpoint
    pp = primes[primes <= xmax].astype(int)
    def psi(x):
        s = 0.0
        for p in pp:
            pk = p
            while pk <= x:
                s += math.log(p)
                pk *= p
        return s
    true = [psi(x) for x in xs]
    recon = {}
    for K in K_list:
        vals = []
        for x in xs:
            s = x - math.log(2 * math.pi) - 0.5 * math.log(1 - x ** -2)
            lx = math.log(x)
            for rho in zeros[:K]:
                xr = complex(math.exp(rho.real * lx)) * complex(math.cos(rho.imag * lx),
                                                                math.sin(rho.imag * lx))
                s -= 2 * (xr / rho).real
            vals.append(s)
        recon[str(K)] = vals
    return dict(xs=xs.tolist(), psi=true, recon=recon,
                first_zeros=[z.imag for z in zeros[:10]])
