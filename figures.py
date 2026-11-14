"""
figures.py — build every figure in the paper from results/*.json.

Usage:  python figures.py          (writes figures/fig*.png at 200 dpi)

Style follows one small system: a light surface, recessive grid, 2 px data
lines, and a fixed categorical order (blue, orange, aqua) validated for
colour-vision deficiency; every multi-series plot has a legend.
"""
import json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e0", "#fcfcfb"

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11,
    "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "legend.frameon": False, "legend.fontsize": 9, "text.color": INK,
})


def R(name):
    return json.load(open(f"results/{name}.json"))


def save(fig, name):
    fig.tight_layout()
    fig.savefig(f"figures/{name}.png", dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ Fig 1
def fig_counting():
    c = R("counting")
    x = np.array(c["grid"], float)
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    ax.plot(x, c["li_err_norm"], color=S1, lw=1.4, label="li(x) − π(x)")
    ax.plot(c["R_grid"], c["R_err_norm"], color=S2, lw=1.4, label="R(x) − π(x)")
    ax.axhline(0, color=MUTED, lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("error ÷ (√x / ln x)")
    ax.set_title("Fig. 1  Error in the prime-counting approximations, normalised")
    ax.set_ylim(-0.8, 3.3)
    ax.legend(loc="upper right", ncol=2)
    ax.text(150, 0.72, "li(x) stays ≈ 1–2 units above π(x); R(x) oscillates about 0",
            fontsize=8.5, color=INK2)
    save(fig, "fig01_counting")


# ------------------------------------------------------------------ Fig 2
def fig_races():
    r = R("races")
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    for key, col, lab in [("mod4", S1, "mod 4: π(x;4,3) − π(x;4,1)"),
                          ("mod3", S2, "mod 3: π(x;3,2) − π(x;3,1)")]:
        d = r[key]
        ax.plot(d["xs"], d["E"], color=col, lw=1.2, label=lab)
    ax.axhline(0, color=INK2, lw=1)
    ax.axhline(1, color=MUTED, lw=1, ls="--")
    ax.text(1.2e9, 3.1, "dashed: predicted\nmean = 1", color=INK2, fontsize=8.5)
    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("(ln x / √x) × lead")
    ax.annotate("first reversal\nx = 26 861", xy=(26861, -0.05), xytext=(2e3, -1.6),
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8), fontsize=8.5, color=INK2)
    for xr in (616841, 12306137, 951784481):
        ax.plot([xr], [0], marker="v", color=INK, ms=6, zorder=5)
    ax.text(1.5e5, -1.6, "▼ later reversals: 6.2×10⁵, 1.2×10⁷, 9.5×10⁸",
            fontsize=8.5, color=INK2)
    ax.set_ylim(-2.2, 4.2)
    ax.legend(loc="upper left")
    ax.set_title("Fig. 2  Chebyshev's bias: the normalised prime races")
    save(fig, "fig02_races")


# ------------------------------------------------------------------ Fig 3
def fig_gaps():
    g = R("gaps")
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.8))
    e = np.array(g["norm_edges"]); h = np.array(g["norm_hist"])
    mid = (e[1:] + e[:-1]) / 2
    a.bar(mid, h, width=(e[1] - e[0]) * 0.85, color=S1, label="primes in [2³¹, 2³²]")
    t = np.linspace(0, 8, 200)
    a.plot(t, np.exp(-t), color=S2, label="Poisson model e^(−t)")
    a.set_yscale("log"); a.set_ylim(1e-4, 2)
    a.set_xlabel("normalised gap  g / ln p"); a.set_ylabel("density")
    a.set_title("(a) Gaps are nearly exponential")
    a.legend(loc="upper right")
    spec = np.array(g["spectrum_window"], float)
    hs = np.arange(len(spec))
    sel = (hs >= 2) & (hs % 2 == 0)
    col = [S2 if v % 6 == 0 else S1 for v in hs[sel]]
    b.bar(hs[sel], spec[sel] / spec.sum(), width=1.6, color=col)
    b.set_xlabel("gap g"); b.set_ylabel("share of gaps")
    b.set_title("(b) Multiples of 6 stand out")
    from matplotlib.patches import Patch
    b.legend(handles=[Patch(color=S2, label="6 | g"), Patch(color=S1, label="6 ∤ g")])
    fig.suptitle("Fig. 3  The distribution of prime gaps", x=0.01, ha="left",
                 fontweight="bold", fontsize=11)
    save(fig, "fig03_gaps")


# ------------------------------------------------------------------ Fig 4
def fig_records():
    g = R("gaps")
    rec = [r for r in g["records"] if r["p"] > 10]
    L = np.array([math.log(r["p"]) ** 2 for r in rec])
    G = np.array([r["gap"] for r in rec])
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    t = np.linspace(0, L.max() * 1.05, 100)
    ax.plot(t, t, color=S2, label="Cramér: g = (ln p)²")
    ax.plot(t, 2 * math.exp(-0.5772156649) * t, color=S3, ls="--",
            label="Granville: g = 2e^(−γ)(ln p)² ≈ 1.12 (ln p)²")
    ax.scatter(L, G, s=28, color=S1, zorder=3, edgecolor=SURF, linewidth=1,
               label="record (maximal) gaps below 2³²")
    best = max(rec, key=lambda r: r["cramer"] if r["p"] > 100 else 0)
    ax.annotate(f"g = {best['gap']} after p = {best['p']:,}\nratio {best['cramer']:.3f}",
                xy=(math.log(best["p"]) ** 2, best["gap"]), xytext=(150, 330),
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8), fontsize=8.5, color=INK2)
    ax.set_xlabel("(ln p)²"); ax.set_ylabel("record gap g")
    ax.legend(loc="upper left")
    ax.set_title("Fig. 4  Record gaps against the Cramér scale")
    save(fig, "fig04_records")


# ------------------------------------------------------------------ Fig 5
def fig_pairs():
    p = R("pairs")
    hs = p["hs"]
    obs = np.array([p["counts"][str(h)][-1] for h in hs], float)
    sing = np.array([p["singular"][str(h)] for h in hs])
    ratio = np.array([p["ratio_at_X"][str(h)] for h in hs])
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.6, 5.4), sharex=True,
                               gridspec_kw=dict(height_ratios=[2.2, 1]))
    a.bar(hs, obs / obs[0], width=1.5, color=S1, label="observed π_h(X) / π_2(X)")
    a.scatter(hs, sing / sing[0], s=14, color=S2, zorder=3, label="Hardy–Littlewood S(h)/S(2)")
    a.set_ylabel("relative frequency")
    a.set_ylim(0, 3.3)
    a.legend(loc="upper left", ncol=2)
    a.set_title("Fig. 5  Prime pairs (p, p+h) below X ≈ 4.29×10⁹")
    b.axhline(1, color=MUTED, lw=1)
    b.plot(hs, ratio, color=S1, marker="o", ms=3, lw=1)
    b.set_ylim(0.999, 1.001)
    b.set_ylabel("observed ÷ HL")
    b.set_xlabel("shift h")
    save(fig, "fig05_pairs")


# ------------------------------------------------------------------ Fig 6
def fig_lastdigit():
    r = R("residues")["moduli"]["10"]
    H = np.array(r["counts_total"], float)
    T = H / H.sum(1, keepdims=True)
    cmap = LinearSegmentedColormap.from_list("div", [S1, "#f2f1ee", S2])
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    im = ax.imshow(T, cmap=cmap, norm=TwoSlopeNorm(0.25, 0.17, 0.33))
    lab = ["1", "3", "7", "9"]
    ax.set_xticks(range(4), lab); ax.set_yticks(range(4), lab)
    ax.set_xlabel("last digit of the next prime"); ax.set_ylabel("last digit of p")
    ax.grid(False)
    for i in range(4):
        for j in range(4):
            ax.text(j, i, f"{100*T[i,j]:.1f}%", ha="center", va="center", fontsize=10, color=INK)
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label("share of transitions (uniform = 25%)")
    ax.set_title("Fig. 6  Last digits of consecutive primes < 2³²")
    save(fig, "fig06_lastdigit")


# ------------------------------------------------------------------ Fig 7
def fig_lambda():
    r = R("residues")
    L = np.array(r["window_lnx"])
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    for q, col in [("3", S1), ("10", S2), ("7", S3)]:
        d = r["moduli"][q]
        phi = d["phi"]
        ax.plot(L, d["lam_eff"], color=col, marker="o", ms=3, lw=1.6,
                label=f"q = {q}: data Λ_eff(x)")
        los = np.log(L) - 2 * d["c2_diag"] / (phi - 1)
        ax.plot(L, los, color=col, ls="--", lw=1.4, label=f"q = {q}: Lemke Oliver–Soundararajan")
    ax.set_xlabel("ln x"); ax.set_ylabel("effective sieve factor Λ_eff")
    ax.legend(loc="upper left", ncol=2, fontsize=8)
    ax.set_ylim(1.8, 5.2)
    ax.set_title("Fig. 7  Diagonal deficit, rescaled: data vs the two-term LO–S formula")
    save(fig, "fig07_lambda")


# ------------------------------------------------------------------ Fig 8
def fig_wheel():
    w = R("wheel"); r = R("residues")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.0))
    for q, col in [("3", S1), ("10", S2), ("7", S3)]:
        lev = w["moduli"][q]["levels"]
        ys = [int(y) for y in lev]
        e = [lev[str(y)]["rms_err"][-1] for y in ys]
        a.plot(ys, e, color=col, marker="o", ms=4, label=f"q = {q}")
        a.axhline(w["moduli"][q]["noise_rms"][-1], color=col, lw=1, ls=":")
    a.set_yscale("log")
    a.set_xlabel("sieving level y  (wheel W = lcm(q, y#))")
    a.set_ylabel("RMS error of transition matrix")
    a.set_title("(a) Error vs sieving level, top window")
    a.text(2.2, 1.3e-4, "dotted: sampling noise", fontsize=8, color=INK2)
    a.legend(loc="upper right")
    # (b) mod 10 entries, top window
    T = np.array(r["moduli"]["10"]["mats"][-1])
    lev = w["moduli"]["10"]["levels"]
    P10 = np.array(lev["2"]["pred_last"]); Pbig = np.array(lev["19"]["pred_last"])
    lab = ["1", "3", "7", "9"]
    names = [f"{lab[i]}→{lab[j]}" for i in range(4) for j in range(4)]
    xs = np.arange(16)
    b.scatter(xs, T.ravel(), s=110, facecolor="none", edgecolor=S1, linewidth=2,
              label="data, x ∈ [2.6×10⁹, 2³²]", zorder=3)
    b.scatter(xs, P10.ravel(), s=30, marker="s", color=S2, label="wheel W = 10", zorder=3)
    b.scatter(xs, Pbig.ravel(), s=22, marker="D", color=S3, label="wheel W = 19# = 9 699 690", zorder=4)
    b.axhline(0.25, color=MUTED, lw=1)
    b.set_xticks(xs, names, rotation=90, fontsize=8)
    b.set_ylabel("transition probability")
    b.set_title("(b) Mod 10: data vs two wheels")
    b.set_ylim(0.12, 0.33)
    b.legend(loc="lower center", fontsize=8, ncol=1)
    fig.suptitle("Fig. 8  The sieved wheel model reproduces consecutive-prime residues",
                 x=0.01, ha="left", fontweight="bold", fontsize=11)
    save(fig, "fig08_wheel")


# ------------------------------------------------------------------ Fig 9
def fig_goldbach():
    g = R("goldbach")["comet"]
    N = np.array(g["N"], float); r = np.array(g["r"], float)
    pred = np.array(g["pred"]); fac = np.array(g["fac"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.0))
    m3 = (N % 3 == 0)
    a.scatter(N[~m3], r[~m3], s=1.5, color=S1, label="3 ∤ 2n", rasterized=True)
    a.scatter(N[m3], r[m3], s=1.5, color=S2, label="3 | 2n", rasterized=True)
    a.set_xlabel("2n"); a.set_ylabel("r(2n), ordered prime pairs")
    a.set_title("(a) The Goldbach comet")
    a.legend(loc="upper left", markerscale=6)
    b.scatter(N[N >= 1000], (r / pred)[N >= 1000], s=1.5, color=S1, rasterized=True)
    b.axhline(1, color=S2, lw=1.5)
    b.set_xscale("log")
    b.set_ylim(0.85, 1.15)
    b.set_xlabel("2n"); b.set_ylabel("r(2n) ÷ Hardy–Littlewood")
    b.set_title("(b) Normalised by the singular series")
    fig.suptitle("Fig. 9  Goldbach representations up to 2×10⁶", x=0.01, ha="left",
                 fontweight="bold", fontsize=11)
    save(fig, "fig09_goldbach")


# ------------------------------------------------------------------ Fig 10
def fig_pmin():
    g = R("goldbach")
    rec = [x for x in g["pmin_records"] if x["n2"] >= 30]
    lnN = np.array([math.log(x["n2"]) for x in rec])
    p = np.array([x["pmin"] for x in rec])
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    t = np.linspace(3, 21, 200)
    ax.plot(t, t ** 2, color=S2, label="(ln 2n)²")
    ax.plot(t, t ** 2 * np.log(t) / 0.6601618, color=S3, ls="--", label="(1/C₂)(ln 2n)² ln ln 2n ≈ 1.515 (ln 2n)² ln ln 2n")
    ax.scatter(lnN, p, s=26, color=S1, zorder=3, edgecolor=SURF, label="record minimal Goldbach primes")
    ax.annotate("2n = 721 013 438\np_min = 1789", xy=(lnN[-1], p[-1]), xytext=(13.5, 1500),
                arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8), fontsize=8.5, color=INK2)
    ax.set_xlabel("ln 2n"); ax.set_ylabel("p_min(2n)")
    ax.legend(loc="upper left")
    ax.set_title("Fig. 10  Smallest prime in a Goldbach partition, records to 10⁹")
    save(fig, "fig10_pmin")


# ------------------------------------------------------------------ Fig 11
def fig_ulam():
    p = R("polynomials")
    U = np.array(p["ulam"], dtype=float)[100:301, 100:301]
    fig, ax = plt.subplots(figsize=(5.4, 5.4))
    ax.imshow(U, cmap=LinearSegmentedColormap.from_list("u", [SURF, "#104281"]),
              interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Fig. 11  Ulam spiral, central 201 × 201 cells")
    save(fig, "fig11_ulam")


# ------------------------------------------------------------------ Fig 12
def fig_poly():
    p = R("polynomials")
    rows = p["table"]
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    c1 = np.array(p["cum_n2p1"], float); c2 = np.array(p["cum_euler"], float)
    n = np.arange(len(c1)) * 64 + 1
    # BH predictions along the way
    t = np.arange(1, 65536, dtype=float)
    bh1 = p["C_n2p1"] * np.cumsum(np.where(t >= 2, 1 / np.log(t * t + 1), 0))[::64]
    t0 = np.arange(0, 65535, dtype=float)
    bh2 = p["C_euler"] * np.cumsum(1 / np.log(t0 * t0 + t0 + 41))[::64]
    k = min(len(c1), len(bh1)); k2 = min(len(c2), len(bh2))
    ax.plot(n[:k], c1[:k] / bh1[:k], color=S1, label="n² + 1")
    ax.plot(n[:k2], c2[:k2] / bh2[:k2], color=S2, label="n² + n + 41 (Euler)")
    ax.axhline(1, color=MUTED, lw=1)
    ax.set_ylim(0.85, 1.15)
    ax.set_xscale("log"); ax.set_xlim(100, 70000)
    ax.set_xlabel("N"); ax.set_ylabel("count ÷ Bateman–Horn")
    ax.legend(loc="upper right")
    ax.set_title("Fig. 12  Prime values of quadratics vs the Bateman–Horn conjecture")
    save(fig, "fig12_poly")


# ------------------------------------------------------------------ Fig 13
def fig_explicit():
    e = R("explicit")
    xs = np.array(e["xs"])
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    ax.plot(xs, e["psi"], color=INK, lw=1.6, label="ψ(x), true")
    for K, col in [("10", S2), ("50", S3), ("200", S1)]:
        ax.plot(xs, e["recon"][K], color=col, lw=1.2, label=f"{K} zeros")
    ax.set_xlabel("x"); ax.set_ylabel("ψ(x)")
    ax.legend(loc="upper left")
    ax.set_title("Fig. 13  Rebuilding ψ(x) from the zeros of ζ(s)")
    save(fig, "fig13_explicit")


if __name__ == "__main__":
    for f in [fig_counting, fig_races, fig_gaps, fig_records, fig_pairs, fig_lastdigit,
              fig_lambda, fig_wheel, fig_goldbach, fig_pmin, fig_ulam, fig_poly, fig_explicit]:
        f()
        print("ok", f.__name__)
