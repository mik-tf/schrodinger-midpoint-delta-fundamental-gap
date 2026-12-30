"""Draw the three Annals figures of the paper into ../figures as PDF and PNG."""
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "figures"
OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, GREEN, PURPLE, GREY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#555555"
plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "pdf.fonttype": 42,
})


def save(fig, name):
    for ext in ("pdf", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else None
        fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight", metadata=meta)
    plt.close(fig)


def fd_spectrum(V_fn, c, bc_dirichlet=True, N=401):
    if bc_dirichlet:
        h = 2.0 / (N + 1)
        x = np.linspace(-1.0 + h, 1.0 - h, N)
        diag = 2.0 / h**2 + V_fn(x)
        off = np.full(N - 1, -1.0 / h**2)
    else:
        h = 2.0 / (N - 1)
        x = np.linspace(-1.0, 1.0, N)
        diag = 2.0 / h**2 + V_fn(x)
        off = np.full(N - 1, -1.0 / h**2)
        off[0] = -math.sqrt(2.0) / h**2
        off[-1] = -math.sqrt(2.0) / h**2
    diag[(N - 1) // 2] += float(c) / h
    mat = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    vals, vecs = np.linalg.eigh(mat)
    w = np.ones(N)
    if not bc_dirichlet:
        w[0] = w[-1] = 0.5
    v0 = vecs[:, 0].copy()
    v1 = vecs[:, 1].copy()
    if not bc_dirichlet:
        v0[0] *= math.sqrt(2.0)
        v0[-1] *= math.sqrt(2.0)
        v1[0] *= math.sqrt(2.0)
        v1[-1] *= math.sqrt(2.0)
    u1 = v0 / math.sqrt(float(np.sum(w * v0 ** 2) * h))
    u2 = v1 / math.sqrt(float(np.sum(w * v1 ** 2) * h))
    if u1[(N - 1) // 2] < 0:
        u1 = -u1
    if bc_dirichlet:
        x_full = np.concatenate(([-1.0], x, [1.0]))
        u1_full = np.concatenate(([0.0], u1, [0.0]))
        u2_full = np.concatenate(([0.0], u2, [0.0]))
    else:
        x_full, u1_full, u2_full = x, u1, u2
    return float(vals[0]), float(vals[1]), x_full, u1_full, u2_full


def fig1_profiles_cusp():
    """Ground-state midpoint cusp & Step 1 reflected comparison at c = 4, a = 8 (Dirichlet)."""
    c = 4.0
    a = 8.0
    N = 401
    _, _, x, p_full, _ = fd_spectrum(lambda t: 0.0 * t, c, True, N=N)
    _, _, _, u_full, _ = fd_spectrum(lambda t: a * t, c, True, N=N)

    mid = len(x) // 2
    xh = x[mid:]
    r = u_full[mid:]
    l = u_full[mid::-1]
    p = p_full[mid:]
    s = 0.5 * (l + r)
    # Derivatives on interior [0, 1]
    dx = xh[1] - xh[0]
    lp = np.gradient(l, dx)
    rp = np.gradient(r, dx)
    sp = np.gradient(s, dx)
    pp = np.gradient(p, dx)
    W = lp * r - l * rp
    Z = sp * p - s * pp

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0))

    ax1.plot(x, p_full, color=BLUE, lw=1.4, label=r"untilted $p(x)$ ($a=0$)")
    ax1.plot(x, u_full, color=ORANGE, lw=1.4, ls="--", label=r"tilted $u(x)$ ($a=8$)")
    ax1.axvline(0.0, color=GREY, lw=0.7, ls=":")
    u0, p0 = float(u_full[mid]), float(p_full[mid])
    ax1.plot([0.0, 0.0], [u0, p0], "o", ms=3.5, color="black", zorder=5)
    ax1.annotate(
        rf"$u(0)={u0:.3f} < p(0)={p0:.3f}$",
        xy=(0.0, u0),
        xytext=(0.0, 0.14),
        ha="center",
        fontsize=8.0,
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.2},
        arrowprops={"arrowstyle": "->", "color": GREY, "lw": 0.8},
    )
    ax1.set_xlim(-1.0, 1.0)
    ax1.set_ylim(0.0, 1.25)
    ax1.set_xlabel(r"position $x$")
    ax1.set_ylabel(r"normalized ground state")
    ax1.set_title(r"Midpoint cusp ($c=4$, Dirichlet)", fontsize=9.5)
    ax1.legend(loc="upper right", fontsize=8.2)

    # Right panel: s/p on [0, 1] (using finite limit s'(1)/p'(1) at x = 1) and scaled W, Z on [0, 1]
    s_over_p = np.empty_like(xh)
    s_over_p[:-1] = s[:-1] / p[:-1]
    s_over_p[-1] = sp[-1] / pp[-1]
    ax2.plot(xh, s_over_p, color=BLUE, lw=1.4, label=r"$s(x)/p(x)$")
    ax2.plot(xh, 1.0 + 0.15 * W / np.max(W), color=ORANGE, lw=1.3, ls="--", label=r"$1 + 0.15\,W/W_{\max}$")
    ax2.plot(xh, 1.0 + 0.15 * Z / np.max(Z), color=GREEN, lw=1.3, ls="-.", label=r"$1 + 0.15\,Z/Z_{\max}$")
    ax2.axhline(1.0, color=GREY, lw=0.7, ls=":")
    ax2.set_xlim(0.0, 1.0)
    ax2.set_ylim(0.75, 1.50)
    ax2.set_xlabel(r"half-interval coordinate $x \in [0, 1]$")
    ax2.set_ylabel(r"ratio and scaled Wronskians")
    ax2.set_title(r"Step 1 monotonicity ($W > 0, Z > 0$)", fontsize=9.5)
    ax2.legend(loc="upper left", fontsize=8.0)

    fig.tight_layout(w_pad=2.0)
    save(fig, "fig1_profiles_cusp")


def fig2_hellmann_feynman():
    """Gap curves g(a, c) vs free g(0, c) across c in [0, 16] for Dirichlet and Neumann."""
    cs = np.linspace(0.0, 16.0, 33)
    tilts = [(0.0, "black", "-", r"$a=0$"), (2.0, BLUE, "-", r"$a=2$"),
             (8.0, ORANGE, "--", r"$a=8$"), (15.0, GREEN, "-.", r"$a=15$")]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for ax, bc_D, title in ((ax1, True, "Dirichlet boundary conditions"),
                            (ax2, False, "Neumann boundary conditions")):
        for a, col, ls, lab in tilts:
            gaps = []
            for c in cs:
                e1, e2, _, _, _ = fd_spectrum(lambda t, aa=a: aa * t, c, bc_D, N=301)
                gaps.append(e2 - e1)
            ax.plot(cs, gaps, color=col, ls=ls, lw=1.4, label=lab)
        ax.set_xlim(0.0, 16.0)
        ax.set_xlabel(r"barrier strength $c$")
        ax.set_title(title, fontsize=9.5)
    ax1.set_ylabel(r"affine fundamental gap $g(a, c)$")
    ax1.set_ylim(0.0, 16.5)
    ax2.set_ylim(0.0, 20.5)
    ax1.legend(loc="upper left", fontsize=8.2, ncol=2)
    fig.tight_layout(w_pad=2.0)
    save(fig, "fig2_hellmann_feynman")


def fig3_convex_gaps():
    """Left: G(V, c)/g(0, c) > 1 across c. Right: sharp contrast with attractive -gamma*delta."""
    cs = np.array([0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 35.0, 50.0])
    pots = [
        (r"$5x^2$", lambda x: 5.0 * x**2, BLUE),
        (r"$10|x-0.3|$", lambda x: 10.0 * np.abs(x - 0.3), ORANGE),
        (r"$5e^x$", lambda x: 5.0 * np.exp(x), GREEN),
        (r"$20(x+0.2)_+$", lambda x: 20.0 * np.maximum(0.0, x + 0.2), PURPLE),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for name, Vf, col in pots:
        rd, rn = [], []
        for c in cs:
            e1d0, e2d0, _, _, _ = fd_spectrum(lambda t: 0.0 * t, c, True, N=301)
            e1dv, e2dv, _, _, _ = fd_spectrum(Vf, c, True, N=301)
            rd.append((e2dv - e1dv) / (e2d0 - e1d0))
            e1n0, e2n0, _, _, _ = fd_spectrum(lambda t: 0.0 * t, c, False, N=301)
            e1nv, e2nv, _, _, _ = fd_spectrum(Vf, c, False, N=301)
            rn.append((e2nv - e1nv) / (e2n0 - e1n0))
        ax1.plot(cs, rd, color=col, ls="-", lw=1.3, label=name + " (D)")
        ax1.plot(cs, rn, color=col, ls="--", lw=1.1, alpha=0.85)
    ax1.axhline(1.0, color=GREY, lw=0.9, ls=":")
    ax1.set_yscale("log")
    ax1.set_xlim(0.0, 50.0)
    ax1.set_ylim(0.85, 450.0)
    ax1.set_xlabel(r"repulsive coupling $c \geq 0$")
    ax1.set_ylabel(r"gap ratio $G(V, c) / g(0, c)$")
    ax1.set_title(r"Convex $V$ (solid D, dashed N)", fontsize=9.5)
    ax1.legend(loc="upper left", fontsize=7.2, ncol=2)

    # Right panel: exact attractive counterexample contrast at gamma = 2.28675 (D) and 2.87066 (N)
    # Subtract (l2 - l1) - g0 inside 45-digit mpmath to avoid binary64 cancellation
    import mpmath as mp
    mp.mp.dps = 45

    def det_attr(lam, a, c, bc_D=True, deg=85):
        def side(aa):
            b1 = [mp.mpf(1), mp.mpf(0)]
            b2 = [mp.mpf(0), mp.mpf(1)]
            for n in range(2, deg + 1):
                b1.append((aa * (b1[n - 3] if n > 2 else 0) - lam * b1[n - 2]) / (n * (n - 1)))
                b2.append((aa * (b2[n - 3] if n > 2 else 0) - lam * b2[n - 2]) / (n * (n - 1)))
            if bc_D:
                return sum(b1), sum(b2)
            return sum(n * b1[n] for n in range(1, deg + 1)), sum(n * b2[n] for n in range(1, deg + 1))
        u, v = side(a)
        w, t = side(-a)
        return u * t + w * v + c * v * t

    def gap_attr_mp(a, gamma, bc_D):
        e1, e2, _, _, _ = fd_spectrum(lambda t, aa=a: aa * t, -gamma, bc_D, N=121)
        l1 = mp.findroot(lambda L: det_attr(L, mp.mpf(a), mp.mpf(-gamma), bc_D),
                         mp.mpf(e1))
        l2 = mp.findroot(lambda L: det_attr(L, mp.mpf(a), mp.mpf(-gamma), bc_D),
                         mp.mpf(e2))
        return l2 - l1

    as_grid = np.linspace(0.0, 0.025, 26)
    g0d = gap_attr_mp(0.0, 2.28675, True)
    g0n = gap_attr_mp(0.0, 2.87066, False)
    diff_d = [float((gap_attr_mp(float(a), 2.28675, True) - g0d) * mp.mpf("1e12")) for a in as_grid]
    diff_n = [float((gap_attr_mp(float(a), 2.87066, False) - g0n) * mp.mpf("1e10")) for a in as_grid]
    ax2.plot(as_grid, diff_d, color=BLUE, lw=1.4, label=r"D ($\gamma=2.28675$, $\times 10^{12}$)")
    ax2.plot(as_grid, diff_n, color=ORANGE, lw=1.4, ls="--", label=r"N ($\gamma=2.87066$, $\times 10^{10}$)")
    ax2.axhline(0.0, color=GREY, lw=0.9, ls=":")
    g01_d = float((gap_attr_mp(0.01, 2.28675, True) - g0d) * mp.mpf("1e12"))
    g01_n = float((gap_attr_mp(0.01, 2.87066, False) - g0n) * mp.mpf("1e10"))
    ax2.plot([0.01], [g01_d], "o", ms=4.0, color=BLUE)
    ax2.plot([0.01], [g01_n], "s", ms=4.0, color=ORANGE)
    ax2.set_xlim(0.0, 0.025)
    ax2.set_xlabel(r"linear tilt $a$")
    ax2.set_ylabel(r"scaled gap shift $g(a,-\gamma)-g(0,-\gamma)$")
    ax2.set_title(r"Attractive failure ($c=-\gamma < 0$)", fontsize=9.5)
    ax2.legend(loc="lower left", fontsize=7.6)

    fig.tight_layout(w_pad=2.0)
    save(fig, "fig3_convex_gaps")


if __name__ == "__main__":
    fig1_profiles_cusp()
    fig2_hellmann_feynman()
    fig3_convex_gaps()
    print("wrote", ", ".join(sorted(p.name for p in OUT.glob("fig*"))))
