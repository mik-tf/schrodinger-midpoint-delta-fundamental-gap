#!/usr/bin/env python3
"""Independent 45-digit verification for W10-A2-R:
The Sharp Fundamental Gap for 1D Schrodinger Operators with Repulsive
Midpoint Point Interaction +c*delta(x) (c >= 0, Dirichlet and Neumann BCs)
and Convex Potentials.

Uses mpmath (dps=45) Taylor-series exact ODE integration + Gauss-Legendre
quadrature, numpy tridiagonal eigensolvers with Richardson extrapolation,
and exact Python Fraction arithmetic (zero scipy dependency).
"""
import math
import sys
from fractions import Fraction as F
import numpy as np
import mpmath as mp

mp.mp.dps = 45


def half_taylor_coeffs(a, lam, deg=105):
    """Taylor coefficients at x=0 for y'' = (a*x - lam)*y on [0, 1].
    Returns (b1, b2) for basis phi1(0)=1, phi1'(0)=0 and phi2(0)=0, phi2'(0)=1.
    """
    b1 = [mp.mpf(1), mp.mpf(0)]
    b2 = [mp.mpf(0), mp.mpf(1)]
    for n in range(2, deg + 1):
        t1 = (a * (b1[n - 3] if n > 2 else mp.mpf(0)) - lam * b1[n - 2]) / (n * (n - 1))
        t2 = (a * (b2[n - 3] if n > 2 else mp.mpf(0)) - lam * b2[n - 2]) / (n * (n - 1))
        b1.append(t1)
        b2.append(t2)
    return b1, b2


def eval_series_and_deriv(coeffs, x):
    """Evaluate sum c_n x^n and its derivative at x via Horner's method."""
    val = mp.mpf(0)
    dval = mp.mpf(0)
    for n in range(len(coeffs) - 1, -1, -1):
        val = val * x + coeffs[n]
        if n >= 1:
            dval = dval * x + n * coeffs[n]
    return val, dval


def half_traces_mp(a, lam, bc_dirichlet=True, deg=85):
    b1p, b2p = half_taylor_coeffs(a, lam, deg)
    b1m, b2m = half_taylor_coeffs(-a, lam, deg)
    if bc_dirichlet:
        u = sum(b1p)
        v = sum(b2p)
        w = sum(b1m)
        t = sum(b2m)
    else:
        u = sum(n * b1p[n] for n in range(1, deg + 1))
        v = sum(n * b2p[n] for n in range(1, deg + 1))
        w = sum(n * b1m[n] for n in range(1, deg + 1))
        t = sum(n * b2m[n] for n in range(1, deg + 1))
    return u, v, w, t


def det_mp(lam, a, c, bc_dirichlet=True, deg=85):
    """Matching determinant for -psi'' + (a*x + c*delta(x))*psi = lam*psi."""
    u, v, w, t = half_traces_mp(a, lam, bc_dirichlet, deg=deg)
    return u * t + w * v + c * v * t


def fd_eigs_np(V_fn, c, bc_dirichlet=True, N=81):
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
    # Construct dense symmetric tridiagonal? No, for N <= 1601 tridiagonal eigh on banded/dense
    mat = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    vals = np.linalg.eigvalsh(mat)
    return float(vals[0]), float(vals[1])


def exact_eigs_mp(a, c, bc_dirichlet=True, deg=85):
    a_mp = mp.mpf(a)
    c_mp = mp.mpf(c)
    e0, e1 = fd_eigs_np(lambda x: float(a) * x, float(c), bc_dirichlet, N=81)
    l1 = mp.findroot(lambda L: det_mp(L, a_mp, c_mp, bc_dirichlet, deg=deg), mp.mpf(e0))
    l2 = mp.findroot(lambda L: det_mp(L, a_mp, c_mp, bc_dirichlet, deg=deg), mp.mpf(e1))
    assert abs(det_mp(l1, a_mp, c_mp, bc_dirichlet, deg=deg)) < mp.mpf("1e-36")
    assert abs(det_mp(l2, a_mp, c_mp, bc_dirichlet, deg=deg)) < mp.mpf("1e-36")
    assert l1 < l2
    return l1, l2


def exact_free_eigs_mp(c, bc_dirichlet=True):
    """Solve k*cot(k) = -c/2 (D) or k*tan(k) = c/2 (N) directly at 45 digits."""
    c_mp = mp.mpf(c)
    if bc_dirichlet:
        if c == 0:
            k1 = mp.pi / 2
        else:
            k1 = mp.findroot(lambda k: k * mp.cos(k) + (c_mp / 2) * mp.sin(k),
                             (mp.pi / 2 + mp.mpf("1e-6"), mp.pi - mp.mpf("1e-6")),
                             solver="anderson")
        l1 = k1**2
        l2 = mp.pi**2
    else:
        if c == 0:
            k1 = mp.mpf(0)
        else:
            k1 = mp.findroot(lambda k: k * mp.sin(k) - (c_mp / 2) * mp.cos(k),
                             (mp.mpf("1e-6"), mp.pi / 2 - mp.mpf("1e-6")),
                             solver="anderson")
        l1 = k1**2
        l2 = (mp.pi / 2) ** 2
    return l1, l2, k1


def _build_gl_mp(n=40):
    """Refine Gauss-Legendre nodes and weights on [0, 1] to full mp.mp.dps precision."""
    xs_f, _ = np.polynomial.legendre.leggauss(n)
    nodes_01 = []
    weights_01 = []
    for x0 in xs_f:
        x = mp.mpf(repr(float(x0)))
        for _ in range(4):
            # P_n(x) and P'_n(x) via three-term recurrence
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            x -= p1 / dp
        p0, p1 = mp.mpf(1), x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        w = 2 / ((1 - x * x) * dp * dp)
        nodes_01.append(0.5 * (x + 1))
        weights_01.append(0.5 * w)
    return nodes_01, weights_01


_GL40_NODES_01, _GL40_WEIGHTS_01 = _build_gl_mp(40)


def normalized_mode_data(a, lam, bc_dirichlet=True, deg=70):
    """Return Taylor series for r(x)=psi(x) and l(x)=psi(-x) on [0, 1],
    L2-normalized on [-1, 1] via 40-point Gauss-Legendre quadrature.
    """
    a_mp = mp.mpf(a)
    u, v, w, t = half_traces_mp(a_mp, lam, bc_dirichlet, deg)
    b1p, b2p = half_taylor_coeffs(a_mp, lam, deg)
    b1m, b2m = half_taylor_coeffs(-a_mp, lam, deg)
    # psi(0) = 1; psi'(0+) = -u/v; l'(0+) = -psi'(0-) = -w/t
    slope_r = -u / v
    slope_l = -w / t
    r_coeffs = [b1p[n] + slope_r * b2p[n] for n in range(deg + 1)]
    l_coeffs = [b1m[n] + slope_l * b2m[n] for n in range(deg + 1)]
    norm2 = mp.mpf(0)
    for xq, wq in zip(_GL40_NODES_01, _GL40_WEIGHTS_01):
        rv, _ = eval_series_and_deriv(r_coeffs, xq)
        lv, _ = eval_series_and_deriv(l_coeffs, xq)
        norm2 += wq * (rv * rv + lv * lv)
    inv_norm = 1 / mp.sqrt(norm2)
    r_coeffs = [c * inv_norm for c in r_coeffs]
    l_coeffs = [c * inv_norm for c in l_coeffs]
    return l_coeffs, r_coeffs


def verify_step1_and_step2():
    print("=== [1] Free Spectrum Closed Form vs Taylor Determinant (dps=45) ===")
    for bc_dirichlet, label in [(True, "Dirichlet"), (False, "Neumann")]:
        for c in [0.0, 0.5, 2.0, 10.0, 50.0]:
            l1_det, l2_det = exact_eigs_mp(0.0, c, bc_dirichlet)
            l1_cf, l2_cf, k1 = exact_free_eigs_mp(c, bc_dirichlet)
            err1 = abs(l1_det - l1_cf)
            err2 = abs(l2_det - l2_cf)
            assert err1 < mp.mpf("1e-38"), f"Free l1 mismatch: {err1}"
            assert err2 < mp.mpf("1e-38"), f"Free l2 mismatch: {err2}"
            print(
                f"  {label:9s} c={c:4.1f}: k1={mp.nstr(k1, 14)}, "
                f"lam1={mp.nstr(l1_cf, 14)}, lam2={mp.nstr(l2_cf, 14)}, "
                f"g(0,c)={mp.nstr(l2_cf - l1_cf, 14)} (err={mp.nstr(max(err1, err2), 2)})"
            )

    print("\n=== [2] Step 1 (W>0, Z>0, u(0)<p(0)) & Step 2 (Hellmann-Feynman Integration) ===")
    gl_nodes, gl_weights = np.polynomial.legendre.leggauss(8)
    xs_grid = [mp.mpf(k) / 25 for k in range(1, 25)]

    for bc_dirichlet, label in [(True, "Dirichlet"), (False, "Neumann")]:
        for a, c in [(2.0, 0.5), (2.0, 1.5), (8.0, 4.0), (15.0, 12.0), (10.0, 50.0)]:
            l1_a, l2_a = exact_eigs_mp(a, c, bc_dirichlet)
            l1_0, l2_0, _ = exact_free_eigs_mp(c, bc_dirichlet)
            l_c, r_c = normalized_mode_data(a, l1_a, bc_dirichlet)
            lv_c, rv_c = normalized_mode_data(a, l2_a, bc_dirichlet)
            lp_c, rp_c = normalized_mode_data(0.0, l1_0, bc_dirichlet)

            min_W = mp.mpf("inf")
            min_Z = mp.mpf("inf")
            prev_ds = mp.mpf(0)
            prev_sp = (r_c[0] + l_c[0]) / (2 * rp_c[0])
            for x in xs_grid:
                lv, lpv = eval_series_and_deriv(l_c, x)
                rv, rpv = eval_series_and_deriv(r_c, x)
                pv, ppv = eval_series_and_deriv(rp_c, x)
                sv = (lv + rv) / 2
                spv = (lpv + rpv) / 2
                dv = (lv - rv) / 2
                W = lpv * rv - lv * rpv
                Z = spv * pv - sv * ppv
                if W < min_W:
                    min_W = W
                if Z < min_Z:
                    min_Z = Z
                assert W > 0, f"W <= 0 at x={x}"
                assert Z > 0, f"Z <= 0 at x={x}"
                ds_now = dv / sv
                sp_now = sv / pv
                assert ds_now > prev_ds, "d/s not strictly increasing"
                assert sp_now > prev_sp, "s/p not strictly increasing"
                prev_ds = ds_now
                prev_sp = sp_now

            # Check W(1)=0, Z(0)=0, Z(1)=0
            l1v, l1pv = eval_series_and_deriv(l_c, mp.mpf(1))
            r1v, r1pv = eval_series_and_deriv(r_c, mp.mpf(1))
            p1v, p1pv = eval_series_and_deriv(rp_c, mp.mpf(1))
            W1 = l1pv * r1v - l1v * r1pv
            Z1 = ((l1pv + r1pv) / 2) * p1v - ((l1v + r1v) / 2) * p1pv
            assert abs(W1) < mp.mpf("1e-35"), f"W(1) nonzero: {W1}"
            assert abs(Z1) < mp.mpf("1e-35"), f"Z(1) nonzero: {Z1}"

            u0 = r_c[0]
            p0 = rp_c[0]
            v0 = rv_c[0]
            assert 0 < u0 < p0, f"Expected u(0) < p(0), got {u0} vs {p0}"

            # Hellmann-Feynman derivative in 45-digit arithmetic
            dc_exact = v0**2 + p0**2 - u0**2
            assert dc_exact > 0
            h = mp.mpf("1e-11")
            l1_ap, l2_ap = exact_eigs_mp(a, c + h, bc_dirichlet)
            l1_0p, l2_0p = exact_eigs_mp(0.0, c + h, bc_dirichlet)
            l1_am, l2_am = exact_eigs_mp(a, c - h, bc_dirichlet)
            l1_0m, l2_0m = exact_eigs_mp(0.0, c - h, bc_dirichlet)
            dc_fd = (((l2_ap - l1_ap) - (l2_0p - l1_0p)) - ((l2_am - l1_am) - (l2_0m - l1_0m))) / (2 * h)
            hf_err = abs(dc_exact - dc_fd)
            assert hf_err < mp.mpf("1e-18"), f"HF derivative mismatch: {hf_err}"

            # Integrate dc_exact over [0, c] using composite 8-pt Gauss-Legendre
            # splitting at 4.0 and 16.0 to resolve the c -> 0 region cleanly
            c_mp = mp.mpf(c)
            pts = [mp.mpf(0)]
            if c_mp > 4:
                pts.append(mp.mpf(4))
            if c_mp > 16:
                pts.append(mp.mpf(16))
            pts.append(c_mp)
            sub_intervals = list(zip(pts[:-1], pts[1:]))
            int_val = mp.mpf(0)
            for c_lo, c_hi in sub_intervals:
                sub_sum = mp.mpf(0)
                for node, weight in zip(gl_nodes, gl_weights):
                    cq = c_lo + (c_hi - c_lo) * (mp.mpf(float(node)) + 1) / 2
                    q1a, q2a = exact_eigs_mp(a, cq, bc_dirichlet)
                    q10, _, _ = exact_free_eigs_mp(cq, bc_dirichlet)
                    _, rqa = normalized_mode_data(a, q1a, bc_dirichlet)
                    _, rq2 = normalized_mode_data(a, q2a, bc_dirichlet)
                    _, rq0 = normalized_mode_data(0.0, q10, bc_dirichlet)
                    integrand = rq2[0] ** 2 + rq0[0] ** 2 - rqa[0] ** 2
                    sub_sum += mp.mpf(float(weight)) * integrand
                int_val += sub_sum * (c_hi - c_lo) / 2

            l1_a0, l2_a0 = exact_eigs_mp(a, 0.0, bc_dirichlet)
            l1_00, l2_00, _ = exact_free_eigs_mp(0.0, bc_dirichlet)
            gap_gain_0 = (l2_a0 - l1_a0) - (l2_00 - l1_00)
            gap_gain_c = (l2_a - l1_a) - (l2_0 - l1_0)
            int_err = abs(int_val - (gap_gain_c - gap_gain_0))
            assert gap_gain_0 > 0 and gap_gain_c > 0
            assert int_err < mp.mpf("1e-7"), f"Quadrature mismatch: {int_err}"
            print(
                f"  [{label:9s} a={a:4.1f}, c={c:4.1f}] minW={mp.nstr(min_W, 3)}, "
                f"minZ={mp.nstr(min_Z, 3)}, u0={mp.nstr(u0, 8)}<p0={mp.nstr(p0, 8)}, "
                f"HF_err={mp.nstr(hf_err, 2)}, int_err={mp.nstr(int_err, 2)}, "
                f"g(a,c)-g(0,c)={mp.nstr(gap_gain_c, 8)}"
            )


def verify_step3_convex_potentials():
    print("\n=== [3] Non-Affine Convex Potentials V(x) (FD Richardson + Chord Descent) ===")
    potentials = [
        ("5x^2", lambda x: 5.0 * x**2),
        ("10|x-0.3|", lambda x: 10.0 * np.abs(x - 0.3)),
        ("20(x+0.2)_+", lambda x: 20.0 * np.maximum(0.0, x + 0.2)),
        ("5exp(x)", lambda x: 5.0 * np.exp(x)),
        ("15(x^2-0.4x)", lambda x: 15.0 * (x**2 - 0.4 * x)),
        ("8(x-0.5)^4", lambda x: 8.0 * (x - 0.5) ** 4),
    ]
    for bc_dirichlet, label in [(True, "Dirichlet"), (False, "Neumann")]:
        for c in [0.0, 0.5, 2.0, 10.0, 50.0]:
            l1_0, l2_0, _ = exact_free_eigs_mp(c, bc_dirichlet)
            g0 = float(l2_0 - l1_0)
            parts = []
            for name, Vf in potentials:
                e1_c, e2_c = fd_eigs_np(Vf, c, bc_dirichlet, N=201)
                e1_f, e2_f = fd_eigs_np(Vf, c, bc_dirichlet, N=401)
                g_c = e2_c - e1_c
                g_f = e2_f - e1_f
                # Richardson extrapolation O(h^2) for smooth/piecewise potentials
                g_ext = (4.0 * g_f - g_c) / 3.0
                ratio = g_ext / g0
                assert ratio > 1.05, f"Gap ratio too small: {label} c={c} {name}: {ratio}"
                parts.append(f"{name}:{ratio:.4f}")
            print(f"  {label:9s} c={c:4.1f} (g0={g0:.5f}): " + ", ".join(parts))

    # Direct verification of Wronskian monotonicity and chord descent integral on V(x)=5x^2, c=2.0
    for bc_dirichlet, label in [(True, "Dirichlet"), (False, "Neumann")]:
        N = 401
        if bc_dirichlet:
            h = 2.0 / (N + 1)
            x = np.linspace(-1.0 + h, 1.0 - h, N)
            diag = 2.0 / h**2 + 5.0 * x**2
            off = np.full(N - 1, -1.0 / h**2)
        else:
            h = 2.0 / (N - 1)
            x = np.linspace(-1.0, 1.0, N)
            diag = 2.0 / h**2 + 5.0 * x**2
            off = np.full(N - 1, -1.0 / h**2)
            off[0] = -math.sqrt(2.0) / h**2
            off[-1] = -math.sqrt(2.0) / h**2
        diag[(N - 1) // 2] += 2.0 / h
        mat = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
        vals, vecs = np.linalg.eigh(mat)
        w = np.ones(N)
        if not bc_dirichlet:
            w[0] = w[-1] = 0.5
        v0 = vecs[:, 0].copy()
        v1 = vecs[:, 1].copy()
        if not bc_dirichlet:
            # Undo similarity scaling diag(1/sqrt(2), 1, ..., 1, 1/sqrt(2)) on endpoint values
            v0[0] *= math.sqrt(2.0)
            v0[-1] *= math.sqrt(2.0)
            v1[0] *= math.sqrt(2.0)
            v1[-1] *= math.sqrt(2.0)
        u1 = v0 / math.sqrt(float(np.sum(w * v0 ** 2) * h))
        u2 = v1 / math.sqrt(float(np.sum(w * v1 ** 2) * h))
        if u1[(N - 1) // 2] < 0:
            u1 = -u1
        f = u2**2 - u1**2
        sign_changes = np.where(f[:-1] * f[1:] <= 0)[0]
        assert len(sign_changes) == 2, f"Expected 2 crossings for f=u2^2-u1^2, got {len(sign_changes)}"
        x1 = float(x[sign_changes[0]])
        x2 = float(x[sign_changes[1]])
        V = 5.0 * x**2
        V1 = 5.0 * x1**2
        V2 = 5.0 * x2**2
        m = (V2 - V1) / (x2 - x1)
        q = V1 - m * x1
        chord_prod = (V - (m * x + q)) * f
        min_prod = float(np.min(chord_prod))
        descent = -float(np.sum(w * chord_prod) * h)
        assert min_prod >= -1e-3, f"Chord sign violated: {min_prod}"
        assert descent < -0.5, f"Expected negative descent derivative, got {descent}"
        print(
            f"  [Chord descent V=5x^2, c=2.0, {label:9s}] crossings=({x1:.4f}, {x2:.4f}), "
            f"min((V-mx-q)f)={min_prod:+.2e}, descent_deriv={descent:.5f} < 0"
        )


def verify_attractive_counterexample():
    print("\n=== [4] Exact Rational Falsification Check for Attractive -gamma*delta(x) ===")

    # Cauchy remainder bound on R=6 for |lam| < 10, |a| <= 0.01, deg = 100:
    # Matrix norm for (y, y'/4) is <= 4, so |y| <= exp(24) on |z|=6 and |b_n| <= exp(24)/6^n.
    tail_bound = 123 * math.exp(24.0) / (6.0**101)
    trace_bound = 4 * math.exp(24.0) + 1.0
    det_err_bound = 2.0 * (2.0 * trace_bound + 3.0 * trace_bound) * tail_bound
    assert tail_bound < 1e-65 and det_err_bound < 8.9e-55 < 1e-52

    def trace_rat(a, lam, bc_dirichlet, p, q):
        b = [F(p), F(q)]
        for n in range(2, 101):
            b.append((a * (b[n - 3] if n > 2 else 0) - lam * b[n - 2]) / (n * (n - 1)))
        return sum(b) if bc_dirichlet else sum(i * val for i, val in enumerate(b))

    cases = [
        (True, F("2.28675"), [-44266085473429042, 986960440108935861, -44266177930289371, 986960347651941518]),
        (False, F("2.87066"), [-245307431239793245, 246740110027233965, -245307810859376356, 246739730396493945]),
    ]
    for bc_dirichlet, gamma, J in cases:
        for i, j in enumerate(J):
            for e in (0, 1):
                lam = F(j + e, 10**17)
                a = F(i // 2, 100)
                u, v, w, t = [trace_rat(x, lam, bc_dirichlet, p, 1 - p) for x in (a, -a) for p in (1, 0)]
                val = (u * t + w * v - gamma * v * t) * ((-1) ** (i + e))
                assert val > F(1, 10**19)
        # Index isolation: verify third zero-tilt mode lies strictly above pi^2 (D) or pi^2/4 (N) + 0.1
        g_mp = mp.mpf(str(gamma))
        if bc_dirichlet:
            k3 = mp.pi + mp.mpf("0.1")
            assert k3 * mp.cos(k3) - (g_mp / 2) * mp.sin(k3) < 0  # already past k=pi, 3rd root > (pi+0.1)^2
        else:
            k3 = mp.pi / 2 + mp.mpf("0.1")
            assert k3 * mp.sin(k3) + (g_mp / 2) * mp.cos(k3) > 0  # 3rd root > (pi/2+0.1)^2
        upper = J[3] - J[2] - J[1] + J[0] + 2
        assert upper < 0
        bc_name = "Dirichlet" if bc_dirichlet else "Neumann"
        print(
            f"  {bc_name:9s} a=0.01, gamma={float(gamma)}: g(a,-gamma)-g(0,-gamma) <= {upper}/10^17 < 0 "
            f"(det_err<8.9e-55<1e-52) VERIFIED"
        )

    # Local curvature threshold estimates gamma_c where lim_{a->0} (g(a,-gamma)-g(0,-gamma))/a^2 = 0
    def curv_proxy(gamma_val, bc_dirichlet):
        a_eps = mp.mpf("1e-8")
        l1_a, l2_a = exact_eigs_mp(a_eps, -gamma_val, bc_dirichlet, deg=95)
        l1_0, l2_0 = exact_eigs_mp(mp.mpf(0), -gamma_val, bc_dirichlet, deg=95)
        return ((l2_a - l1_a) - (l2_0 - l1_0)) / (a_eps * a_eps)

    gamma_D_curv = mp.findroot(lambda g: curv_proxy(g, True), (mp.mpf("2.286"), mp.mpf("2.287")), solver="anderson")
    gamma_N_curv = mp.findroot(lambda g: curv_proxy(g, False), (mp.mpf("2.870"), mp.mpf("2.871")), solver="anderson")
    print(f"  Curvature thresholds (a=1e-8): gamma_D ≈ {mp.nstr(gamma_D_curv, 12)}, gamma_N ≈ {mp.nstr(gamma_N_curv, 12)}")


if __name__ == "__main__":
    verify_step1_and_step2()
    verify_step3_convex_potentials()
    verify_attractive_counterexample()
    print("\nALL PASS")
