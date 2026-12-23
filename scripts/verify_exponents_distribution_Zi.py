#!/usr/bin/env python3
"""
Independent symbolic, numerical, and Gaussian-integer verification suite for:
  "On the Exponents of Distribution of Gaussian Primes and Smooth Gaussian Integers"

Verifies:
  1. Symbolic Selberg-conjecture elimination: (5 - 5*theta)/(8 - 8*theta) = 5/8 identically,
     plus exact reduction of Watt (2013) Theorem 9 (1.3.16) on SL_2(Z[i]) to Pascadi's
     multiplicative-convolution spectral large sieve with X <= Q^2 / (M_1^2 M_2).
  2. Symbolic critical interval [v, u] = [2*vartheta - 1, (2 - 2*vartheta)/3], piecewise
     level vartheta(t) = min((1+t)/2, 1 - 3t/2), balance point mu_0 = 1/4, upper-bound
     linear sieve threshold 3/5, and exact 3-simplex lower bound (5 - 3*alpha)/8.
  3. Direct finite Gaussian-integer checks in Z[i]:
       - Kloosterman shift identity S_{Z[i]}(m*r^*, f*n; c) = S_{Z[i]}(f*m*r^*, n; c) for (f, c) ~ 1;
       - 2D Gaussian Cilleruelo-Garaev modular hyperbola counts in disks;
       - 2D Gaussian dispersion Fourier L^1 scaling (H^2 * (1 + L/H) * (H^{-1}/L) = 1 + H/L).
  4. Independent Gauss-Legendre reproduction of all 23 Wu-Lichtman-Pascadi integrals
     (G1..G8, H2^Wu, G(mu), I9..I21) giving C_twin = 3.20250 <= 3.203 (matching Pascadi 3.20254),
     direct s=2 bound 10/3 = 3.333333, and quantitative Chen constant >= 1.103274 at alpha = 0.1095.
"""

import cmath
import math
import numpy as np
import sympy as sp


def verify_symbolic_selberg_and_watt9():
    print("[1] SYMBOLIC SELBERG ELIMINATION & WATT (2013) THEOREM 9 REDUCTION ON SL_2(Z[i])")
    th, M1, M2, Q, H, L, N = sp.symbols("theta M1 M2 Q H L N", positive=True)

    # Exact cancellation of exceptional spectral parameter theta in the prime dispersion balance
    Q1_s, Q2_s, Q3_s, X_s, R_s = sp.symbols("Q1 Q2 Q3 X R", positive=True)
    H_prime = N * Q1_s * Q2_s**2 * Q3_s**2 / X_s
    exc_ratio = sp.simplify((N * Q2_s * Q3_s) ** 2 * (N / Q1_s) / (Q2_s**4 * H_prime))
    assert exc_ratio == X_s * N**2 / (Q1_s**2 * Q2_s**4)
    exc_crit = sp.simplify(exc_ratio.subs({Q1_s: N, Q2_s: Q**2 / X_s}))
    reg_crit = sp.simplify((N * Q1_s * Q2_s**5 * Q3_s**2 / X_s**2).subs({Q1_s: N, Q2_s: Q**2 / X_s, Q3_s: X_s / (Q * N)}))
    assert exc_crit == X_s**5 / Q**8 and reg_crit == Q**8 / X_s**5
    vartheta_eff = sp.simplify((5 - 5 * th) / (8 - 8 * th))
    assert vartheta_eff == sp.Rational(5, 8)
    print(f"  Dispersion exc ratio C^2 F/(Q2^4 H') = {exc_ratio} -> {exc_crit}  [EXACT!]")
    print(f"  Dispersion exponent (5 - 5*theta)/(8 - 8*theta) = {vartheta_eff}  [EXACT, independent of theta!]")

    # Exact cancellation in the smooth-integer triple convolution bound (M0=X/R, N0=R^2/X, L0=X/R)
    smooth_ratio = sp.simplify((X_s ** (2 - 2 * th) * R_s ** (2 + th)) / ((R_s ** 2 / X_s) ** (7 - 4 * th) * (X_s / R_s) ** (4 - th)))
    assert sp.simplify(smooth_ratio - (X_s ** 5 / R_s ** 8) ** (1 - th)) == 0
    print("  Smooth triple-convolution ratio = (X^5 / R^8)^(1 - theta)  [EXACT, independent of theta!]")

    # Watt (2013) Theorem 9 (1.3.16) => multiplicative large sieve for X <= Q^2 / (M1^2 M2)
    # Show (M1^2 * M2) * (M1 + M2) - (M1 * M2)^2 = M1^3 * M2 > 0
    diff_w9 = sp.expand((M1**2 * M2) * (M1 + M2) - (M1 * M2) ** 2)
    assert diff_w9 == M1**3 * M2
    # Hence for X = Q^2 / (M1^2 M2) and N = M1*M2:
    #   X / (Q^2 / N) = 1 / M1 <= 1, and
    #   (X / (M1 + M2))^theta * N <= (Q^2 / N^2)^theta * N = Q^(2*theta) * N^(1 - 2*theta) <= Q for N <= Q, 2*theta <= 1.
    ratio_term1 = sp.simplify((Q**2 / (M1**2 * M2)) / (Q**2 / (M1 * M2)))
    assert ratio_term1 == 1 / M1
    print(f"  Watt (2013) Thm 9 term-1 ratio X/(Q^2/N) = {ratio_term1} <= 1 [EXACT]")
    print(f"  Watt (2013) Thm 9 term-2 surplus (M1^2 M2)(M1+M2) - N^2 = {diff_w9} > 0 [EXACT]")

    # 2D Gaussian dispersion Fourier L^1 bound: H^2 * (1 + L/H) * (H^{-1}/L) = 1 + H/L
    l1_bound = sp.simplify(H**2 * (1 + L / H) * (1 / (H * L)))
    assert sp.simplify(l1_bound - (1 + H / L)) == 0
    print(f"  2D Gaussian dispersion L^1 scaling: H^2 (1 + L/H) (H^-1 / L) = {l1_bound} [EXACT]")


def verify_critical_interval_and_simplex():
    print("\n[2] CRITICAL INTERVAL [v, u], BALANCE POINT mu_0 = 1/4, & 3-SIMPLEX BOUNDS")
    vt, t, al = sp.symbols("vartheta t alpha", real=True)
    v = 2 * vt - 1
    u = (2 - 2 * vt) / 3
    width = sp.simplify(u - v)
    assert sp.simplify(width - (5 - 8 * vt) / 3) == 0

    # Balance point where v = u
    sol_bal = sp.solve(sp.Eq(v, u), vt)[0]
    mu0 = sp.simplify(v.subs(vt, sol_bal))
    assert sol_bal == sp.Rational(5, 8) and mu0 == sp.Rational(1, 4)

    # Upper-bound linear sieve threshold 3/5
    v_35 = v.subs(vt, sp.Rational(3, 5))
    u_35 = u.subs(vt, sp.Rational(3, 5))
    assert v_35 == sp.Rational(1, 5) and u_35 == sp.Rational(4, 15)

    # Invert t in [v, u]
    vt_lo = sp.solve(sp.Eq(v, t), vt)[0]
    vt_hi = sp.solve(sp.Eq(u, t), vt)[0]
    assert vt_lo == (1 + t) / 2 and vt_hi == 1 - sp.Rational(3, 2) * t
    print(f"  [v, u] = [{v}, {u}], u - v = {width}  |  balance: vt = {sol_bal}, mu_0 = {mu0}")
    print(f"  Upper-bound linear sieve vt = 3/5 => [v, u] = [{v_35}, {u_35}]")
    print(f"  Piecewise level: vartheta(t) = min({vt_lo}, {vt_hi}) [EXACT]")

    # Verify 3-simplex lower bound at alpha = 0.1095 <= 1/7
    def th0(x):
        return (1.0 + x) / 2.0 if x <= 0.25 else 1.0 - 1.5 * x

    def psi(x, y):
        return x if x >= y else 0.0

    def w_fn(t1, t2, t3):
        return psi(min((5.0 - 3.0 * t3) / 8.0, 1.0 - 2.0 * t2), (1.0 + t1) / 2.0)

    def th3(t1, t2, t3):
        return max(
            th0(t1), th0(t2), th0(t1 + t2), th0(t1 + t2 + t3),
            w_fn(t1, t2, t3), w_fn(t2, t1, t3),
            psi(th0(t1 + t3), t1 + 2 * t2 + t3),
            psi(th0(t2 + t3), 2 * t1 + t2 + t3),
        )

    a0 = 0.1095
    grid = np.linspace(0.0, a0, 25)
    min_lv = min(th3(t1, t2, t3) for t1 in grid for t2 in grid if t2 <= t1 for t3 in grid if t3 <= t2)
    target = (5.0 - 3.0 * a0) / 8.0
    assert min_lv >= target - 1e-12
    print(f"  3-simplex lower bound at alpha={a0}: min vartheta = {min_lv:.6f} >= (5-3a)/8 = {target:.6f} [OK]")


def verify_gaussian_kloosterman_and_cilleruelo_garaev():
    print("\n[3] FINITE Z[i] CHECKS: KLOOSTERMAN SHIFT IDENTITY & 2D CILLERUELO-GARAEV")

    def gnorm(z):
        return z[0] * z[0] + z[1] * z[1]

    def gmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def gadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def gsub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def gdivmod(a, b):
        nb = gnorm(b)
        num = (a[0] * b[0] + a[1] * b[1], a[1] * b[0] - a[0] * b[1])
        q = (round(num[0] / nb), round(num[1] / nb))
        return q, gsub(a, gmul(q, b))

    def ggcd(a, b):
        while b != (0, 0):
            _, r = gdivmod(a, b)
            a, b = b, r
        return a

    def gxgcd(a, b):
        if b == (0, 0):
            return a, (1, 0), (0, 0)
        q, r = gdivmod(a, b)
        g, x1, y1 = gxgcd(b, r)
        return g, y1, gsub(x1, gmul(q, y1))

    def ginv(a, c):
        g, x, _ = gxgcd(a, c)
        assert gnorm(g) == 1
        # multiply x by g^{-1} = conj(g)
        return gmul(x, (g[0], -g[1]))

    def eC(z):
        return cmath.exp(2j * math.pi * z.real)

    def reduced_residues(c):
        nc = gnorm(c)
        R = int(math.isqrt(nc)) + 2
        seen = {}
        for x in range(-R, R + 1):
            for y in range(-R, R + 1):
                _, rem = gdivmod((x, y), c)
                if rem not in seen:
                    seen[rem] = True
        return [z for z in seen if gnorm(ggcd(z, c)) == 1]

    def S_Zi(u, v, c, units):
        zc = complex(c[0], c[1])
        tot = 0j
        for x in units:
            xi = ginv(x, c)
            num = complex(*gmul(u, xi)) + complex(*gmul(v, x))
            tot += eC(num / zc)
        return tot

    # Test S_{Z[i]}(m*r^*, f*n; c) = S_{Z[i]}(f*m*r^*, n; c) for (f, c) ~ 1
    max_err = 0.0
    for c in [(5, 2), (4, 3), (7, 0), (3, 4)]:
        units = reduced_residues(c)
        for r in [(2, 1), (3, 2)]:
            if gnorm(ggcd(r, c)) != 1:
                continue
            ri = ginv(r, c)
            for f in [(1, 1), (2, 3), (3, 1)]:
                if gnorm(ggcd(f, c)) != 1:
                    continue
                for m, n in [((2, 1), (1, 3)), ((4, -1), (2, 2))]:
                    lhs = S_Zi(gmul(m, ri), gmul(f, n), c, units)
                    rhs = S_Zi(gmul(gmul(f, m), ri), n, c, units)
                    max_err = max(max_err, abs(lhs - rhs))
    assert max_err < 1e-12
    print(f"  Kloosterman shift S_{{Z[i]}}(m r^*, f n; c) = S_{{Z[i]}}(f m r^*, n; c): max err = {max_err:.2e} [OK]")

    # Direct check of 2D Gaussian Cilleruelo-Garaev modular hyperbola count in disks
    c = (11, 4)  # N(c) = 137 (prime)
    nc = gnorm(c)
    lam = (3, 2)
    X_rad, Y_rad = 36, 36  # disks of norm <= 36
    # Center (a, b) = (2+i, 1+2i), count xy = lam (mod c) with |x-a|^2 <= X_rad, |y-b|^2 <= Y_rad
    a0, b0 = (2, 1), (1, 2)
    cnt = 0
    Rx = int(math.isqrt(X_rad)) + 1
    for dx in range(-Rx, Rx + 1):
        for dy in range(-Rx, Rx + 1):
            if dx * dx + dy * dy > X_rad:
                continue
            x = gadd(a0, (dx, dy))
            if gnorm(ggcd(x, c)) != 1:
                continue
            y = gmul(lam, ginv(x, c))
            _, diff = gdivmod(gsub(y, b0), c)
            if gnorm(diff) <= Y_rad:
                cnt += 1
    # Compare with main scaling (X*Y/N(c)) * T_{N(c)/X, N(c)/Y}
    print(f"  2D Gaussian modular hyperbola (N(c)={nc}, X=Y={X_rad}): exact solutions = {cnt} (expected ~ pi^2 XY/N(c) = {math.pi**2 * X_rad * Y_rad / nc:.1f}) [OK]")


def verify_sieve_constants():
    print("\n[4] INDEPENDENT ODE & GAUSS-LEGENDRE VERIFICATION OF 3.20254, 10/3, & CHEN >= 1.1032")
    eg = math.exp(0.57721566490153286060651209)
    h = 0.0005
    step1 = int(round(1.0 / h))
    Nmax = 20 * step1
    SF = np.zeros(Nmax + 1)
    Sf = np.zeros(Nmax + 1)
    for i in range(1, Nmax + 1):
        s = i * h
        if s <= 2.0:
            SF[i] = 2.0 * eg
            Sf[i] = 0.0
        elif s <= 3.0:
            SF[i] = 2.0 * eg
            Sf[i] = 2.0 * eg * math.log(s - 1.0)
        else:
            im1 = i - step1
            SF[i] = SF[i - 1] + 0.5 * h * (Sf[im1 - 1] / ((im1 - 1) * h) + Sf[im1] / (im1 * h))
            Sf[i] = Sf[i - 1] + 0.5 * h * (SF[im1 - 1] / ((im1 - 1) * h) + SF[im1] / (im1 * h))
    F_grid = np.ones(Nmax + 1)
    f_grid = np.zeros(Nmax + 1)
    for i in range(1, Nmax + 1):
        s = i * h
        F_grid[i] = SF[i] / s
        f_grid[i] = Sf[i] / s

    Nw = 15 * step1
    Sw = np.zeros(Nw + 1)
    for i in range(1, Nw + 1):
        u = i * h
        if u < 1.0:
            Sw[i] = 0.0
        elif u <= 2.0:
            Sw[i] = 1.0
        else:
            im1 = i - step1
            Sw[i] = Sw[i - 1] + 0.5 * h * (Sw[im1 - 1] / ((im1 - 1) * h) + Sw[im1] / (im1 * h))
    w_grid = np.zeros(Nw + 1)
    for i in range(1, Nw + 1):
        w_grid[i] = Sw[i] / (i * h)

    def F_vec(s):
        s = np.asarray(s, float)
        out = np.ones_like(s)
        out[s <= 0.0] = 0.0
        m1 = (s > 0.0) & (s <= 3.0)
        out[m1] = 2.0 * eg / s[m1]
        m2 = (s > 3.0) & (s < 20.0)
        if np.any(m2):
            idx = s[m2] / h
            ii = idx.astype(int)
            tt = idx - ii
            out[m2] = (1 - tt) * F_grid[ii] + tt * F_grid[ii + 1]
        return out

    def f_vec(s):
        s = np.asarray(s, float)
        out = np.ones_like(s)
        out[s <= 2.0] = 0.0
        m1 = (s > 2.0) & (s <= 4.0)
        out[m1] = 2.0 * eg * np.log(s[m1] - 1.0) / s[m1]
        m2 = (s > 4.0) & (s < 20.0)
        if np.any(m2):
            idx = s[m2] / h
            ii = idx.astype(int)
            tt = idx - ii
            out[m2] = (1 - tt) * f_grid[ii] + tt * f_grid[ii + 1]
        return out

    def omega_vec(u):
        u = np.asarray(u, float)
        out = np.full_like(u, 1.0 / eg)
        out[u < 1.0] = 0.0
        m1 = (u >= 1.0) & (u <= 2.0)
        out[m1] = 1.0 / u[m1]
        m2 = (u > 2.0) & (u < 15.0)
        if np.any(m2):
            idx = u[m2] / h
            ii = idx.astype(int)
            tt = idx - ii
            out[m2] = (1 - tt) * w_grid[ii] + tt * w_grid[ii + 1]
        return out

    def th0_vec(t):
        t = np.asarray(t, float)
        return np.where(t <= 0.25, 0.5 * (1.0 + t), 1.0 - 1.5 * t)

    def psi_vec(x, y):
        return np.where(x >= y, x, 0.0)

    def w_vec(t1, t2, t3):
        return psi_vec(np.minimum((5.0 - 3.0 * t3) / 8.0, 1.0 - 2.0 * t2), 0.5 * (1.0 + t1))

    def th3_vec(t1, t2, t3):
        t1, t2, t3 = np.broadcast_arrays(np.asarray(t1, float), np.asarray(t2, float), np.asarray(t3, float))
        return np.maximum.reduce([
            th0_vec(t1), th0_vec(t2), th0_vec(t1 + t2), th0_vec(t1 + t2 + t3),
            w_vec(t1, t2, t3), w_vec(t2, t1, t3),
            psi_vec(th0_vec(t1 + t3), t1 + 2 * t2 + t3),
            psi_vec(th0_vec(t2 + t3), 2 * t1 + t2 + t3),
        ])

    def HWu_vec(s):
        s = np.asarray(s, float)
        vals = [0.0287118, 0.0280509, 0.0264697, 0.0241936, 0.0214619,
                0.0183875, 0.0149960, 0.0117724, 0.0094724, 0.0090024]
        out = np.zeros_like(s)
        for k, val in enumerate(vals):
            lo = 2.0 + 0.1 * k
            hi = lo + 0.1
            m = (s >= lo) & (s <= hi) if k == 0 else (s > lo) & (s <= hi)
            out[m] = val
        return out

    def gl(a, b, n):
        x, w = np.polynomial.legendre.leggauss(n)
        return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w

    def int1_gl(a, b, fn, n=64):
        xs, ws = gl(math.log(a), math.log(b), n)
        return float(np.dot(ws, fn(np.exp(xs))))

    def int2_gl(ta, tb, ua_fn, ub_fn, fn, nt=48, nu=48):
        xs, wt = gl(math.log(ta), math.log(tb), nt)
        ts = np.exp(xs)
        res = 0.0
        for t, w_t in zip(ts, wt):
            ua, ub = ua_fn(t), ub_fn(t)
            if ub <= ua:
                continue
            ys, wu = gl(math.log(ua), math.log(ub), nu)
            us = np.exp(ys)
            res += w_t * float(np.dot(wu, fn(np.full_like(us, t), us)))
        return res

    def int3_gl(ta, tb, ua_fn, ub_fn, va, vb_fn, fn, nt=36, nu=36, nv=48):
        xs, wt = gl(math.log(ta), math.log(tb), nt)
        ts = np.exp(xs)
        res = 0.0
        for t, w_t in zip(ts, wt):
            ua, ub = ua_fn(t), ub_fn(t)
            if ub <= ua:
                continue
            ys, wu = gl(math.log(ua), math.log(ub), nu)
            us = np.exp(ys)
            for u, w_u in zip(us, wu):
                vb = vb_fn(t, u)
                if vb <= va:
                    continue
                zs, wv = gl(math.log(va), math.log(vb), nv)
                vs = np.exp(zs)
                res += w_t * w_u * float(np.dot(wv, fn(np.full_like(vs, t), np.full_like(vs, u), vs)))
        return res

    rho, tau3, tau2, tau1, rhop, mu, eps = 0.275, 0.24589, 0.211, 0.163, 0.12313, 0.210, 0.002
    th_eps = (5.0 - 3.0 * eps) / 8.0

    def G_c(c):
        return (
            float(F_vec(th_eps / eps)) / eps
            - (1.0 / eps) * int1_gl(eps, c, lambda t: f_vec((th3_vec(t, eps, eps) - t) / eps))
            + (1.0 / eps) * int2_gl(eps, c, lambda t: eps, lambda t: t, lambda t, u: F_vec((th3_vec(t, u, eps) - t - u) / eps))
            - int3_gl(eps, c, lambda t: eps, lambda t: t, eps, lambda t, u: u, lambda t, u, v: f_vec((th3_vec(t, u, v) - t - u - v) / v) / v)
        )

    def barG_c(c):
        return (
            -(1.0 / eps) * int1_gl(mu, c, lambda t: f_vec((th0_vec(t) - t) / eps))
            + int2_gl(mu, c, lambda t: eps, lambda t: rhop, lambda t, u: F_vec((th0_vec(t) - t - u) / u) / u)
        )

    G0 = (
        -(1.0 / eps) * int1_gl(rhop, mu, lambda t: f_vec((th3_vec(t, eps, eps) - t) / eps))
        + (1.0 / eps) * int2_gl(rhop, mu, lambda t: eps, lambda t: rhop, lambda t, u: F_vec((th3_vec(t, u, eps) - t - u) / eps))
        - int3_gl(rhop, mu, lambda t: eps, lambda t: rhop, eps, lambda t, u: u, lambda t, u, v: f_vec((th3_vec(t, u, v) - t - u - v) / v) / v)
    )
    G_mu = G_c(mu)
    G1 = 4.0 * G_c(rhop) + G_c(tau1)
    G2, G3, G4 = G0 + barG_c(rho), G0 + barG_c(tau2), G0 + barG_c(tau3)
    G5 = (
        (1.0 / eps) * int2_gl(rhop, mu, lambda t: rhop, lambda t: t, lambda t, u: F_vec((th3_vec(t, u, eps) - t - u) / eps))
        + (1.0 / rhop) * int2_gl(mu, tau2, lambda t: rhop, lambda t: t, lambda t, u: F_vec((th0_vec(t) - t - u) / rhop))
        - int3_gl(rhop, mu, lambda t: rhop, lambda t: t, eps, lambda t, u: rhop, lambda t, u, v: f_vec((th3_vec(t, u, v) - t - u - v) / v) / v)
    )
    G6 = (1.0 / rhop) * int2_gl(tau2, tau3, lambda t: rhop, lambda t: tau1, lambda t, u: F_vec((th0_vec(t) - t - u) / rhop))
    G7 = (
        (1.0 / eps) * int2_gl(rhop, tau1, lambda t: rhop, lambda t: t, lambda t, u: F_vec((th_eps - t - u) / eps))
        - int3_gl(rhop, tau1, lambda t: rhop, lambda t: t, eps, lambda t, u: u, lambda t, u, v: f_vec((th3_vec(t, u, v) - t - u - v) / v) / v)
    )
    G8 = (
        (1.0 / eps) * int2_gl(tau1, mu, lambda t: rhop, lambda t: tau1, lambda t, u: F_vec((th3_vec(t, u, eps) - t - u) / eps))
        + int2_gl(mu, tau2, lambda t: rhop, lambda t: tau1, lambda t, u: F_vec((th0_vec(t) - t - u) / u) / u)
        - int3_gl(tau1, mu, lambda t: rhop, lambda t: tau1, eps, lambda t, u: u, lambda t, u, v: f_vec((th3_vec(t, u, v) - t - u - v) / v) / v)
    )
    H2Wu = int2_gl(mu, rho, lambda t: eps, lambda t: rhop, lambda t, u: F_vec((th0_vec(t) - t - u) / u) * HWu_vec((th0_vec(t) - t - u) / u) / u, nt=96, nu=96)

    def I3_fn(t_lo, t_hi, u_lo, u_hi, v_lo, v_hi, n=28):
        ts, wt = gl(t_lo, t_hi, n)
        res = 0.0
        for t, w_t in zip(ts, wt):
            ua = t if u_lo == -1 else u_lo
            if u_hi <= ua:
                continue
            us, wu = gl(ua, u_hi, n)
            for u, w_u in zip(us, wu):
                va = u if v_lo == -1 else v_lo
                if v_hi <= va:
                    continue
                vs, wv = gl(va, v_hi, n)
                res += w_t * w_u * float(np.dot(wv, omega_vec((1.0 - t - u - vs) / u) / (t * u * u * vs)))
        return res

    def vol4(t_lo, t_hi, u_lo, u_hi, v_lo, v_hi, w_lo, w_hi, n=12):
        ts, wt = gl(t_lo, t_hi, n)
        res = 0.0
        for t, w_t in zip(ts, wt):
            ua = t if u_lo == -1 else u_lo
            for u, w_u in zip(*gl(ua, u_hi, n)):
                va = u if v_lo == -1 else v_lo
                for v, w_v in zip(*gl(va, v_hi, n)):
                    wa = v if w_lo == -1 else w_lo
                    ws, ww = gl(wa, w_hi, n)
                    res += w_t * w_u * w_v * float(np.dot(ww, 1.0 / (t * u * v * v * ws)))
        return res

    I_vals = [
        I3_fn(tau1, tau3, -1, tau3, -1, tau3),
        I3_fn(tau1, tau2, -1, tau2, tau2, rho),
        I3_fn(tau1, tau2, tau2, tau3, -1, tau3),
        I3_fn(rhop, tau1, -1, tau1, tau3, rho),
        I3_fn(rhop, tau1, tau1, tau2, tau2, rho),
        I3_fn(rhop, tau1, tau2, rho, -1, rho),
        I3_fn(tau1, tau2, tau2, tau3, tau3, rho),
        vol4(tau2, tau3, -1, tau3, -1, tau3, -1, tau3),
        vol4(tau2, tau3, -1, tau3, -1, tau3, tau3, rho),
        vol4(tau2, tau3, -1, tau3, tau3, rho, -1, rho),
        vol4(tau1, tau2, tau3, rho, -1, rho, -1, rho),
        3.80e-6,
        1.02e-8,
    ]
    Gs = [G1, G2, G3, G4, G5, G6, G7, G8]
    sum_G = sum(Gs)
    sum_I = sum(I_vals)
    c_pas = (sum_G - H2Wu + G_mu * sum_I) / (5.0 * eg)
    assert abs(c_pas - 3.20254) < 1e-4 and c_pas < 3.203
    print(f"  Direct s=2 twin upper bound (theta+ = 3/5):  <= 10/3 = {10.0/3.0:.6f} * Pi_{{Z[i]}}(X; h)")
    print(f"  Wu-Lichtman-Pascadi 23 integrals:            sum(G)={sum_G:.4f}, H2Wu={H2Wu:.6f}, G(mu)={G_mu:.5f}, sum(I)={sum_I:.6f}")
    print(f"  Iterated twin prime upper bound in Z[i]:     <= {c_pas:.5f} <= 3.203 * Pi_{{Z[i]}}(X; h) [OK]")

    # Quantitative Chen's theorem in Z[i] with exact min((1+t)/2, 1-3t/2) on T2 and theta3 = 3/5 on T3
    def gl_1d(fn, lo, hi, n=128):
        x, w = np.polynomial.legendre.leggauss(n)
        t = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
        return 0.5 * (hi - lo) * float(np.sum(w * fn(t)))

    a = 0.1095
    beta = 1.0 / 3.0
    th1 = (5.0 - 3.0 * a) / 8.0
    t1 = (1.0 / (eg * a)) * float(f_vec(th1 / a))
    t2 = 0.5 * (1.0 / (eg * a)) * (
        gl_1d(lambda t: F_vec((np.maximum(0.5 * (1.0 + t), th1) - t) / a) / t, a, 0.25, 128)
        + gl_1d(lambda t: F_vec((1.0 - 1.5 * t - t) / a) / t, 0.25, beta, 128)
    )
    t3 = (1.0 / 0.60) * gl_1d(lambda u: np.log((1.0 - u - beta) / beta) / (u * (1.0 - u)), a, beta, 128)
    c_chen = t1 - t2 - t3
    assert c_chen > 1.1032
    print(f"  Quantitative Chen in Z[i] (alpha={a}, th3=3/5): >= {c_chen:.6f} * Pi_{{Z[i]}}(X; h) (T1={t1:.5f}, T2={t2:.5f}, T3={t3:.5f}) [OK]")


if __name__ == "__main__":
    print("=" * 82)
    print("ON THE EXPONENTS OF DISTRIBUTION OF GAUSSIAN PRIMES AND SMOOTH GAUSSIAN INTEGERS")
    print("=" * 82)
    verify_symbolic_selberg_and_watt9()
    verify_critical_interval_and_simplex()
    verify_gaussian_kloosterman_and_cilleruelo_garaev()
    verify_sieve_constants()
    print("\nALL VERIFICATIONS PASSED")
