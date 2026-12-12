# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Direct computation of the Theorem 6 example (unit slab, horizontal period 2*pi).

Part A  validates the clamped Green function (clamped.py): jump conditions of the
        free-space kernel (sympy), clamped traces and symmetry (numerically).
Part B  checks, by Green-function quadrature, that the response to the layer
        forcing D(lam*y) cos(lam*x) is lam^-2 B(lam*z) cos(lam*x), both in the unit
        slab and in the half-space (the response is compactly supported).
Part C  computes, for J = 1..JMAX, with delta = 5^-J / 4, the normalised flux
            F_J = <theta S theta>_h(delta) / (alpha^2 delta^2)
        for theta = alpha (theta_f + h), h = rho(y/delta) tanh g(x),
        g = sum_{j<=J} cos(5^j x).  At z = delta the layers theta_f vanish, so
            F_J = [ <tanh g . S theta_f>(delta) + <tanh g . S h>(delta) ] / delta^2.
        The self term uses the exact clamped Green function mode by mode
        (slab of height 1 and, for comparison, the half-space).  It also prints
        the probe ratio ||S h(delta)||_{L^2} / delta^2 (bounded by (18)) and the
        Chanillo-Malchiodi Proposition 3.2 quantity at height one after dilation,
        -2 <g tanh g> (times alpha^2), which needs no Green function.
Run: python check_flux.py [JMAX]   (JMAX = 7 takes about a minute, < 1 GB)
"""
import sys

import numpy as np
import sympy as sp

import profile_num as pn
from clamped import g, gp, green, green_coeffs


def part_a():
    m, x = sp.symbols('m x', positive=True)
    gr = (1 + m * x) * sp.exp(-m * x) / (4 * m**3)      # x > 0 branch
    gl = (1 - m * x) * sp.exp(m * x) / (4 * m**3)       # x < 0 branch (|x| = -x)
    op = lambda e: sp.diff(e, x, 4) - 2 * m**2 * sp.diff(e, x, 2) + m**4 * e
    assert sp.simplify(op(gr)) == 0 and sp.simplify(op(gl)) == 0
    for k in range(3):
        assert sp.simplify((sp.diff(gr, x, k) - sp.diff(gl, x, k)).subs(x, 0)) == 0
    jump3 = sp.simplify((sp.diff(gr, x, 3) - sp.diff(gl, x, 3)).subs(x, 0))
    assert jump3 == 1, jump3
    print("A: free-space kernel solves (m^2-d^2)^2 g = delta (C^2, jump of g''' = 1): OK")
    rng = np.random.default_rng(1)
    worst = 0.0
    for Hs in (1.0, 0.3, None):
        for _ in range(20):
            mm = rng.uniform(0.5, 300.0, size=1)
            top = 1.0 if Hs is None else Hs
            s, z = rng.uniform(0.01, 0.99, size=2) * top
            c = green_coeffs(mm, s, Hs)
            # traces: G(0) = 0 and G = O(z^2) at the lower plate (G(2e)/G(e) -> 4)
            e = 1e-4 * min(top, 1.0 / mm[0])
            v0 = green(mm, [0.0], s, Hs, c)[0, 0]
            q = green(mm, [2 * e], s, Hs, c)[0, 0] / green(mm, [e], s, Hs, c)[0, 0]
            scale = g(mm[0], 0.0)
            worst = max(worst, abs(v0) / scale, abs(q - 4.0) * 1e-3)
            if Hs is not None:
                vH = green(mm, [Hs], s, Hs, c)[0, 0]
                qH = green(mm, [Hs - 2 * e], s, Hs, c)[0, 0] / green(mm, [Hs - e], s, Hs, c)[0, 0]
                worst = max(worst, abs(vH) / scale, abs(qH - 4.0) * 1e-3)
            # symmetry
            a = green(mm, [z], s, Hs)[0, 0]
            b = green(mm, [s], z, Hs)[0, 0]
            worst = max(worst, abs(a - b) / scale)
    print("A: clamped traces and symmetry, worst relative residual %.1e" % worst)
    assert worst < 1e-6


def gauss_legendre(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def part_b():
    worst = 0.0
    for lam in (5.0, 25.0, 125.0):
        ys, ws = gauss_legendre(1.0 / lam, 2.0 / lam, 400)
        zs = np.array([0.1, 0.5, 0.9, 1.3, 1.7, 2.5, 4.0]) / lam
        exact = pn.B(lam * zs) / lam**2
        for Hs in (1.0, None):
            W = np.zeros_like(zs)
            for y, w in zip(ys, ws):
                W += w * green(np.array([lam]), zs, y, Hs)[0] * lam**2 * pn.D(np.array([lam * y]))[0]
            err = np.max(np.abs(W - exact)) / np.max(np.abs(exact))
            worst = max(worst, err)
    print("B: response to D(lam y) equals lam^-2 B(lam z) (slab and half-space), worst rel. error %.1e" % worst)
    assert worst < 1e-6


def self_term(cm2, freqs, delta, Hs, n_gl=96, chunk=20000):
    """sum_m |c_m|^2-weighted V_m(delta) and sum |c_m|^2 V_m(delta)^2 (probe norm^2)."""
    y1, w1 = gauss_legendre(delta / 4, delta, n_gl)
    y2, w2 = gauss_legendre(delta, 1.5 * delta, n_gl)
    ys = np.concatenate([y1, y2])
    wr = np.concatenate([w1, w2]) * pn.rho(ys / delta)
    tot, tot2 = 0.0, 0.0
    for i in range(0, freqs.size, chunk):
        m = freqs[i:i + chunk]
        Gm = green(m, ys, delta, Hs)          # G_m(y, delta) = G_m(delta, y)
        V = (Gm * wr[None, :]).sum(axis=1) * m**2
        tot += np.sum(cm2[i:i + chunk] * V)
        tot2 += np.sum(cm2[i:i + chunk] * V**2)
    return tot, tot2


def part_c(jmax):
    print("C:  J   delta        <g tanh g>  sqrt(J/6)   cross/d^2   self/d^2   F_J(slab)  F_J(half)  probe   CM-3.2/alpha^2")
    rows = []
    for J in range(1, jmax + 1):
        delta = 0.25 * 5.0**(-J)
        lam = 5.0**np.arange(1, J + 1)
        nfft = 1 << int(np.ceil(np.log2(64 * 5**J)))
        x = 2 * np.pi * np.arange(nfft) / nfft
        gx = np.zeros(nfft)
        for l in lam:
            gx += np.cos(l * x)
        th = np.tanh(gx)
        mean_th = th.mean()
        c = np.fft.rfft(th) / nfft          # th = sum_m c_m e^{imx} + c.c.
        g_tanh = np.mean(gx * th)
        # moments (part of the proof of Theorem 6)
        g2, g4, gabs = np.mean(gx**2), np.mean(gx**4), np.mean(np.abs(gx))
        assert abs(g2 - J / 2) < 1e-9 * J and abs(g4 - (3 * J / 8 + 3 * J * (J - 1) / 4)) < 1e-8 * J**2
        assert gabs >= np.sqrt(J / 6) - 1e-12 and abs(mean_th) < 1e-12
        # cross term: <tanh g * sum_j lam_j^-2 B(lam_j delta) cos(lam_j x)>
        idx = lam.astype(np.int64)
        cross = np.sum(pn.B(lam * delta) / lam**2 * c[idx].real) * pn.rho(np.array([1.0]))[0]
        # self term: modes m >= 1 with weight 2|c_m|^2 (both signs of m)
        cm2 = 2 * np.abs(c[1:])**2
        freqs = np.arange(1, c.size, dtype=float)
        keep = cm2 > 1e-30
        s_slab, p2 = self_term(cm2[keep], freqs[keep], delta, 1.0)
        s_half, _ = self_term(cm2[keep], freqs[keep], delta, None)
        F_slab = (cross + s_slab) / delta**2
        F_half = (cross + s_half) / delta**2
        probe = np.sqrt(p2) / delta**2
        rows.append((J, F_slab, np.sqrt(J / 6)))
        print("   %2d  %.3e  %9.5f  %9.5f  %10.5f  %9.5f  %9.5f  %9.5f  %6.3f  %9.5f" % (
            J, delta, g_tanh, np.sqrt(J / 6), cross / delta**2, s_slab / delta**2,
            F_slab, F_half, probe, -2 * g_tanh))
        assert s_slab > 0 and s_half > 0
        assert abs(F_slab - F_half) < 1e-3 * abs(F_slab)
    # growth: F_J increases and stays above sqrt(J/6) - C with C = 1 on this range
    Fs = [f for _, f, _ in rows]
    assert all(b > a for a, b in zip(Fs, Fs[1:]))
    assert all(f >= s - 1.0 for _, f, s in rows)
    print("C: F_J increasing, F_J >= sqrt(J/6) - 1 for all J computed: OK")


if __name__ == "__main__":
    jmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    part_a()
    part_b()
    part_c(jmax)
    print("ALL FLUX CHECKS PASSED")
