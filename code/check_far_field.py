# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Checks for Lemma 8 (far-field response) and the inequalities in its proof.

Lemma: if theta (horizontal mean zero) is supported in {z >= l}, then for
0 < z <= l/2 every horizontal mode W_k of S theta satisfies
    |W_k(z)|^2 <= C_F z^4 l^-3 E_k,  E_k = int theta_k conj(W_k) dz,
with C_F independent of k, l and the slab height (half-space included).

1. The elementary inequalities used in the proof, for x >= 0:
       x e^x - sinh x <= x^2 e^x,   sinh x - x e^-x <= x^2 e^x
   (sympy derivative argument plus a numerical grid).
2. The Gram lower bound (1 - e^-2K - 2K e^-K)/2 >= 0.0644 for K = kl >= 1.
3. The sharp constant.  With Phi = (W'' - k^2 W)/(2k) one has E_k = 4||Phi||^2,
   W(z) = 2 int_0^z sinh(k(z-s)) Phi(s) ds, Phi = a e^{k(s-l)} + b e^{-ks} on (0,l),
   and the moment condition int_0^inf e^{-ks} Phi ds = 0 (half-space; a slab adds a
   second moment, which only shrinks the admissible set).  The supremum of
   |W(z)|^2 / E_k over this set is a 2x2 Rayleigh quotient, computed exactly here
   (mpmath, 120 digits) on a grid of K = kl in [1e-3, 1e3] and z/l in (0, 1/2].
   The script asserts C_F <= 8 (the analytic proof gives a larger constant).
Run: python check_far_field.py
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 120


def inequalities():
    x = sp.symbols('x', nonnegative=True)
    f1 = x**2 * sp.exp(x) - x * sp.exp(x) + sp.sinh(x)
    f2 = x**2 * sp.exp(x) - sp.sinh(x) + x * sp.exp(-x)
    # f1(0) = f1'(0) = 0 and f1'' = e^x (x^2 + 3x) + sinh x >= 0
    assert f1.subs(x, 0) == 0 and sp.diff(f1, x).subs(x, 0) == 0
    assert sp.simplify(sp.diff(f1, x, 2) - (sp.exp(x) * (x**2 + 3 * x) + sp.sinh(x))) == 0
    # f2(0) = f2'(0) = f2''(0) = 0 and f2''' = (6+6x+x^2)e^x - cosh x + (3-x)e^-x
    #   >= 5 e^x + 6x e^x - x e^-x > 0
    for k in range(3):
        assert sp.simplify(sp.diff(f2, x, k).subs(x, 0)) == 0
    f2_3 = (6 + 6 * x + x**2) * sp.exp(x) - sp.cosh(x) + (3 - x) * sp.exp(-x)
    assert sp.simplify(sp.diff(f2, x, 3) - f2_3) == 0
    for i in range(0, 2001):
        t = mp.mpf(i) / 100
        assert t * mp.e**t - mp.sinh(t) <= t**2 * mp.e**t + mp.mpf('1e-40')
        assert mp.sinh(t) - t * mp.e**(-t) <= t**2 * mp.e**t + mp.mpf('1e-40')
    print("1: x e^x - sinh x <= x^2 e^x and sinh x - x e^-x <= x^2 e^x on x >= 0: OK")


def gram():
    lo = min((1 - mp.e**(-2 * K) - 2 * K * mp.e**(-K)) / 2 for K in mp.linspace(1, 60, 600))
    assert lo >= mp.mpf('0.0644')
    print("2: Gram eigenvalue bound (1-e^-2K-2Ke^-K)/2 >= %s for K >= 1: OK" % mp.nstr(lo, 6))


def sharp_constant(K, zeta):
    """sup |W(z)|^2 / (z^4 l^-3 E) for l = 1, k = K, z = zeta (half-space)."""
    k, l, z = mp.mpf(K), mp.mpf(1), mp.mpf(zeta)
    # basis on (0,l): e1 = e^{k(s-l)}, e2 = e^{-ks}
    G11 = (1 - mp.e**(-2 * k * l)) / (2 * k)
    G22 = G11
    G12 = l * mp.e**(-k * l)
    # moment int_0^l e^{-ks} Phi = a * r1 + b * r2 ; the minimal tail norm^2 is
    # tau * (moment)^2 with tau = 1 / int_l^inf e^{-2ks} ds = 2k e^{2kl}.
    r1, r2 = l * mp.e**(-k * l), G22
    tau = 2 * k * mp.e**(2 * k * l)
    # W(z) = 2 int_0^z sinh(k(z-s)) Phi(s) ds = a * w1 + b * w2
    w1 = mp.e**(-k * l) * (k * z * mp.e**(k * z) - mp.sinh(k * z)) / k
    w2 = (mp.sinh(k * z) - k * z * mp.e**(-k * z)) / k
    # sup (w.v)^2 / (v^T G0 v + tau (r.v)^2), written with adj(G0) to avoid
    # cancellation (Sherman-Morrison plus the 2x2 Lagrange identity):
    adj = lambda p, q: G22 * p[0] * q[0] - G12 * (p[0] * q[1] + p[1] * q[0]) + G11 * p[1] * q[1]
    detG = G11 * G22 - G12**2
    wv, rv = (w1, w2), (r1, r2)
    num = adj(wv, wv) + tau * (w1 * r2 - w2 * r1)**2
    den = detG + tau * adj(rv, rv)
    sup_W2_over_Phi2 = num / den
    sup_W2_over_E = sup_W2_over_Phi2 / 4
    return sup_W2_over_E / (z**4 / l**3)


def scan():
    worst, arg = mp.mpf(0), None
    Ks = [mp.mpf(10)**(mp.mpf(i) / 20) for i in range(-60, 61)]
    zetas = [mp.mpf(10)**(-6), mp.mpf(10)**(-4)] + [mp.mpf(i) / 200 for i in range(1, 101)]
    for K in Ks:
        for zt in zetas:
            c = sharp_constant(K, zt)
            if c > worst:
                worst, arg = c, (K, zt)
    print("3: sharp constant sup C_F = %s at K = kl = %s, z/l = %s" % (
        mp.nstr(worst, 6), mp.nstr(arg[0], 4), mp.nstr(arg[1], 3)))
    # small-K and large-K behaviour
    for K in (mp.mpf('1e-3'), mp.mpf('1e-1'), 1, 10, 100):
        print("   K = %-7s  C_F(K, 1/2) = %s" % (mp.nstr(K, 3), mp.nstr(sharp_constant(K, mp.mpf(1) / 2), 6)))
    assert worst <= 8


if __name__ == "__main__":
    inequalities()
    gram()
    scan()
    print("ALL FAR-FIELD CHECKS PASSED")
