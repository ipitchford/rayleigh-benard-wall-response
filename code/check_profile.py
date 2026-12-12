# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Exact and high-precision checks of the manufactured profile of Theorem 6.

Checks (each asserted):
  1. (1 - d^2)^2 (r sinh r) = 0 identically, so D = (1-d^2)^2 B vanishes on [0,1];
     B = 0 on [2, inf), so D is supported in [1,2].
  2. B(0) = B'(0) = 0 and B''(0) = 2.
  3. int_0^inf r e^{-r} D(r) dr = 2  (the constant in the Chanillo-Malchiodi
     principal part), both by integration by parts (symbolic) and by quadrature.
  4. int_0^inf B D dr = int_0^inf ((1-d^2)B)^2 dr > 0 (energy of one layer).
  5. sup |D|, which fixes the admissible amplitude alpha = 1/(2(sup|D|+1)).
Run: python check_profile.py
"""
import mpmath as mp
import sympy as sp

from common import r, profile_symbols

mp.mp.dps = 40


def main():
    # 1. kernel of (1-d^2)^2
    f = r * sp.sinh(r)
    L = lambda e: e - sp.diff(e, r, 2)
    assert sp.simplify(L(L(f))) == 0
    print("(1-d^2)^2 (r sinh r) = 0 : OK")

    # 2. traces at 0 (B = r sinh r near 0)
    vals = [sp.limit(sp.diff(f, r, k), r, 0) for k in range(3)]
    assert vals == [0, 0, 2], vals
    print("B(0), B'(0), B''(0) =", vals, ": OK")

    # 3a. symbolic integration by parts:  int phi L(LB) = phi(0)(LB)'(0) - phi'(0)(LB)(0)
    #     + int (L phi)(LB), with L phi = 2 e^{-r} for phi = r e^{-r}, and
    #     int (2e^{-r}) LB = 2e^{-r}|_0 B'(0) - (2e^{-r})'|_0 B(0) + int B L(2e^{-r}) = 0.
    phi = r * sp.exp(-r)
    assert sp.simplify(L(phi) - 2 * sp.exp(-r)) == 0
    assert sp.simplify(L(2 * sp.exp(-r))) == 0
    LB0 = vals[0] - vals[2]          # (LB)(0) = B(0) - B''(0) = -2
    phi_d0 = sp.diff(phi, r).subs(r, 0)  # = 1
    ibp_value = -phi_d0 * LB0        # phi(0) = 0, B(0) = B'(0) = 0
    assert ibp_value == 2
    print("integration by parts gives int r e^{-r} D dr =", ibp_value, ": OK")

    # 3b. quadrature with the explicit cutoff (D vanishes outside [1,2])
    zeta, B, D = profile_symbols()
    Df = sp.lambdify(r, D, 'mpmath')
    Bf = sp.lambdify(r, B, 'mpmath')
    LBf = sp.lambdify(r, L(B), 'mpmath')
    eps = mp.mpf('1e-30')
    pts = [1 + eps, mp.mpf('1.25'), mp.mpf('1.5'), mp.mpf('1.75'), 2 - eps]
    I = mp.quad(lambda x: x * mp.e**(-x) * Df(x), pts)
    print("quadrature: int_1^2 r e^{-r} D(r) dr =", mp.nstr(I, 30))
    assert abs(I - 2) < mp.mpf('1e-20')

    # 4. layer energy
    # int_0^2 B D = int_0^2 (LB)^2 by two integrations by parts (B,B' vanish at 0 and 2)
    IBD = mp.quad(lambda x: Bf(x) * Df(x), pts)
    # on [0,1], LB = r sinh r - (2 cosh r + r sinh r) = -2 cosh r
    ILB2 = mp.quad(lambda x: (2 * mp.cosh(x))**2, [0, 1]) + mp.quad(lambda x: LBf(x)**2, pts)
    print("int B D =", mp.nstr(IBD, 20), "  int (LB)^2 =", mp.nstr(ILB2, 20))
    assert IBD > 0 and abs(IBD - ILB2) < mp.mpf('1e-18')

    # 5. sup |D| on a fine grid (D is smooth; the grid maximum is a lower estimate
    #    refined by local maximisation)
    grid = [1 + mp.mpf(k) / 4000 for k in range(1, 4000)]
    vals_D = [abs(Df(x)) for x in grid]
    k = max(range(len(grid)), key=lambda i: vals_D[i])
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    xm = mp.findroot(lambda x: mp.diff(Df, x), (lo, hi), solver='anderson')
    assert 1 < xm < 2
    supD = max(vals_D[k], abs(Df(xm)))
    alpha = 1 / (2 * (supD + 1))
    print("sup|D| ~", mp.nstr(supD, 12), " at r ~", mp.nstr(xm, 8), "  alpha =", mp.nstr(alpha, 8))
    print("ALL PROFILE CHECKS PASSED")


if __name__ == "__main__":
    main()
