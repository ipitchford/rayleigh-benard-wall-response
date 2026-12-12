# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Exponent bookkeeping for Theorems 1, 10 and 11, Corollary 4 and the unit
conversions (sympy, exact rational arithmetic on exponents).

Every power law in the paper is a balance of monomials R^x N^y K^z; the script
re-derives each balance from the displayed inequalities.
Run: python check_exponents.py
"""
import sympy as sp

R, N, K, P, k, n, a, B, s = sp.symbols('R N K P k n a B s', positive=True)
Rat = sp.Rational


def solve_power(lhs, rhs):
    """Solve lhs ~ rhs for N = R^x, comparing powers of R only (constants ignored)."""
    x, L = sp.symbols('x L')
    e = sp.expand_log(sp.log(lhs.subs(N, R**x) / rhs.subs(N, R**x)), force=True)
    e = sp.expand(e.subs(sp.log(R), L))
    return sp.solve(sp.Eq(e.coeff(L, 1), 0), x)[0]


def theorem1():
    delta = 4 / N
    low = K * delta**Rat(3, 2) * sp.sqrt(R * N)          # (master), K = k0 fixed
    thermal = R * delta**2                                # (log factor treated separately)
    inertial = delta**2 * (R * N) / P                     # I <= 2 R N
    assert solve_power(low.subs(K, 1), N) == Rat(1, 4)
    assert solve_power(thermal, N) == Rat(1, 3)
    assert solve_power(inertial.subs(P, 1), N) == Rat(1, 2)
    # log factor: N^3 <~ R sqrt(1 + log N) with N <~ sqrt R gives R^{1/3} log^{1/6}
    print("Theorem 1: low term -> R^1/4, thermal -> R^1/3 (times log^1/6), inertial -> (R/P)^1/2: OK")


def corollary4():
    eps = sp.symbols('epsilon', positive=True)
    delta = 4 / N
    Kc = eps * N**2 / sp.sqrt(R)
    low = sp.simplify(Kc * delta**Rat(3, 2) * sp.sqrt(R * N) / N)   # low term / N
    assert sp.simplify(low - 8 * eps) == 0
    # K delta = 4 eps N / sqrt(R) <= C eps since N <~ sqrt R
    assert sp.simplify(Kc * delta - 4 * eps * N / sp.sqrt(R)) == 0
    # K >= k0 iff N >= (k0/eps)^{1/2} R^{1/4}, implied by N >= A R^{1/3}
    print("Corollary 4: low term = 8 eps N C, K delta = 4 eps N/sqrt(R): OK")


def theorem10():
    # (forward): N <= C(1 + R^{1/4} K^{1/2} + R/K^2 + Pi^{1/3}); balance R^{1/4}K^{1/2} = R/K^2
    xK = sp.symbols('xK')
    root = sp.solve(sp.Eq(Rat(1, 4) + xK / 2, 1 - 2 * xK), xK)[0]
    assert root == Rat(3, 10)
    assert Rat(1, 4) + root / 2 == Rat(2, 5)
    # necessary interval C1 sqrt(R/N) <= K <= c1 N^2/sqrt(R) at K = R^{3/10}
    assert solve_power(sp.sqrt(R / N), R**Rat(3, 10)) == Rat(2, 5)
    assert solve_power(N**2 / sp.sqrt(R), R**Rat(3, 10)) == Rat(2, 5)
    # Young step: c N^3 <= 2 Pi + C R^2 N / K^4; at N = sqrt R the window is [R^{1/4}, R^{1/2}]
    assert sp.simplify((sp.sqrt(R / N)).subs(N, sp.sqrt(R)) - R**Rat(1, 4)) == 0
    assert sp.simplify((N**2 / sp.sqrt(R)).subs(N, sp.sqrt(R)) - R**Rat(1, 2)) == 0
    # (reverse): Pi <= R N + R K^{-2} sqrt(R N * N) <= 2 R N for K >= R^{1/4}
    assert sp.simplify((R * K**-2 * sp.sqrt(R * N * N)).subs(K, R**Rat(1, 4)) - R * N) == 0
    # equivalence: Pi = O(R^{3/2 - eta}) gives N <~ R^{2/5} + R^{1/2 - eta/3}
    eta = sp.symbols('eta', positive=True)
    assert sp.simplify((Rat(3, 2) - eta) / 3 - (Rat(1, 2) - eta / 3)) == 0
    # free-fall units: Pi_ff = Pi / (R^{3/2} P^{1/2});  Pi^{1/3} = R^{1/2} P^{1/6} Pi_ff^{1/3}
    Pff = sp.symbols('Pi_ff', positive=True)
    assert sp.simplify((R**Rat(3, 2) * P**Rat(1, 2) * Pff)**Rat(1, 3)
                       - R**Rat(1, 2) * P**Rat(1, 6) * Pff**Rat(1, 3)) == 0
    # epsilon_ff = E / (R^{3/2} P^{1/2}) = (N-1)/sqrt(R P) when E = R(N-1)
    assert sp.simplify(R * (N - 1) / (R**Rat(3, 2) * P**Rat(1, 2)) - (N - 1) / sp.sqrt(R * P)) == 0
    print("Theorem 10: K = R^3/10, threshold R^2/5, window [R^1/4, R^1/2] at N ~ sqrt R, free-fall form: OK")


def theorem11():
    # n ~ R^{1/4}, k = 2 pi n, B ~ k^2, a ~ k^2, D_U ~ k^2 + B, Q = a^2 D_U / R
    sub = {n: R**Rat(1, 4), k: R**Rat(1, 4), B: R**Rat(1, 2), a: R**Rat(1, 2)}
    DU = (k**2 + B).subs(sub)
    Q = (a**2 * DU / R).subs(sub)
    assert sp.simplify(Q / R**Rat(1, 2)) == 2
    visc = (a * sp.sqrt(DU)).subs(sub)
    buoy = (R / k).subs(sub)
    inert = (a**2 * n**Rat(-1, 2)).subs(sub)
    assert sp.simplify(visc / R**Rat(3, 4)) == sp.sqrt(2)
    assert sp.simplify(buoy / R**Rat(3, 4)) == 1
    assert sp.simplify(inert / R**Rat(7, 8)) == 1
    order0_inert = (a**2 * sp.sqrt(B)).subs(sub)
    order0_visc = (a * (k**2 + B**Rat(3, 2))).subs(sub)
    assert sp.simplify(order0_inert / R**Rat(5, 4)) == 1
    assert sp.limit(order0_visc / R**Rat(5, 4), R, sp.oo) == 1
    # normalised: R^{-1} R^{7/8} = R^{-1/8};  R^{-1} R^{5/4} = R^{1/4}
    # P = infinity (no inertia): R^{-1}(visc + buoy) ~ R^{-1/4}
    assert sp.simplify(((visc + buoy) / R) * R**Rat(1, 4)) == 1 + sp.sqrt(2)
    # restriction: Q <= (K^2+pi^2)^{-1} ||grad w|| ||grad theta||, ||grad w||^2 <= R Q, ||grad theta||^2 = Q
    #   => Q <= (K^2+pi^2)^{-1} sqrt(R) Q  => K^2 + pi^2 <= sqrt(R)
    print("Theorem 11: a ~ B ~ k^2 ~ R^1/2, Q ~ R^1/2, defect R^7/8 (vs viscous, buoyancy R^3/4), "
          "order-zero R^5/4, P = inf normalised defect R^-1/4: OK")


if __name__ == "__main__":
    theorem1()
    corollary4()
    theorem10()
    theorem11()
    print("ALL EXPONENT CHECKS PASSED")
