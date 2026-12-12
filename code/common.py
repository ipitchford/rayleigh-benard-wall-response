# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Shared definitions for the checks of the Theorem 6 construction.

All objects are explicit:
  psi(t)   = exp(-1/t) for t > 0, 0 otherwise (smooth, flat at 0)
  step(t)  = psi(t) / (psi(t) + psi(1 - t))   (smooth, 0 for t<=0, 1 for t>=1)
  zeta(r)  = 1 - step(r - 1)                    (1 on [0,1], 0 on [2,inf))
  B(r)     = zeta(r) * r * sinh(r)
  D(r)     = (1 - d^2/dr^2)^2 B(r)              (supported in [1,2])
  rho(s)   = step(4s - 1) * (1 - step(2s - 2))  (0 outside (1/4,3/2), 1 on [1/2,1])
"""
import sympy as sp

r = sp.symbols('r', real=True)


def psi_sym(t):
    return sp.Piecewise((sp.exp(-1 / t), t > 0), (0, True))


def step_sym(t):
    return psi_sym(t) / (psi_sym(t) + psi_sym(1 - t))


def profile_symbols():
    """Return sympy expressions (valid on 1 < r < 2) for zeta, B and D."""
    # On the transition interval 1<r<2 both psi arguments are positive.
    t = r - 1
    step = sp.exp(-1 / t) / (sp.exp(-1 / t) + sp.exp(-1 / (1 - t)))
    zeta = 1 - step
    B = zeta * r * sp.sinh(r)
    D = B - 2 * sp.diff(B, r, 2) + sp.diff(B, r, 4)
    return zeta, B, D
