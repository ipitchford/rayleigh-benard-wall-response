# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Float64 versions of the profiles B, D (Theorem 6) and the probe cutoff rho."""
import numpy as np
import sympy as sp

from common import r, profile_symbols

_zeta, _B, _D = profile_symbols()
_Bf = sp.lambdify(r, _B, 'numpy')
_Df = sp.lambdify(r, _D, 'numpy')


def B(x):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    lo = x <= 1.0
    mid = (x > 1.0) & (x < 2.0)
    out[lo] = x[lo] * np.sinh(x[lo])
    with np.errstate(over='ignore', divide='ignore', invalid='ignore'):
        out[mid] = _Bf(x[mid])
    return out


def D(x):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    mid = (x > 1.0) & (x < 2.0)
    with np.errstate(over='ignore', divide='ignore', invalid='ignore'):
        v = _Df(x[mid])
    out[mid] = np.nan_to_num(v)
    return out


def _psi(t):
    t = np.asarray(t, dtype=float)
    out = np.zeros_like(t)
    pos = t > 0
    out[pos] = np.exp(-1.0 / t[pos])
    return out


def _step(t):
    a, b = _psi(t), _psi(1.0 - np.asarray(t, dtype=float))
    return a / (a + b)


def rho(s):
    """Smooth, 0 <= rho <= 1, supported in (1/4, 3/2), equal to 1 on [1/2, 1]."""
    s = np.asarray(s, dtype=float)
    return _step(4.0 * s - 1.0) * (1.0 - _step(2.0 * s - 2.0))
