# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Clamped Green function of (m^2 - d^2)^2 on (0, Hs) or (0, inf), vectorised in m.

For one horizontal mode exp(i m x) the static problem
    Delta^2 W = -Delta_h theta,   W = W' = 0 at the plates,
reduces to (m^2 - d_z^2)^2 W = m^2 theta_m(z).  The free-space Green function of
(m^2 - d^2)^2 on the line is g(x) = (1 + m|x|) e^{-m|x|} / (4 m^3).  The clamped
Green function is g plus a combination of the four decaying homogeneous
solutions e^{-mz}, z e^{-mz}, e^{-m(Hs-z)}, (Hs-z) e^{-m(Hs-z)} (only the first
two on the half-line), fixed by the four (two) clamped conditions.
"""
import numpy as np


def g(m, x):
    ax = np.abs(x)
    return (1.0 + m * ax) * np.exp(-m * ax) / (4.0 * m**3)


def gp(m, x):
    return -x * np.exp(-m * np.abs(x)) / (4.0 * m)


def green_coeffs(m, s, Hs=None):
    """Coefficients of the homogeneous part of G(., s) for source height s.

    m: 1-d array of positive frequencies.  Returns an (n, 4) or (n, 2) array."""
    m = np.asarray(m, dtype=float)
    n = m.size
    if Hs is None:
        # conditions at 0 only: phi1 = e^{-mz}, phi2 = z e^{-mz}
        M = np.zeros((n, 2, 2))
        M[:, 0, 0] = 1.0
        M[:, 1, 0] = -m
        M[:, 1, 1] = 1.0
        rhs = -np.stack([g(m, -s), gp(m, -s)], axis=1)
        return np.linalg.solve(M, rhs[..., None])[..., 0]
    E = np.exp(-m * Hs)
    M = np.zeros((n, 4, 4))
    # rows: value at 0, derivative at 0, value at Hs, derivative at Hs
    M[:, 0, :] = np.stack([np.ones(n), np.zeros(n), E, Hs * E], axis=1)
    M[:, 1, :] = np.stack([-m, np.ones(n), m * E, (m * Hs - 1.0) * E], axis=1)
    M[:, 2, :] = np.stack([E, Hs * E, np.ones(n), np.zeros(n)], axis=1)
    M[:, 3, :] = np.stack([-m * E, (1.0 - m * Hs) * E, m, -np.ones(n)], axis=1)
    rhs = -np.stack([g(m, -s), gp(m, -s), g(m, Hs - s), gp(m, Hs - s)], axis=1)
    return np.linalg.solve(M, rhs[..., None])[..., 0]


def green(m, z, s, Hs=None, coeffs=None):
    """G_m(z, s) for arrays m (shape (n,1)) and z (shape (1,k)); s scalar."""
    m = np.asarray(m, dtype=float)
    c = green_coeffs(m.ravel(), s, Hs) if coeffs is None else coeffs
    mm = m.reshape(-1, 1)
    zz = np.asarray(z, dtype=float).reshape(1, -1)
    out = g(mm, zz - s) + c[:, 0:1] * np.exp(-mm * zz) + c[:, 1:2] * zz * np.exp(-mm * zz)
    if Hs is not None:
        out += c[:, 2:3] * np.exp(-mm * (Hs - zz)) + c[:, 3:4] * (Hs - zz) * np.exp(-mm * (Hs - zz))
    return out
