# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
"""Sampled check of the band-response bound (Lemma 2) in the time domain.

In the rescaled variables of the proof of Lemma 2 (band frequency 1, slab (0,H),
horizontal frequency modulus a in [1/2, 2]), the Laplace transform in time of the
response of the vertical velocity at height z to a point force at height y solves
    (b^2 - d^2)(a^2 - d^2) W = a^2 delta(z - y)          (vertical force)
    (b^2 - d^2)(a^2 - d^2) W = i eta . e  delta'(z - y)  (horizontal force e)
with W = W' = 0 at z = 0, H and b = sqrt(a^2 + s).  The script inverts the
transform numerically (Talbot contour, mpmath), integrates |K(t)| over t > 0 on a
logarithmic grid (total variation of the time kernel; there is no atom at t = 0),
and compares with min(z^2, 1) exp(-|z - y|/2).  This is a sampled check of the
per-mode bound, not a proof; it does not test the eta-derivatives used for the
horizontal L^1 bound.
Run: python check_kernel.py
"""
import mpmath as mp

mp.mp.dps = 30


def response(s, a, H, z, y, horizontal=False):
    b = mp.sqrt(a**2 + s)
    den = b**2 - a**2

    def g(x):   # free-space kernel of (b^2-d^2)(a^2-d^2)
        ax = abs(x)
        return (mp.e**(-a * ax) / (2 * a) - mp.e**(-b * ax) / (2 * b)) / den

    def g1(x):  # g'
        sgn = 1 if x > 0 else -1
        ax = abs(x)
        return sgn * (-mp.e**(-a * ax) / 2 + mp.e**(-b * ax) / 2) / den

    def g2(x):  # g''
        ax = abs(x)
        return (a * mp.e**(-a * ax) / 2 - b * mp.e**(-b * ax) / 2) / den

    Ea, Eb = mp.e**(-a * H), mp.e**(-b * H)
    # basis e^{-az}, e^{-bz}, e^{-a(H-z)}, e^{-b(H-z)}
    M = mp.matrix([[1, 1, Ea, Eb],
                   [-a, -b, a * Ea, b * Eb],
                   [Ea, Eb, 1, 1],
                   [-a * Ea, -b * Eb, a, b]])
    phi = [mp.e**(-a * z), mp.e**(-b * z), mp.e**(-a * (H - z)), mp.e**(-b * (H - z))]
    if not horizontal:
        rhs = mp.matrix([-g(-y), -g1(-y), -g(H - y), -g1(H - y)])
        c = mp.lu_solve(M, rhs)
        return a**2 * (g(z - y) + sum(c[i] * phi[i] for i in range(4)))
    # d/dy of the point-force response, times |eta| = a (the factor i eta.e has modulus <= a)
    rhs = mp.matrix([g1(-y), g2(-y), g1(H - y), g2(H - y)])
    c = mp.lu_solve(M, rhs)
    return a * (-g1(z - y) + sum(c[i] * phi[i] for i in range(4)))


def total_variation(a, H, z, y, horizontal):
    ts = [mp.mpf(10)**(mp.mpf(i) / 40) for i in range(-200, 105)]   # 1e-5 .. ~4e2
    vals = [abs(mp.invertlaplace(lambda s: response(s, a, H, z, y, horizontal), t, method='talbot'))
            for t in ts]
    # int |K| dt = int |K| t d(log t), trapezoid in log t
    tv = mp.mpf(0)
    for i in range(len(ts) - 1):
        h = mp.log(ts[i + 1]) - mp.log(ts[i])
        tv += h * (vals[i] * ts[i] + vals[i + 1] * ts[i + 1]) / 2
    tail_ok = vals[-1] * ts[-1] < mp.mpf('1e-6') * max(v * t for v, t in zip(vals, ts))
    return tv, tail_ok


def main():
    worst = 0.0
    cases = []
    for a in (mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)):
        for H in (mp.mpf(4), mp.mpf(16)):
            for (z, y) in ((0.1, 0.3), (0.5, 0.5), (0.5, 2.0), (1.0, 3.0), (2.0, 2.5)):
                if y >= H:
                    continue
                for hor in (False, True):
                    tv, ok = total_variation(a, H, mp.mpf(z), mp.mpf(y), hor)
                    bound = min(mp.mpf(z)**2, 1) * mp.e**(-abs(mp.mpf(z) - mp.mpf(y)) / 2)
                    ratio = tv / bound
                    worst = max(worst, float(ratio))
                    cases.append((float(a), float(H), z, y, hor, float(tv), float(ratio), ok))
                    print("a=%.1f H=%4.0f z=%.1f y=%.1f %s  TV=%.4e  TV/bound=%.3f  tail_ok=%s" % (
                        float(a), float(H), z, y, "horiz" if hor else "vert ", float(tv), float(ratio), ok))
                    assert ok
    print("largest ratio TV / [min(z^2,1) e^{-|z-y|/2}] = %.3f over %d samples" % (worst, len(cases)))
    assert worst < 5.0
    print("ALL KERNEL CHECKS PASSED")


if __name__ == "__main__":
    main()
