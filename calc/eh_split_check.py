#!/usr/bin/env python3
"""Split of the S-wave static energy of arXiv:2008.07550's Euler-Heisenberg diagram into the three cross terms.

L_cross = -8 c1 (E_N.E_C)(B0.B_T)      (a)  kept in Robert Szafron's notes (2020), Eq. after "keep only terms linear in E_ext"
        + 2 c2 (E_N.B0)(E_C.B_T)       (b)  = 2 c2 (E.B)(E_ext.B_ext): DROPPED in those notes
        + 2 c2 (E_N.B_T)(E_C.B0)       (c)  = 2 c2 (E.B_ext)(B.E_ext): kept; it gives Eq. (8) of the paper
Expectation (momentum space, exact): S-parts of (b) and (c) are equal, each -q_N q_e c2/(48 pi^2 R^4); (a) has none.
Same numerics as eh_static_check.py (fixed Gauss-Legendre grids around the electron).  Run time a few seconds.
"""
import numpy as np

c1, c2 = 2.0 / 45, 14.0 / 45
qN, qe = 1.0, 1.0
R = np.array([0.0, 0.0, 1.0])
FOURPI = 4 * np.pi


def lcross_trace(x, wa, wb, wc):
    r = np.linalg.norm(x, axis=-1)[..., None]
    d = x - R
    rho = np.linalg.norm(d, axis=-1)[..., None]
    n = d / rho
    EN = qN * x / (FOURPI * r**3)
    EC = qe * d / (FOURPI * rho**3)

    def dot(u, v):
        return np.sum(u * v, axis=-1)

    tot = 0.0
    for a in range(3):
        mu = np.zeros(3)
        mu[a] = 1.0
        B0 = mu
        BT = (3 * n * dot(n, mu)[..., None] - mu) / (FOURPI * rho**3)
        tot = tot + wa * (-8 * c1) * dot(EN, EC) * dot(B0, BT) \
            + wb * 2 * c2 * dot(EN, B0) * dot(EC, BT) + wc * 2 * c2 * dot(EN, BT) * dot(EC, B0)
    return tot


def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


def shell_sum(rho, wrho, u, wu, ws):
    s = np.sqrt(np.clip(1 - u**2, 0, None))
    pts = R + rho[:, None, None] * np.stack([s, np.zeros_like(u), u], axis=-1)[None, :, :]
    vals = lcross_trace(pts, *ws)
    return np.sum(wrho[:, None] * rho[:, None]**2 * wu[None, :] * vals)


def energy(ws, n=300, rho0=1e-4):
    t, w = gl(n)
    u_plain, wu_plain = 2 * t - 1, 2 * w
    u_cl, wu_cl = -1 + 2 * t**2, 4 * t * w
    tot = shell_sum(rho0 + (0.5 - rho0) * t, (0.5 - rho0) * w, u_plain, wu_plain, ws)
    tot += shell_sum(1 - 0.5 * t**2, t * w, u_cl, wu_cl, ws)
    tot += shell_sum(1 + t**2, 2 * t * w, u_cl, wu_cl, ws)
    tot += shell_sum(2 / t, 2 / t**2 * w, u_cl, wu_cl, ws)
    return -(2 * np.pi / 3) * tot


if __name__ == "__main__":
    half = -qN * qe * c2 / (48 * np.pi**2)          # S-part of Eq. (8) of the paper
    for name, ws in (("(a) c1 term", (1, 0, 0)), ("(b) dropped c2 term", (0, 1, 0)),
                     ("(c) kept c2 term", (0, 0, 1)), ("(a)+(b)+(c)", (1, 1, 1))):
        e = energy(ws)
        print("%-22s dE_S = % .6e   in units of Eq. (8): % .4f" % (name, e, e / half))
