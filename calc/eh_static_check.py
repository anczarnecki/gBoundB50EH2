#!/usr/bin/env python3
"""Audit of Eq. (8) of arXiv:2008.07550 by a route with no time orderings and no dimensional regularization.

The electron is a static source: charge q_e and magnetic moment mu at R; the nucleus a static charge q_N at 0; B0 is
the external field.  The first-order energy shift from L_EH = (alpha^2/m^4)[c1 (E^2-B^2)^2 + c2 (E.B)^2] is
    dE(R) = - int d^3x L_cross,
    L_cross = -8 c1 (E_N.E_C)(B0.B_T) + 2 c2 (E_N.B0)(E_C.B_T) + 2 c2 (E_N.B_T)(E_C.B0)      (alpha^2/m^4 = 1),
the part linear in each of E_N, B0 and the electron's fields E_C, B_T.  This static-source energy is the sum of both
orderings of the Coulomb and Pauli vertices on the electron line (G+ + G- = 2 pi delta(k0)).

The S-wave part is the trace over B0_i mu_j: dE_S = (1/3) sum_a dE(B0 = mu = e_a).
Momentum-space prediction (full static sum):  dE_S(R) = - q_N q_e c2 (B0.mu) / (24 pi^2 R^4).
Eq. (8) of the paper, S-projected and Fourier transformed, is half of it: - q_N q_e c2 / (48 pi^2 R^4).

Numerics: spherical coordinates around the electron, x = R + rho n; the phi integral is 2 pi (the trace is axially
symmetric); the 1/rho^2 self-field term cancels in the theta integral (it is proportional to div E_N(R) = 0), so the
rho integral starts near 0.  Run:  python3 eh_static_check.py   (a few seconds)
"""
import numpy as np
from scipy import integrate

c1, c2 = 2.0 / 45, 14.0 / 45
qN, qe = 1.0, 1.0
R = np.array([0.0, 0.0, 1.0])
FOURPI = 4 * np.pi


def lcross_trace(x, coef1=c1, coef2=c2):
    """sum over a of L_cross with B0 = mu = e_a; x has shape (..., 3)."""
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
        # dipole field of the electron; its contact term (2/3) mu delta(x - R) meets E_C(R) = 0 by symmetry
        BT = (3 * n * dot(n, mu)[..., None] - mu) / (FOURPI * rho**3)
        tot = tot - 8 * coef1 * dot(EN, EC) * dot(B0, BT) \
            + 2 * coef2 * dot(EN, B0) * dot(EC, BT) + 2 * coef2 * dot(EN, BT) * dot(EC, B0)
    return tot


def gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w                      # nodes and weights on (0, 1)


def shell_sum(rho, wrho, u, wu, coef1, coef2):
    """sum over a grid of rho (with weights) and u = cos(theta) (with weights) of rho^2 * L_cross_trace."""
    s = np.sqrt(np.clip(1 - u**2, 0, None))
    pts = R + rho[:, None, None] * np.stack([s, np.zeros_like(u), u], axis=-1)[None, :, :]
    vals = lcross_trace(pts, coef1, coef2)              # shape (nrho, nu)
    return np.sum(wrho[:, None] * rho[:, None]**2 * wu[None, :] * vals)


def energy(coef1, coef2, n=300, rho0=1e-4):
    t, w = gl(n)
    # u grids: plain (symmetric, odd self-field terms cancel exactly) and clustered at u = -1 (nucleus)
    u_plain, wu_plain = 2 * t - 1, 2 * w
    u_cl, wu_cl = -1 + 2 * t**2, 4 * t * w
    tot = 0.0
    # A: rho in [rho0, 0.5], smooth
    rho = rho0 + (0.5 - rho0) * t
    tot += shell_sum(rho, (0.5 - rho0) * w, u_plain, wu_plain, coef1, coef2)
    # B: rho in [0.5, 1], clustered at 1:  rho = 1 - 0.5 s^2
    rho = 1 - 0.5 * t**2
    tot += shell_sum(rho, t * w, u_cl, wu_cl, coef1, coef2)
    # C: rho in [1, 2]: rho = 1 + s^2
    rho = 1 + t**2
    tot += shell_sum(rho, 2 * t * w, u_cl, wu_cl, coef1, coef2)
    # D: rho in [2, inf): rho = 2/s
    rho = 2 / t
    tot += shell_sum(rho, 2 / t**2 * w, u_cl, wu_cl, coef1, coef2)
    return -(2 * np.pi / 3) * tot


if __name__ == "__main__":
    full_pred = -qN * qe * c2 / (24 * np.pi**2)
    eq8_pred = full_pred / 2
    e_all = energy(c1, c2)
    e_c1 = energy(c1, 0.0)
    for n in (150, 300, 600):
        print("n = %d: dE_S = %.8e" % (n, energy(c1, c2, n=n)))
    print("dE_S(R=1), numerical, c1 and c2 :", "%.6e" % e_all)
    print("   of which the c1 term          :", "%.2e (S-wave part of c1 must vanish)" % e_c1)
    print("prediction, full static sum      :", "%.6e" % full_pred)
    print("Eq. (8) of 2008.07550 S-projected:", "%.6e" % eq8_pred)
    print("ratio numerical / Eq. (8)        :", "%.4f" % (e_all / eq8_pred))
