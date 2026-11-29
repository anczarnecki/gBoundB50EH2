#!/usr/bin/env python3
"""The numbers of the plan (Section 00 of gBoundB50EH2.pdf) and model tests of its formulas.

    cd ~/gitProjects/gBoundB50EH2 && python3 calc/plan_numbers.py        (about 2 s; one 'ok' or 'FAIL' per check)

Copied from gBoundB50EH (commit 4d26a74) on 29 Nov 2026; item 4b is new.
1. b51 = (4 pi/3) c2 = 56 pi/135 from the full static Euler-Heisenberg potential (c2 = 14/45); the published
   28 pi/135 is half.  (The potential itself: calc/eh_static_check.py.)
2. The two checks of the hard integrand tau = K0 + K1 Q + O(Q^2) = K0 + K1 sqrt(z) + O(z):
   K0 gives b40(EH) = (16 - 19 pi^2)/108 (arXiv:1611.04875, Eq. (9));
   K1/K0 = (pi/4m) b51/b40(EH) = 56 pi^2/(5 (16 - 19 pi^2) m).
   Derivation: E4 = K0 |psi(0)|^2 with |psi(0)|^2 = lambda^3/pi, and the logarithm of E5 is (16 lambda^4/4 pi^2) K1 L,
   with the same factor from energy to g in both.
3. The soft part S(Lambda) = (16 lambda^4/2 pi^2) K1 [ln(Lambda/2 lambda) - 1/2] is exact: the integral
   int_0^oo dQ Q^3 [1/(4 lambda^2 + Q^2)^2 - theta(Q - Lambda)/Q^4] is checked numerically.
4. The decomposition E5 = S(Lambda) + H(Lambda) and b50 = b51 (2h - 1 - 2 ln 2), tested on a model:
   tau(Q) = K0/(1 + Q^2) + K1 Q/(1 + Q)^3 (m = 1). The "full" energy of the model is int d^3Q/(2 pi)^3 rho(Q) tau(Q),
   with rho(Q) = 16 lambda^4/(4 lambda^2 + Q^2)^2; minus K0 |psi(0)|^2 it must approach
   (16 lambda^4/2 pi^2) K1 [ln(1/2 lambda) - 1/2 + h], with corrections linear in lambda.
4b. Eq. (ht), the form of h for a Sinc table in t = ln z, with smooth subtractions:
   2 K1 h = int dt e^(-t/2) [tau(e^t) - (K0 + K1 e^(t/2))/(1 + e^t)] - pi K0.
   Tested on a second model, tau(Q) = K0/(1 + Q^2)^2 + K1 Q/(1 + Q)^3, in which neither subtraction cancels
   identically: h from Eq. (b50) (theta cut at Q = 1) and from Eq. (ht) must agree. Both integrands are written with
   the cancellations done by hand, so that nothing cancels numerically at small or large Q.
5. What one unit of b50(EH) is worth in silicon and carbon, and what the factor 2 in b51 does to silicon (inputs from
   gBoundB60's paper/b63.tex: the difference 3.3(1.1)e-10 and Eq. (rest) = 54(18), both with the published b51).
Units: m = 1, Q in units of m, lambda = Z alpha.
"""
from mpmath import mp, mpf, pi, log, quad, inf, exp

mp.dps = 30
OK = True


def check(name, value, target, tol):
    global OK
    good = abs(value - target) <= tol * max(1, abs(target))
    OK = OK and good
    print('  %-4s %-64s %s' % ('ok' if good else 'FAIL', name, mp.nstr(value, 12)))


# 1. b51
c2 = mpf(14) / 45
b51 = 4 * pi / 3 * c2
b51_pub = 28 * pi / 135
print('1. b51 = (4 pi/3) c2 = %s;  published 28 pi/135 = %s' % (mp.nstr(b51, 10), mp.nstr(b51_pub, 10)))
check('b51 = 56 pi/135', b51, 56 * pi / 135, mpf(10)**-25)

# 2. the checks
b40 = (16 - 19 * pi**2) / 108
r = pi / 4 * b51 / b40
print('2. b40(EH) = (16 - 19 pi^2)/108 = %s' % mp.nstr(b40, 10))
print('   K1/K0 = (pi/4) b51/b40 = %s /m  (with the published b51: %s /m)'
      % (mp.nstr(r, 8), mp.nstr(pi / 4 * b51_pub / b40, 8)))
check('K1/K0 = 56 pi^2/(5 (16 - 19 pi^2))', r, 56 * pi**2 / (5 * (16 - 19 * pi**2)), mpf(10)**-25)
print('   at z = 0.05 the K1 term is %s of K0 (published b51: %s)'
      % (mp.nstr(r * mpf('0.05')**0.5, 3), mp.nstr(pi / 4 * b51_pub / b40 * mpf('0.05')**0.5, 3)))

# 3. the soft integral (the integrand above Lambda in closed form, so that nothing cancels numerically)
print('3. soft part')
for lam, Lam in ((mpf('0.01'), mpf(1)), (mpf('0.1'), mpf('0.3')), (mpf('0.001'), mpf('0.002'))):
    below = quad(lambda Q: Q**3 / (4 * lam**2 + Q**2)**2, [0, lam, Lam])
    above = quad(lambda Q: -(8 * lam**2 * Q**2 + 16 * lam**4) / (Q * (4 * lam**2 + Q**2)**2), [Lam, 10 * Lam, inf])
    check('int Q^3 [rho/16 lam^4 - theta/Q^4], lam=%s, Lam=%s' % (lam, Lam),
          below + above, log(Lam / (2 * lam)) - mpf(1) / 2, mpf(10)**-20)

# 4. the decomposition on a model tau; tau - K0 - K1 Q and tau - K0 in closed form
K0, K1 = mpf(-1), mpf('0.6')
tmk0 = lambda Q: -K0 * Q**2 / (1 + Q**2) + K1 * Q / (1 + Q)**3                 # tau - K0
low = lambda Q: -K0 / (1 + Q**2) - K1 * (3 + 3 * Q + Q**2) / (1 + Q)**3        # (tau - K0 - K1 Q)/Q^2
high = lambda Q: -K0 / (1 + Q**2) + K1 / (Q * (1 + Q)**3)                      # (tau - K0)/Q^2
h = (quad(low, [0, 1]) + quad(high, [1, 10, inf])) / K1
print('4. model tau: h = %s; b50/b51 = 2h - 1 - 2 ln 2 = %s' % (mp.nstr(h, 12), mp.nstr(2 * h - 1 - 2 * log(2), 12)))
prev = None
for lam in (mpf('1e-3'), mpf('1e-4'), mpf('1e-5')):
    rho = lambda Q: 16 * lam**4 / (4 * lam**2 + Q**2)**2
    full = quad(lambda Q: Q**2 * rho(Q) * tmk0(Q), [0, lam, 10 * lam, 100 * lam, 1, 10, inf]) / (2 * pi**2)
    X = full * 2 * pi**2 / (16 * lam**4 * K1) - (log(1 / (2 * lam)) - mpf(1) / 2)
    d = X - h
    print('   lambda = %s: (E - K0 |psi(0)|^2) gives h + %s' % (mp.nstr(lam, 2), mp.nstr(d, 6)))
    if prev is not None:
        check('the difference falls tenfold with lambda (%s)' % mp.nstr(lam, 2), prev / d, 10, mpf('0.05'))
    prev = d

# 4b. Eq. (ht) on the second model tau = K0/(1 + Q^2)^2 + K1 Q/(1 + Q)^3, x = Q = sqrt(z) = e^(t/2)
low2 = lambda x: -K0 * (2 + x**2) / (1 + x**2)**2 - K1 * (3 + 3 * x + x**2) / (1 + x)**3   # (tau - K0 - K1 x)/x^2
high2 = lambda x: -K0 * (2 + x**2) / (1 + x**2)**2 + K1 / (x * (1 + x)**3)                  # (tau - K0)/x^2
h_b50 = (quad(low2, [0, 1]) + quad(high2, [1, 10, inf])) / K1
# e^(-t/2) [tau - (K0 + K1 x)/(1 + x^2)] = -K0 x/(1 + x^2)^2 - K1 x (3 + 2x + x^2)/((1 + x)^3 (1 + x^2))
f_ht = lambda t: (lambda x: -K0 * x / (1 + x**2)**2
                  - K1 * x * (3 + 2 * x + x**2) / ((1 + x)**3 * (1 + x**2)))(exp(t / 2))
h_ht = (quad(f_ht, [-inf, -20, 0, 20, inf]) - pi * K0) / (2 * K1)
print('4b. second model tau: h = %s from Eq. (b50)' % mp.nstr(h_b50, 15))
check('Eq. (ht) gives the same h', h_ht, h_b50, mpf(10)**-18)

# 5. what it is worth
alpha = 1 / mpf('137.035999177')
print('5. worth of one unit of b50(EH)')
for Z, name in ((14, 'Si'), (6, 'C')):
    Za = Z * alpha
    unit = (alpha / pi)**2 * Za**5
    L = log(1 / Za**2)
    print('   %-2s Z=%d: Delta g = %s per unit (Delta g/g = %s) = %s units of (alpha/pi)^2 (Z alpha)^6;'
          ' b51 L: published %s, corrected %s'
          % (name, Z, mp.nstr(unit, 3), mp.nstr(unit / 2, 3), mp.nstr(1 / Za, 3),
             mp.nstr(b51_pub * L * unit, 3), mp.nstr(b51 * L * unit, 3)))
    if Z == 14:
        shift = (b51 - b51_pub) * L * unit
        print('      the factor 2 adds %s (%s units); Si difference 3.3(1.1)e-10 -> %s(1.1)e-10 = %s sigma;'
              ' Eq. (rest) 54(18) -> %s(18)'
              % (mp.nstr(shift, 3), mp.nstr(shift / (unit * Za), 3), mp.nstr(3.3 - shift * 1e10, 2),
                 mp.nstr((3.3 - shift * 1e10) / 1.1, 2), mp.nstr(54 - shift / (unit * Za), 2)))
    else:
        print('      per unit: %s of the 3e-11 uncertainty of the electron mass' % mp.nstr(unit / 2 / 3e-11, 2))
print('all checks ok' if OK else 'SOME CHECK FAILED')
