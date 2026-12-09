#!/usr/bin/env python3
"""Exact (rational) checks of the elementary identities used in the paper.

Standard library only.  Usage:  python3 exact_checks.py [output.json]
Checks:
  * p(1-p)^6 at p = 1/2 equals 1/128                          (Section 2)
  * phi(p) = p - 3p^2 + 2p^3 satisfies phi(1/2+t) = -t/2 + 2t^3,
    phi'(1/2) = -1/2, phi''(1/2) = 0, phi''' = 12               (Section 2)
  * exponents 2+alpha = 4/3, 2-alpha = 8/3 = 2 nu, nu = 4/3,
    and L^{-2} |t|^{-3} = |t|^{-1/3}                            (Sections 1-3)
  * int_0^1 (1-s)^2/2 * s^a ds = 1/((a+1)(a+2)(a+3)); = 27/80 at a = -1/3,
    and <= 27/28 for -2/3 <= a <= -1/3                          (Proposition 3.3)
  * sum_{j>=0} C^{1+j}/j! = C e^C, and the Taylor-coefficient bounds of
    Section 5 have j-th roots tending to 0                      (Theorem 5.1)
"""
import json, math, sys
from fractions import Fraction as F

def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out

def poly_compose_shift(c, h):
    """coefficients of q(t) = c(h + t), c given as list of coefficients."""
    out = [F(0)]
    power = [F(1)]
    for k, ck in enumerate(c):
        term = [ck * x for x in power]
        if len(term) > len(out):
            out += [F(0)] * (len(term) - len(out))
        for i, x in enumerate(term):
            out[i] += x
        power = poly_mul(power, [h, F(1)])
    return out

def deriv(c):
    return [k * c[k] for k in range(1, len(c))]

def ev(c, x):
    return sum(ck * x ** k for k, ck in enumerate(c))

res = {}
half = F(1, 2)
res["isolated_site_at_half"] = str(half * (1 - half) ** 6)
assert half * (1 - half) ** 6 == F(1, 128)

phi = [F(0), F(1), F(-3), F(2)]
shifted = poly_compose_shift(phi, half)
while shifted and shifted[-1] == 0:
    shifted.pop()
res["phi(1/2+t)_coefficients_t^0..t^3"] = [str(x) for x in shifted]
assert shifted == [F(0), F(-1, 2), F(0), F(2)]
d1, d2, d3 = deriv(phi), deriv(deriv(phi)), deriv(deriv(deriv(phi)))
res["phi'(1/2)"] = str(ev(d1, half)); res["phi''(1/2)"] = str(ev(d2, half)); res["phi'''"] = str(ev(d3, half))
assert ev(d1, half) == F(-1, 2) and ev(d2, half) == 0 and ev(d3, 0) == 12
res["kappa'(1/2)=phi'(1/2)/2"] = str(ev(d1, half) / 2)
# phi(p) = p(1-p)(1-2p)
assert poly_mul(poly_mul([F(0), F(1)], [F(1), F(-1)]), [F(1), F(-2)]) == phi

alpha = F(-2, 3)
# Kesten's relation |t| L^2 pi_4(L) ~ 1 with pi_4(L) = L^{-5/4} gives |t| L^{3/4} ~ 1, i.e. L = |t|^{-nu}
nu = F(1) / (2 - F(5, 4))
res["2+alpha"] = str(2 + alpha); res["2-alpha"] = str(2 - alpha); res["nu"] = str(nu); res["2nu"] = str(2 * nu)
assert 2 + alpha == F(4, 3) and 2 - alpha == F(8, 3) == 2 * nu and nu == F(4, 3)
res["exponent_of_L^-2|t|^-3"] = str(2 * nu - 3)
assert 2 * nu - 3 == F(-1, 3)

def beta_const(a):
    return 1 / ((a + 1) * (a + 2) * (a + 3))
res["taylor_constant_a=-1/3"] = str(beta_const(F(-1, 3)))
assert beta_const(F(-1, 3)) == F(27, 80)
assert beta_const(F(-2, 3)) == F(27, 28)
# numerical quadrature check of int_0^1 (1-s)^2/2 s^a ds with s = u^3 (removes the singularity)
def quad(a, n=200000):
    tot = 0.0
    for i in range(n):
        u = (i + 0.5) / n
        s = u ** 3
        tot += (1 - s) ** 2 / 2 * s ** a * 3 * u ** 2
    return tot / n
q = quad(-1 / 3)
res["taylor_constant_quadrature"] = q
assert abs(q - 27 / 80) < 1e-8

# Theorem 5.1: sum_{j>=0} C^{1+j}/j! = C e^C
chk = {}
for C in (1.0, 2.0, 10.0, 50.0):
    s = sum(math.exp((1 + j) * math.log(C) - math.lgamma(j + 1)) for j in range(400))
    chk[str(C)] = [s, C * math.exp(C)]
    assert abs(s / (C * math.exp(C)) - 1) < 1e-12
res["sum_C^(1+j)/j!_vs_Ce^C"] = chk
# root test for |a_j| <= C^{j-2} delta^{-j} / j!  (log-scale, via lgamma)
roots = {}
for C, delta in ((10.0, 1e-3), (1e3, 1e-6)):
    row = []
    for j in (10, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7):
        log_aj = (j - 2) * math.log(C) - j * math.log(delta) - math.lgamma(j + 1)
        row.append([j, math.exp(log_aj / j), math.e * C / (delta * j)])
    roots[f"C={C},delta={delta}"] = row
    assert row[-1][1] < row[-2][1] < row[-3][1]
res["root_test_[j, |a_j|^(1/j), eC/(delta j)]"] = roots

out = sys.argv[1] if len(sys.argv) > 1 else None
txt = json.dumps(res, indent=1)
if out:
    open(out, "w").write(txt + "\n")
print(txt)
print("all exact checks passed")
