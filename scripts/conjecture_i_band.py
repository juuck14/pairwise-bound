"""Computer-assisted steps of Conjecture I in the band 1 < S1 < 2 (k2_structure §22, Theorem I).

Conjecture I: for independent Bernoulli(p_i) with sum S, P(S >= 2) >= c min(e2, S1/2, 1), c = 2(e-2)/e.
The proof in §22 reduces the last open case (1 < S1 < 2, no p_i = 1, minimiser on the kink e2 = S1/2)
to the one-parameter families "one coordinate x + m coordinates y" with mu = m y in (1/2, 1] and
    x = x_m(mu) = mu (1 - mu (m - 1)/m) / (2 mu - 1),
and needs
    G_m(mu) = 1 - (1 - mu/m)^(m-1) (1 - mu/m + (1 - x) mu) - c (x + mu)/2 >= 0   on [mu_lo(m), 1],
where mu_lo(m) is the root of (1 - 1/m) mu^2 + mu - 1 = 0 (the point where x_m = 1).
For m >= 8 this follows from the analytic bound G_m >= 0.0688/m - (e^{1/(2m^2)} - 1) > 0. This script
  (1) proves G_m > 0 for m = 2..7 exactly: (2 mu - 1) G_m is a polynomial with rational coefficients once c
      is replaced by a rational upper bound (G_m decreases in c); Sturm root counting shows no root on
      [r_m, 1] with r_m <= mu_lo(m) rational, and the value at mu = 1 is positive;
  (2) checks the numerical constants of the analytic steps in interval arithmetic (mpmath.iv);
  (3) re-scans the families numerically as a sanity check.
Run: python -m scripts.conjecture_i_band
"""
import math
from fractions import Fraction

import mpmath
import sympy as sp

# e < E_UP, so c = 2 - 4/e < C_UP (c increases with e)
E_UP = Fraction(2718281828459046, 10**15)
C_UP = 2 - 4 / E_UP


def exact_small_m(m):
    mu = sp.symbols("mu")
    c = sp.Rational(C_UP.numerator, C_UP.denominator)
    two = 2 * mu - 1
    x_num = mu * (1 - mu * sp.Rational(m - 1, m))  # (2 mu - 1) x
    one_minus_x_num = two - x_num  # (2 mu - 1)(1 - x)
    y = mu / m
    poly = sp.expand(two - (1 - y) ** (m - 1) * ((1 - y) * two + one_minus_x_num * mu) - c * (x_num + mu * two) / 2)
    P = sp.Poly(poly, mu)
    mu_lo = (-1 + math.sqrt(1 + 4 * (m - 1) / m)) / (2 * (m - 1) / m)
    r = sp.Rational(math.floor(mu_lo * 10**6), 10**6)
    roots = P.count_roots(r, 1)
    at1 = P.eval(1)
    return r, roots, at1


def interval_constants():
    iv = mpmath.iv
    iv.dps = 40
    e = iv.e
    c = 2 - 4 / e
    mu0 = (iv.sqrt(5) - 1) / 2
    out = {}
    # K'(mu0) = 2 + e^{-mu0}(mu0^3 - 2 mu0^2 - mu0 - 2) - c mu0 < 0
    out["K'(mu0) < 0"] = 2 + iv.exp(-mu0) * (mu0**3 - 2 * mu0**2 - mu0 - 2) - c * mu0
    # cubic mu^3 - 8 mu^2 + 13 mu - 4 > 0 at mu0 (it increases on [mu0, 1])
    out["cubic(mu0) > 0"] = mu0**3 - 8 * mu0**2 + 13 * mu0 - 4
    # K(1) = 1 - 2/e - c/2 = 0 and K'(1) = 2 - 4/e - c = 0 (exact identities; shown as intervals around 0)
    out["K(1) = 0"] = 1 - 2 / e - c / 2
    out["K'(1) = 0"] = 2 - 4 / e - c
    # slope of the twin slack in x: mu e^{-mu} - c/2 >= mu0 e^{-mu0} - c/2 > 0.0688
    out["slope(mu0) - 0.0688 > 0"] = mu0 * iv.exp(-mu0) - c / 2 - iv.mpf("0.0688")
    # m >= 8: 0.0688/m - (e^{1/(2m^2)} - 1) >= 0.0688/m - e^{1/128}/(2 m^2) > 0 iff m > e^{1/128}/(2*0.0688)
    out["8 - e^{1/128}/(2*0.0688) > 0"] = 8 - iv.exp(iv.mpf(1) / 128) / (2 * iv.mpf("0.0688"))
    # Case 2: u(2) - u(1) > 0 with u(l) = P(Poi(l) >= 2)/l, u(1) = c/2
    out["u(2) - u(1) > 0"] = (1 - 3 * iv.exp(-2)) / 2 - (1 - 2 / e)
    # w(l) = 1 + l + l^2 - e^l: w(1) > 0 > w(2)
    out["w(1) > 0"] = 3 - e
    out["-w(2) > 0"] = iv.exp(2) - 7
    # Case 1: 1 - 1/(4k) >= e - 2 for k >= 1
    out["3/4 - (e - 2) > 0"] = iv.mpf(3) / 4 - (e - 2)
    return out


def numeric_scan():
    c = 2 * (math.e - 2) / math.e
    worst = (math.inf, None)
    for m in list(range(2, 400)) + [10**3, 10**4, 10**5]:
        lo = (-1 + math.sqrt(1 + 4 * (m - 1) / m)) / (2 * (m - 1) / m)
        for i in range(2001):
            mu = lo + (1 - lo) * i / 2000
            y = mu / m
            x = mu * (1 - mu * (m - 1) / m) / (2 * mu - 1)
            G = 1 - (1 - y) ** (m - 1) * (1 - y + (1 - x) * mu) - c * (x + mu) / 2
            if m * G < worst[0]:
                worst = (m * G, (m, mu))
    return worst


def main():
    print("Conjecture I, band 1 < S1 < 2: computer-assisted steps (k2_structure §22, Theorem I)")
    print(f"rational upper bound for c: {float(C_UP):.18f}  (c = {2 - 4 / math.e:.18f})")
    ok = True
    for m in range(2, 8):
        r, roots, at1 = exact_small_m(m)
        good = roots == 0 and at1 > 0
        ok &= good
        print(f"  m = {m}: (2mu-1) G_m has {roots} roots on [{r}, 1], value at 1 = {float(at1):.6f}  {'OK' if good else 'FAIL'}")
    print("interval checks (each interval must be > 0, or contain 0 for the identities):")
    for name, val in interval_constants().items():
        lo, hi = float(val.a), float(val.b)
        if "= 0" in name:
            good = lo <= 0 <= hi
        elif "< 0" in name and ">" not in name:
            good = hi < 0
        else:
            good = lo > 0
        ok &= good
        print(f"  {name:32s} [{lo:+.12e}, {hi:+.12e}]  {'OK' if good else 'FAIL'}")
    w, where = numeric_scan()
    print(f"numeric sanity scan: min m * G_m = {w:.6f} at (m, mu) = ({where[0]}, {where[1]:.6f})  (> 0 expected)")
    ok &= w > 0
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
