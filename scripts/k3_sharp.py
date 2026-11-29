"""Theorem K3 (notes/proofs/k3.md): V_3(p) <= c3 * Pbar(n,3,p) for all p; certified for c3 = 3.03 (threshold 0.23) and
c3 = 3.01 and c3 = 3 (threshold 0.24; 3 is sharp). c3 = 3 additionally needs the integrality lower bound on E.

Same induction and box variables as scripts/k3_proof.py (certified constant 3.1), with these changes:
  - the decomposition threshold of (K5) is K3_E3 percent (23: C63(e); 24: C63(f); scripts/e3_single_j.py) instead of 0.21;
  - exact certificate on the Poisson face: if Theorem S applies to p itself with theta = 1, then 3 Pbar_3(p) >= e2(p) >= V_3(p);
  - structured e3 lower bounds: e3(p) = b E + e3(R) >= b E + m E_R and e3(R) >= m E_R;
  - extended small mass: if e2 >= S(S-1) and e2 >= 1.5(S-1), the theta = 1 triple packing is valid and Pbar_3 >= e3/S >= E/3;
  - Theorem S on p with its largest entry lowered to b' = min(b, c mu/(1-c)) (OR-monotonicity; V_3 does not involve b);
  - integrality lower bound E >= k m (2 mu - (k+1) m)/2 (R has entries <= m summing to mu);
  - the constant c3 >= 3 is read from K3_C3 (multiply by the float below c3, divide by the float above c3).
Analytic outside the box range [0.66, 6.7]: mu < 1 - 1/c3 (then S1 <= 1, or b > 1 - mu > 1/c3 and the scaling certificate)
and mu above the root of 2 c3 mu(mu-1) = 3(mu+2)^2 (packing with theta = 2/(S+b)): 6.5049 for 3.03, 6.5716 for 3.01, 6.6056 for 3.
Run: python -m scripts.k3_sharp mu0 mu1  for (mu0, mu1) in [0.66,1.2], [1.2,1.6], [1.6,2.4], [2.4,6.7]
     (defaults: c3 = 3, threshold 0.24 -> the sharp theorem; about 2 minutes in total).
Earlier certified versions, whose box counts reproduce at these commits: K3_C3=3.03 K3_E3=23 (git 2e721e3),
K3_C3=3.01 K3_E3=24 (git 6be0b07). See results/k3_branch_and_bound.txt.
"""
import numpy as np, time, sys
from scripts.c49_proof import I, imin, imax, dn, up
from scripts.k3_proof import RHI, THETAS

import os
# constant to certify (decimal string, env K3_C3; default 3 = sharp). Multiply by a float <= c3, divide (induction hypothesis) by a float >= c3.
C3_STR = os.environ.get("K3_C3", "3.0")
_f = float(C3_STR)
from fractions import Fraction as _Fr
assert _Fr(C3_STR) >= 3, "the small-mass and Poisson-face certificates need c3 >= 3"
C3MUL = _f if C3_STR in ("3", "3.0") else float(np.nextafter(_f, -np.inf))
C3DIV = _f if C3_STR in ("3", "3.0") else float(np.nextafter(_f, np.inf))
# decomposition threshold E3C_NUM/100 (env K3_E3, default 24 = C63(f); 23 = C63(e));
# exact integers in the test mx*100 <= S*E3C_NUM
E3C_NUM, E3C_DEN = float(int(os.environ.get("K3_E3", "24"))), 100.0
assert E3C_NUM in (23.0, 24.0), "only the thresholds 0.23 (C63(e)) and 0.24 (C63(f)) are proved"


def pk(S, e2, Etop, mx, e3s=None):
    """triple-packing lower bound (as in k3_proof.pk), with an optional extra lower bound e3s of e3(q) (unscaled)"""
    THREE = I(np.full_like(S.lo, 3.0))
    best = np.zeros_like(S.lo)
    P2 = imax(S * S - e2 * 2.0, 0.0)
    for th in THETAS:
        t = float(th)
        St = S * t; E2 = e2 * (t * t); Q2 = P2 * (t * t); M = mx * t
        if (St.lo <= 0).all():
            continue
        Spos = I(np.maximum(St.lo, 1e-300), np.maximum(St.hi, 1e-300))
        sing = St - St * St + E2
        e3hi = (St * E2 * 3.0 - St * St * St + M * Q2) / THREE
        tot = St - E2 + e3hi / Spos
        e3lo = imax(St * (Etop * (t * t)) / THREE, (St * E2 * 3.0 - St * St * St + Q2 * Q2 / Spos) / THREE)
        if e3s is not None:
            e3lo = imax(e3lo, e3s * (t * t * t))       # theta = j/1024, so t^3 is exact
        val = e3lo / Spos
        ok = (sing.lo >= 1e-12) & (tot.hi <= 1 - 1e-12) & (St.lo > 0)
        best = np.where(ok, np.maximum(best, val.lo), best)
    return best


def okE(S, mx):
    return (mx * E3C_DEN - S * E3C_NUM).hi <= 0


def thS(S, e2, mx):
    """Theorem S + C63(e)/(f): max <= c S (c = E3C_NUM/100), theta S <= 2, 1 - theta S + 2 theta^2 e2/3 >= 0  =>  Pbar_3 >= theta^2 e2/3"""
    best = np.zeros_like(S.lo)
    ok0 = okE(S, mx)
    THREE = I(np.full_like(S.lo, 3.0))
    for th in THETAS:
        t = float(th); St = S * t; E2 = e2 * (t * t)
        cond = (1.0 - St + E2 * 2.0 / THREE)
        ok = ok0 & (St.hi <= 2.0) & (cond.lo >= 1e-12)
        best = np.where(ok, np.maximum(best, (E2 / THREE).lo), best)
    return best


def thS_reduced(mu, E, m, b):
    """OR-monotonicity + Theorem S on p' = p with its largest entry b lowered to b' = min(b, K mu), K <= c/(1-c):
    then b' <= c (b' + mu) by construction, and if also m <= c (b' + mu) the decomposition applies to p'.
    Pbar_3(p) >= Pbar_3(p') >= theta^2 e2(p')/3 with e2(p') = E + b' mu, while V_3(p) = min(1, E) does not involve b."""
    Klo = (I(np.full_like(mu.lo, E3C_NUM)) / I(np.full_like(mu.lo, E3C_DEN - E3C_NUM))).lo   # <= c/(1-c)
    bp = imin(b, mu * Klo)
    S = bp + mu; e2 = E + bp * mu
    ok0 = (m * E3C_DEN - S * E3C_NUM).hi <= 0
    best = np.zeros_like(mu.lo)
    THREE = I(np.full_like(mu.lo, 3.0))
    for th in THETAS:
        t = float(th); St = S * t; E2 = e2 * (t * t)
        cond = (1.0 - St + E2 * 2.0 / THREE)
        ok = ok0 & (St.hi <= 2.0) & (cond.lo >= 1e-12)
        best = np.where(ok, np.maximum(best, (E2 / THREE).lo), best)
    return best


def G3_lower(mu, w, v, t):
    one = I(np.ones_like(mu.lo))
    m = w * imin(mu, 1.0); b = m + (one - m) * v
    E = (mu - m) * (mu + t * m) * 0.5
    # integrality: R has entries <= m summing to mu, so sum q^2 <= k m^2 + (mu - k m)^2 for every integer k >= 0,
    # i.e. E = e2(R) >= k m (2 mu - (k+1) m)/2; raise the lower end of E (k near mu/m, chosen at the box centre)
    k0 = np.floor(((mu.lo + mu.hi) / 2) / np.maximum((m.lo + m.hi) / 2, 1e-300))
    for dk in (-1.0, 0.0, 1.0):
        kk = np.clip(k0 + dk, 0.0, 2.0 ** 40)   # kk + 1 exact; any integer k >= 0 gives a valid bound
        cut = (m * kk * (mu * 2.0 - m * (kk + 1.0)) * 0.5).lo
        E = I(np.maximum(E.lo, cut), E.hi)
    infeasible = E.lo > E.hi
    E = I(np.minimum(E.lo, E.hi), E.hi)
    V3p = imin(E, one)
    UR = imin(E, mu * 0.5, one)
    mx1 = imax(mu, 1.0)
    P2R = imax(UR / I(np.full_like(mu.lo, RHI)), E / (mx1 * mx1))
    ER = imax(E - m * (mu - m), 0.0); V3R = imin(ER, one)
    e3R = m * ER                                   # e3(R) >= m e2(R minus m)
    P3R_lo = np.maximum.reduce([(V3R / I(np.full_like(mu.lo, C3DIV))).lo, pk(mu, E, ER, m, e3R), thS(mu, E, m)])
    branch = dn((b * P2R).lo + ((one - b) * I(P3R_lo, P3R_lo)).lo)
    S1 = b + mu; e2 = E + b * mu
    e3p = b * E + e3R                              # e3(p) = b e2(R) + e3(R)
    top = np.maximum.reduce([pk(S1, e2, E, b, e3p), thS(S1, e2, b), thS_reduced(mu, E, m, b)])
    LB = np.maximum(branch, top)
    g = dn(dn(C3MUL * LB) - V3p.hi)
    # certificate 2 (E -> 0): LB >= b E / max(1,mu)^2 and V3 <= E, so G3 >= E (3b - max(1,mu)^2)/max(1,mu)^2
    cert = ((b * C3MUL) - mx1 * mx1).lo >= 0
    # small mass (analytic, Theorem K): S1 <= 1 gives Pbar_3 >= e3/e1 >= E/3 (and c3 >= 3)
    cert = cert | (S1.hi <= 1.0)
    # extended small mass (analytic): the theta = 1 triple packing is valid when S - S^2 + e2 >= 0 (singles) and
    # S - e2 + e3/S <= 1 (total), and e3 <= S e2/3 makes the latter hold when e2 >= 1.5 (S - 1); its value is
    # e3/S >= E/3 because 3 e3 = sum_i p_i e2(p_-i) >= S e2(p minus max) (e2(p_-i) >= e2(p_-max) since p_i + b <= S).
    cert = cert | (((e2 - S1 * (S1 - 1.0)).lo >= 0) & ((e2 - (S1 - 1.0) * 1.5).lo >= 0))
    # Poisson face (exact): Theorem S with theta = 1 applies to p, so 3 Pbar_3(p) >= e2(p) = E + b mu >= E >= V3(p)
    cond1 = 1.0 - S1 + e2 * 2.0 / I(np.full_like(mu.lo, 3.0))
    cert = cert | (okE(S1, b) & (S1.hi <= 2.0) & (cond1.lo >= 1e-12))
    cert = cert | infeasible          # no vector has these statistics
    return np.where(cert, np.maximum(g, 0.0), g)


def run(mu0, mu1, batch=100_000, maxdepth=60, verbose=False):
    t0 = time.time()
    g = np.linspace(mu0, mu1, 25); u = np.linspace(0, 1, 5)
    B = np.array([[g[i], g[i + 1], u[j], u[j + 1], u[k], u[k + 1], u[l], u[l + 1]] for i in range(24) for j in range(4) for k in range(4) for l in range(4)])
    depth = np.zeros(len(B), int); total = 0; it = 0; maxd = 0
    while len(B):
        take = B[-batch:]; dt = depth[-batch:]; B = B[:-batch] if len(B) > batch else B[:0]; depth = depth[:-batch] if len(depth) > batch else depth[:0]
        it += 1
        gl = G3_lower(I(take[:, 0], take[:, 1]), I(take[:, 2], take[:, 3]), I(take[:, 4], take[:, 5]), I(take[:, 6], take[:, 7]))
        ok = gl >= 0; total += ok.sum(); bad = take[~ok]; bd = dt[~ok]
        if len(bad):
            if bd.max() > maxdepth:
                i = int(np.argmax(bd)); print('FAIL', bad[i], gl[~ok][i], flush=True); return False
            maxd = max(maxd, bd.max() + 1)
            wid = np.stack([(bad[:, 1] - bad[:, 0]) / 4, bad[:, 3] - bad[:, 2], bad[:, 5] - bad[:, 4], bad[:, 7] - bad[:, 6]], 1)
            k = np.argmax(wid, 1); lo = bad.copy(); hi = bad.copy()
            for kk in range(4):
                sel = k == kk; mid = (bad[sel, 2 * kk] + bad[sel, 2 * kk + 1]) / 2
                lo[sel, 2 * kk + 1] = mid; hi[sel, 2 * kk] = mid
            B = np.concatenate([B, lo, hi]); depth = np.concatenate([depth, bd + 1, bd + 1])
        if it % 100 == 0 and verbose:
            print(f'  it {it}: certified {total}, queue {len(B)}, depth {maxd}, mu_lo_pending {B[:,0].min() if len(B) else mu1:.4f}, {time.time()-t0:.0f}s', flush=True)
    print(f'c3={C3_STR}, E3 threshold {E3C_NUM/E3C_DEN}, mu in [{mu0},{mu1}]: certified {total} boxes, max depth {maxd}, {time.time()-t0:.0f}s', flush=True)
    return True


def main():
    ok = all(run(a, b) for a, b in [(0.66, 1.2), (1.2, 1.6), (1.6, 2.4), (2.4, 6.7)])
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    if len(sys.argv) == 3:
        raise SystemExit(0 if run(float(sys.argv[1]), float(sys.argv[2]), verbose=True) else 1)
    raise SystemExit(0 if main() else 1)
