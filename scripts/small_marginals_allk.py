"""Theorem P-infinity (k2_structure §21): realise the slack-constrained BP target beta_tau with m-set packings,
pair events, single events and a rare independent event, for grouped p, with exact symmetric-function formulas.
Checks: every pair and single mass >= 0, total <= 1, and P(S >= k) >= W_k close to beta.
Run: python -m scripts.small_marginals_allk  (about 10 s)
"""
import sys, math
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from scripts.small_marginals_k2 import esym_f

def beta_tau(k, lam, e2, tau):
    K = k; m = np.arange(K + 1)
    c = np.concatenate([-(m >= k).astype(float), [0.0]])
    A = np.vstack([np.concatenate([np.ones(K + 1), [0]]), np.concatenate([m, [0]]), np.concatenate([m * (m - 1) / 2, [1]])])
    bounds = [(tau if i in (0, 1) else 0, None) for i in range(K + 1)] + [(0, None)]
    r = linprog(c, A_eq=A, b_eq=[1, lam, e2], bounds=bounds, method='highs')
    return -r.fun, r.x

def check(k, values, sizes, tau):
    p = [v for v, mm in zip(values, sizes) for _ in range(mm)]
    eta, s1 = max(p), sum(p)
    e = esym_f(p, k)
    e2 = e[2]
    val0, _ = beta_tau(k, float(s1), float(e2), 0.0)
    val, x = beta_tau(k, float(s1), float(e2), tau)
    pi = [F(v).limit_denominator(10**12) for v in x[:k + 1]]
    # alphas: m >= 2 pair-budget fractions; top rho -> rare event gamma
    alpha = {mm: math.comb(mm, 2) * pi[mm] / e2 for mm in range(2, k + 1)}
    gamma = 1 - sum(alpha.values())
    assert gamma >= -F(1, 10**9)
    gamma = max(gamma, F(0))
    G = len(values)
    def minus(*gs):
        out = []
        for h in range(G):
            out += [values[h]] * (sizes[h] - sum(1 for g in gs if g == h))
        return out
    Wk = alpha[k] * e[k] / e[k - 2]
    W = {mm: alpha[mm] * esym_f(p, mm)[mm] / esym_f(p, mm - 2)[mm - 2] for mm in range(3, k + 1)}
    smin = None; R = F(0)
    for g in range(G):
        v = values[g]
        cov = sum(alpha[mm] * v * esym_f(minus(g), mm - 1)[mm - 1] / esym_f(p, mm - 2)[mm - 2] for mm in range(3, k + 1))
        pair_i = F(0)
        for h in range(G):
            cnt = sizes[h] - (1 if h == g else 0)
            if cnt <= 0: continue
            u = values[h]
            covp = sum(alpha[mm] * v * u * esym_f(minus(g, h), mm - 2)[mm - 2] / esym_f(p, mm - 2)[mm - 2] for mm in range(3, k + 1))
            r = v * u - covp - gamma * v * u
            assert r >= 0
            pair_i += cnt * r
            R += r * sizes[g] * cnt if h > g else (r * sizes[g] * cnt / 2 if h == g else 0)
        s = v - cov - gamma * eta * v - pair_i
        smin = s if smin is None else min(smin, s)
    total = sum(W.values()) + gamma * eta * eta + R + (s1 - sum(mm * W[mm] for mm in W) - 2 * R - gamma * eta * s1)
    ok = smin >= 0 and total <= 1
    print(f"k={k} S1={float(s1):.4f} eta={float(eta):.5f} tau={tau}: beta={val0:.5f}, beta_tau={val:.5f}, "
          f"P(S>=k) >= W_k = {float(Wk):.5f}; min single {float(smin):.3e}; total {float(total):.5f}; "
          f"support {[ (i, round(float(pi[i]),4)) for i in range(k+1) if pi[i] > 1e-9]}, top gamma {float(gamma):.4f}  {'OK' if ok else 'FAIL'}")
    return ok



def main():
    # tau = k(4k - 6) eta, the requirement in the proof
    return check(6, [F(1, 8000), F(1, 16000)], [14000, 28000], 6 * 18 / 8000)


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
