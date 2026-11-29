"""Propositions P, P_3 and Theorem P for k <= 5 (k2_structure §21). P: for k = 2 and eta = max p_i < 1/2,
    U(p) - 3 eta <= Pbar(n,2,p) <= U(p),   U = min(e2, S1/2, 1).
So the two-moment bound is asymptotically exact for small, possibly unequal, marginals.

Construction for 1 < S1 <= (2 - eta)/(1 + eta) with theta = eta and t = (1 - eta)/S1, gamma = 1 - t:
  - with probability gamma * theta^2: X_i independent Bernoulli(p_i / theta) (a rare independent event that
    carries the fraction gamma of every pair mass p_i p_j but only gamma * theta * p_i of each marginal);
  - pair events {i, j} with probability t p_i p_j;
  - single events {i} with the remaining marginal p_i (1 - gamma theta - t LOO_i) >= 0;
  - the empty set with the rest (>= 0).
P(S >= 2) >= t e2 >= U - 3 eta / 2. Larger S1 follows by monotonicity and Theorem C4 (certainty).
This script builds the law exactly for one rational instance and checks it.
Run: python -m scripts.small_marginals_k2
"""
import itertools
import math
from fractions import Fraction as F


def rare_independent_part(p, theta, mass):
    """{state: prob} of the event 'with probability mass, X_i ~ independent Bernoulli(p_i/theta)'.
    Coordinates with p_i = theta are always 1 and p_i = 0 always 0, so only the others are enumerated."""
    n = len(p)
    q = [v / theta for v in p]
    free = [i for i in range(n) if 0 < q[i] < 1]
    out = {}
    for bits in itertools.product((0, 1), repeat=len(free)):
        x = [1 if q[i] == 1 else 0 for i in range(n)]
        w = mass
        for b, i in zip(bits, free):
            x[i] = b
            w *= q[i] if b else 1 - q[i]
        out[tuple(x)] = out.get(tuple(x), F(0)) + w
    return out


def rare_event_law(p):
    n = len(p)
    eta = max(p)
    s1 = sum(p)
    t = (1 - eta) / s1
    gamma = 1 - t
    eps = gamma * eta * eta
    law = rare_independent_part(p, eta, eps)
    unit = lambda idx: tuple(1 if i in idx else 0 for i in range(n))
    for i, j in itertools.combinations(range(n), 2):
        law[unit((i, j))] = law.get(unit((i, j)), F(0)) + t * p[i] * p[j]
    for i in range(n):
        loo = s1 - p[i]
        s = p[i] * (1 - gamma * eta - t * loo)
        assert s >= 0
        law[unit((i,))] = law.get(unit((i,)), F(0)) + s
    rest = 1 - sum(law.values(), F(0))
    assert rest >= 0
    law[unit(())] = law.get(unit(()), F(0)) + rest
    return law


def check(p, law):
    n = len(p)
    assert sum(law.values(), F(0)) == 1 and min(law.values()) >= 0
    marg = [F(0)] * n
    pair = {}
    for x, w in law.items():
        ones = [i for i in range(n) if x[i]]
        for i in ones:
            marg[i] += w
        for e in itertools.combinations(ones, 2):
            pair[e] = pair.get(e, F(0)) + w
    assert marg == list(p)
    for i, j in itertools.combinations(range(n), 2):
        assert pair.get((i, j), F(0)) == p[i] * p[j]
    return sum((w for x, w in law.items() if sum(x) >= 2), F(0))


def main():
    p = [F(1, 8)] * 6 + [F(3, 32)] * 6  # eta = 1/8, S1 = 21/16 in (1, (2 - eta)/(1 + eta)]
    eta, s1 = max(p), sum(p)
    assert 1 < s1 <= (2 - eta) / (1 + eta)
    e2 = (s1 * s1 - sum(v * v for v in p)) / 2
    U = min(e2, s1 / 2, F(1))
    law = rare_event_law(p)
    tail = check(p, law)
    ok = tail >= U - 3 * eta / 2
    print(f"n = {len(p)}, eta = {eta}, S1 = {s1}: law is pairwise independent; P(S>=2) = {float(tail):.6f}, "
          f"U = {float(U):.6f}, U - 3 eta/2 = {float(U - 3 * eta / 2):.6f}  {'OK' if ok else 'FAIL'}")
    return ok




def k3_band_law(p):
    """k = 3, 2 - 3 eta <= S1 <= 3/(1 + 6 eta): triples (fraction alpha = 2(1-eta)/(S1+eta) of each pair mass),
    a rare independent event (fraction gamma = 1 - alpha, theta = eta), pairs and singles (Proposition P_3)."""
    n = len(p)
    eta, s1 = max(p), sum(p)
    alpha = 2 * (1 - eta) / (s1 + eta)
    gamma = 1 - alpha
    assert 0 <= gamma <= 1
    law = rare_independent_part(p, eta, gamma * eta * eta)
    unit = lambda idx: tuple(1 if i in idx else 0 for i in range(n))
    for A in itertools.combinations(range(n), 3):
        w = alpha * p[A[0]] * p[A[1]] * p[A[2]] / s1
        law[unit(A)] = law.get(unit(A), F(0)) + w
    for i, j in itertools.combinations(range(n), 2):
        r = alpha * p[i] * p[j] * (p[i] + p[j]) / s1
        law[unit((i, j))] = law.get(unit((i, j)), F(0)) + r
    marg = [F(0)] * n
    for x, w in law.items():
        for i in range(n):
            if x[i]:
                marg[i] += w
    for i in range(n):
        s = p[i] - marg[i]
        assert s >= 0
        law[unit((i,))] = law.get(unit((i,)), F(0)) + s
    rest = 1 - sum(law.values(), F(0))
    assert rest >= 0
    law[unit(())] = law.get(unit(()), F(0)) + rest
    return law


def main_k3():
    p = [F(1, 16)] * 28 + [F(1, 32)] * 4  # eta = 1/16, S1 = 15/8 in [2 - 3 eta, 3/(1 + 6 eta)]
    eta, s1 = max(p), sum(p)
    assert 2 - 3 * eta <= s1 <= 3 / (1 + 6 * eta)
    law = k3_band_law(p)
    tail3 = sum((w for x, w in law.items() if sum(x) >= 3), F(0))
    check(p, law)
    ok = tail3 >= s1 / 3 - eta * s1
    print(f"k = 3 band law: n = {len(p)}, eta = {eta}, S1 = {s1}: pairwise independent; P(S>=3) = {float(tail3):.6f} "
          f">= S1/3 - eta S1 = {float(s1 / 3 - eta * s1):.6f}  {'OK' if ok else 'FAIL'}")
    return ok




def esym_f(p, kmax):
    e = [F(1)] + [F(0)] * kmax
    for v in p:
        for r in range(kmax, 0, -1):
            e[r] += e[r - 1] * v
    return e


def k4_low_law(p):
    """k = 4, S1 <= 3 - 10 eta: 4-sets with W = min(e4/e2, B1), B1 = (1 - S1 + e2)/3 (Theorem P, region A; the region-A
    law needs no bound on eta beyond what the single-mass check verifies)."""
    n = len(p)
    s1 = sum(p)
    e = esym_f(p, 4)
    B1 = (1 - s1 + e[2]) / 3
    W = min(e[4] / e[2], B1)
    alpha = W * e[2] / e[4]
    assert 0 <= alpha <= 1
    unit = lambda idx: tuple(1 if i in idx else 0 for i in range(n))
    law = {}
    pair_cov = {}
    for A in itertools.combinations(range(n), 4):
        w = alpha * p[A[0]] * p[A[1]] * p[A[2]] * p[A[3]] / e[2]
        if w:
            law[unit(A)] = w
            for ij in itertools.combinations(A, 2):
                pair_cov[ij] = pair_cov.get(ij, F(0)) + w
    for i, j in itertools.combinations(range(n), 2):
        r = p[i] * p[j] - pair_cov.get((i, j), F(0))
        assert r >= 0
        if r:
            law[unit((i, j))] = r
    marg = [F(0)] * n
    for x, w in law.items():
        for i in range(n):
            if x[i]:
                marg[i] += w
    for i in range(n):
        s = p[i] - marg[i]
        assert s >= 0
        if s:
            law[unit((i,))] = s
    rest = 1 - sum(law.values(), F(0))
    assert rest >= 0
    law[unit(())] = rest
    return law, W, B1, e[2] / 6


def k4_band_check(values, sizes):
    """k = 4 band with sharper k = 4 constants than the general Theorem P (whose band is S1 <= 4/(1 + 33 eta) with
    target S1/4 - 11 eta): 3 - 13 eta <= S1 <= 4/(1 + 18 eta), 4-sets (pair fraction alpha = 3(1-eta)/(S1+10 eta)) +
    rare event, target S1/4 - 6 eta. The band law itself needs no bound on eta (eta <= eta_k is only used in region C).
    Exact symmetric-function evaluation for grouped p (each mass is given by a closed formula)."""
    p = [v for v, m in zip(values, sizes) for _ in range(m)]
    eta, s1 = max(p), sum(p)
    alpha = 3 * (1 - eta) / (s1 + 10 * eta)
    gamma = 1 - alpha
    assert 0 <= gamma <= 1 and 3 - 13 * eta <= s1 <= 4 / (1 + 18 * eta)
    e = esym_f(p, 4)
    W = alpha * e[4] / e[2]
    singles_min = None
    total_pairs = F(0)
    for g, v in enumerate(values):
        rest_minus_i = [values[h] for h in range(len(values)) for _ in range(sizes[h] - (1 if h == g else 0))]
        e_i = esym_f(rest_minus_i, 3)
        cov4 = alpha * v * e_i[3] / e[2]
        pair_i = F(0)
        for h, u in enumerate(values):
            cnt = sizes[h] - (1 if h == g else 0)
            if cnt <= 0:
                continue
            rest_ij = [values[t] for t in range(len(values)) for _ in range(sizes[t] - (1 if t == g else 0) - (1 if t == h else 0))]
            e_ij = esym_f(rest_ij, 2)
            r = v * u - alpha * v * u * e_ij[2] / e[2] - gamma * v * u
            assert r >= 0
            pair_i += cnt * r
            if h >= g:
                total_pairs += r * (sizes[g] * cnt if h > g else sizes[g] * cnt / 2)
        s = v - cov4 - gamma * eta * v - pair_i
        singles_min = s if singles_min is None else min(singles_min, s)
    assert singles_min >= 0
    total = s1 - 3 * W - total_pairs - gamma * eta * (s1 - eta)
    assert total <= 1
    return W, s1 / 4 - 6 * eta, float(singles_min), float(total)


def main_k4():
    p = [F(1, 16)] * 24 + [F(1, 32)] * 16  # eta = 1/16, S1 = 2 (window near S1 = 2)
    law, W, B1, B0 = k4_low_law(p)
    check(p, law)
    tail4 = sum((w for x, w in law.items() if sum(x) >= 4), F(0))
    eta, s1 = max(p), sum(p)
    ok1 = tail4 >= min(B0, B1) - eta * s1 / 3
    print(f"k = 4 region A law: n = {len(p)}, S1 = {s1}: pairwise independent; P(S>=4) = {float(tail4):.6f} >= "
          f"min(e2/6, B1) - eta S1/3 = {float(min(B0, B1) - eta * s1 / 3):.6f}  {'OK' if ok1 else 'FAIL'}")
    values, sizes = [F(1, 64), F(1, 128)], [150, 92]  # eta = 1/64, S1 = 3.06
    W, target, smin, total = k4_band_check(values, sizes)
    ok2 = W >= target
    print(f"k = 4 band (grouped exact formulas): S1 = {float(sum(v * m for v, m in zip(values, sizes))):.4f}: "
          f"W = {float(W):.6f} >= S1/4 - 6 eta = {float(target):.6f}; min single mass {smin:.2e}, total {total:.6f}  "
          f"{'OK' if ok2 else 'FAIL'}")
    return ok1 and ok2




def grouped_masses(values, sizes, k, alpha, gamma, theta):
    """Exact masses of the law 'k-sets (alpha prod p / e_{k-2}) + rare event (gamma, theta) + pairs + singles'
    for grouped p, from symmetric-function formulas. Returns (W, min pair mass, min single mass, total mass)."""
    p = [v for v, m in zip(values, sizes) for _ in range(m)]
    s1 = sum(p)
    e = esym_f(p, k)
    W = alpha * e[k] / e[k - 2]
    G = len(values)
    def minus(*gs):
        out = []
        for h in range(G):
            out += [values[h]] * (sizes[h] - sum(1 for g in gs if g == h))
        return out
    rmin, smin, R = None, None, F(0)
    for g in range(G):
        if sizes[g] == 0:
            continue
        v = values[g]
        cov_i = alpha * v * esym_f(minus(g), k - 1)[k - 1] / e[k - 2]
        pair_i = F(0)
        for h in range(G):
            cnt = sizes[h] - (1 if h == g else 0)
            if cnt <= 0:
                continue
            u = values[h]
            r = v * u - alpha * v * u * esym_f(minus(g, h), k - 2)[k - 2] / e[k - 2] - gamma * v * u
            rmin = r if rmin is None else min(rmin, r)
            pair_i += cnt * r
            if h > g:
                R += r * sizes[g] * cnt
            elif h == g:
                R += r * sizes[g] * cnt / 2
        s = v - cov_i - gamma * theta * v - pair_i
        smin = s if smin is None else min(smin, s)
    total = s1 - (k - 1) * W - R - gamma * theta * (s1 - theta)
    return W, rmin, smin, total


def check_pk_regions(k, values, sizes):
    """Theorem P (k <= 5): region A (W = min(e_k/e_{k-2}, B1), no rare event) or region B, exact."""
    p = [v for v, m in zip(values, sizes) for _ in range(m)]
    eta, s1 = max(p), sum(p)
    e = esym_f(p, k)
    B0 = e[2] / math.comb(k, 2)
    B1 = (1 - s1 + e[2]) / math.comb(k - 1, 2)
    if s1 <= k - 1 - (k - 2) * (2 * k - 3) * eta:
        W0 = min(e[k] / e[k - 2], B1)
        alpha = W0 * e[k - 2] / e[k]
        W, rmin, smin, total = grouped_masses(values, sizes, k, alpha, F(0), eta)
        target, region = min(B0, B1) - (k - 2) * eta * s1 / math.comb(k, 2), "A"
    else:
        alpha = (k - 1) * (1 - eta) / (s1 + (k - 2) * (2 * k - 3) * eta)
        assert alpha <= 1 and s1 <= k / (1 + (k - 1) * (4 * k - 5) * eta)
        W, rmin, smin, total = grouped_masses(values, sizes, k, alpha, 1 - alpha, eta)
        target, region = s1 / k - (4 * k - 5) * eta, "B"
    ok = rmin >= 0 and smin >= 0 and total <= 1 and W >= target
    return ok, region, float(s1), float(W), float(target), float(smin), float(total)


def main_k5():
    ok = True
    # k = 3, 4 inside Theorem P's hypothesis eta <= 1/((k-1)^2 (4k-5)) (regions A and B with the general constants)
    for k, values, sizes in [(3, [F(1, 32), F(1, 64)], [40, 40]), (3, [F(1, 32), F(1, 64)], [56, 12]),
                             (4, [F(1, 100), F(1, 200)], [200, 180]), (4, [F(1, 100), F(1, 200)], [280, 30])]:
        res = check_pk_regions(k, values, sizes)
        ok &= res[0]
        print(f"k = {k} region {res[1]} (grouped exact, eta <= eta_k): S1 = {res[2]:.4f}, W = {res[3]:.6f} >= target "
              f"{res[4]:.6f}, min single {res[5]:.2e}, total {res[6]:.4f}  {'OK' if res[0] else 'FAIL'}")
    for values, sizes in [([F(1, 256), F(1, 512)], [500, 500]), ([F(1, 256), F(1, 640)], [700, 630]),
                          ([F(1, 256), F(1, 512)], [800, 330]), ([F(1, 256), F(1, 512)], [800, 440])]:
        res = check_pk_regions(5, values, sizes)
        ok &= res[0]
        print(f"k = 5 region {res[1]} (grouped exact): S1 = {res[2]:.4f}, W = {res[3]:.6f} >= target {res[4]:.6f}, "
              f"min single {res[5]:.2e}, total {res[6]:.4f}  {'OK' if res[0] else 'FAIL'}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if (main() and main_k3() and main_k4() and main_k5()) else 1)
