"""Propositions P and P_3 (k2_structure §21). P: for k = 2 and eta = max p_i < 1/2,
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


if __name__ == "__main__":
    raise SystemExit(0 if (main() and main_k3()) else 1)
