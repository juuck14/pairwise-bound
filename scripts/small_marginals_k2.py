"""Proposition P (k2_structure §21): for k = 2 and eta = max p_i < 1/2,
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


def rare_event_law(p):
    n = len(p)
    eta = max(p)
    s1 = sum(p)
    t = (1 - eta) / s1
    gamma = 1 - t
    eps = gamma * eta * eta
    law = {}
    q = [v / eta for v in p]
    for bits in itertools.product((0, 1), repeat=n):
        w = eps
        for b, v in zip(bits, q):
            w *= v if b else 1 - v
        if w:
            law[bits] = law.get(bits, F(0)) + w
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
    for i in range(n):
        assert sum((w for x, w in law.items() if x[i]), F(0)) == p[i]
    for i, j in itertools.combinations(range(n), 2):
        assert sum((w for x, w in law.items() if x[i] and x[j]), F(0)) == p[i] * p[j]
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


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
