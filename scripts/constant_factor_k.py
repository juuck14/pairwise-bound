"""Theorem K (k2_structure §23): a closed-form constant-factor approximation of Pbar(n,k,p) for every fixed k.

    V_k(p) = min(1, e2 of p with its k-2 largest entries removed).
    Upper:  Pbar <= V_k  (S >= k forces >= 2 successes among the rest; Markov on C(S_rest, 2)).
            R-N's ordered Boros-Prekopa bound (their Thm 3.1(b), term r = k-2) is also <= V_k.
    Lower:  Pbar >= V_k / (2 k^3 (k-1)).
    Small-mass construction (S1 <= 1): put mass w_A = prod_A p / e_{k-2}(p) on each k-set A (all ones on A),
    fill each pair {i,j} up to p_i p_j, then each single up to p_i, the rest on the empty set. This law is
    pairwise independent with P(S >= k) >= e_k/e_{k-2} >= e2(p minus top k-2)/C(k,2).
    General p: scale by alpha = 1/S1 when S1 < 2k, using monotonicity Pbar(q) <= Pbar(p) for q <= p
    (OR each coordinate of a law for q with an independent coin, Lemma L1), Chernoff for the independent law otherwise.
This script builds the small-mass law in exact rational arithmetic for a few instances and checks it,
then compares with the LP value Pbar for small n.
Run: python -m scripts.constant_factor_k
"""
import itertools
import math
import random
from fractions import Fraction as F


def esym(p, kmax):
    e = [F(1)] + [F(0)] * kmax
    for v in p:
        for r in range(kmax, 0, -1):
            e[r] += e[r - 1] * v
    return e


def e2_without_top(p, j):
    q = sorted(p, reverse=True)[j:]
    s = sum(q, F(0))
    return (s * s - sum((v * v for v in q), F(0))) / 2


def V(p, k):
    return min(F(1), e2_without_top(p, k - 2))


def small_mass_law(p, k):
    """Exact pairwise independent law on {0,1}^n (dict state -> prob), valid when sum(p) <= 1."""
    n = len(p)
    assert sum(p) <= 1
    ek2 = esym(p, k - 2)[k - 2]
    law = {}
    pair_cov = {}
    single_cov = [F(0)] * n
    for A in itertools.combinations(range(n), k):
        w = math.prod((p[i] for i in A), start=F(1)) / ek2
        if w == 0:
            continue
        law[frozenset(A)] = law.get(frozenset(A), F(0)) + w
        for i in A:
            single_cov[i] += w
        for i, j in itertools.combinations(A, 2):
            pair_cov[(i, j)] = pair_cov.get((i, j), F(0)) + w
    for i, j in itertools.combinations(range(n), 2):
        r = p[i] * p[j] - pair_cov.get((i, j), F(0))
        assert r >= 0
        if r:
            law[frozenset((i, j))] = law.get(frozenset((i, j)), F(0)) + r
            single_cov[i] += r
            single_cov[j] += r
    for i in range(n):
        s = p[i] - single_cov[i]
        assert s >= 0
        if s:
            law[frozenset((i,))] = law.get(frozenset((i,)), F(0)) + s
    rest = 1 - sum(law.values(), F(0))
    assert rest >= 0
    law[frozenset()] = law.get(frozenset(), F(0)) + rest
    return law


def check_law(p, k, law):
    n = len(p)
    assert sum(law.values(), F(0)) == 1 and all(v >= 0 for v in law.values())
    for i in range(n):
        assert sum((v for s, v in law.items() if i in s), F(0)) == p[i]
    for i, j in itertools.combinations(range(n), 2):
        assert sum((v for s, v in law.items() if i in s and j in s), F(0)) == p[i] * p[j]
    return sum((v for s, v in law.items() if len(s) >= k), F(0))


def main(lp_check=True):
    rng = random.Random(52)
    ok = True
    print("Theorem K: small-mass construction in exact arithmetic")
    for k in (3, 4, 5):
        for trial in range(3):
            n = rng.randint(k + 1, 9)
            raw = [F(rng.randint(1, 60)) ** rng.choice([1, 2]) for _ in range(n)]
            tot = sum(raw)
            p = [v / tot * F(rng.randint(5, 10), 10) for v in raw]  # sum(p) in [1/2, 1]
            law = small_mass_law(p, k)
            tail = check_law(p, k, law)
            e = esym(p, k)
            lb = e[k] / e[k - 2]
            v = V(p, k)
            good = tail >= lb >= e2_without_top(p, k - 2) / math.comb(k, 2) and v / tail <= math.comb(k, 2)
            line = f"  k={k} n={n}: P(S>=k) of the law = {float(tail):.6f} >= e_k/e_(k-2) = {float(lb):.6f}; V_k = {float(v):.6f}"
            if lp_check and n <= 9:
                import sys
                sys.path.insert(0, "src")
                from pwbound.general import float_tight
                P = float_tight([float(x) for x in p], k)[0]
                good &= float(tail) <= P + 1e-9 and P <= float(v) + 1e-9
                line += f"; LP Pbar = {P:.6f} (<= V_k)"
            ok &= good
            print(line + ("  OK" if good else "  FAIL"))
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
