"""Additive approximation of Pbar(n,2,p) by rounding to few distinct values (Proposition A3, k2_structure §20).

Lemma L1 (monotone, 1-Lipschitz): 0 <= Pbar(p + d e_j) - Pbar(p) <= d for d >= 0.
  Up: from an optimal law for p, replace X_j by (X_j OR Z) with Z ~ Bernoulli(r) independent of all;
      pairwise independence is kept and S grows by at most 1, only on {Z = 1, X_j = 0}.
  Down: from an optimal law for p + d e_j, replace X_j by (X_j AND W), W ~ Bernoulli(s) independent;
      pairwise independence is kept and S drops by at most 1, only on {X_j = 1, W = 0} (mass d).
Hence for p+ >= p coordinatewise, Pbar(p) <= Pbar(p+) <= Pbar(p) + ||p+ - p||_1.

Rounding: if Pbar(p) < 1 (decided exactly by Theorem C4), then S_1 < 3. Round p_i <= eta up to eta and
p_i > eta up to the next point of the geometric grid eta (1 + delta)^k; the l1 error is at most
n eta + delta S_1 < n eta + 3 delta. With eta = eps/(2n), delta = eps/6 the error is <= eps and p+ has
g = O(log(n/eps)/eps) distinct values, so Pbar(p+) is exactly the group-count LP with
prod (m_t + 1) <= (n + 1)^g states (pwbound.colgen.group_pbar). Time n^{O(log(n/eps)/eps)}:
a quasi-polynomial additive approximation scheme. Float LP here; the statement is exact.
"""
import math

from .colgen import group_pbar


def certainty(p):
    """Theorem C4 (k = 2): Pbar = 1 iff LOO_j >= 2 for every j with p_j < 1."""
    s = sum(p)
    return all(s - v >= 2 for v in p if v < 1)


def round_up(p, eps):
    """(p+, l1 error bound) with p+ >= p on a grid of O(log(n/eps)/eps) values."""
    n = len(p)
    eta, delta = eps / (2 * n), eps / 6
    out = []
    for v in p:
        if v <= 0:
            out.append(0.0)
        elif v <= eta:
            out.append(eta)
        elif v >= 1:
            out.append(1.0)
        else:
            k = math.ceil(math.log(v / eta) / math.log(1 + delta) - 1e-12)
            out.append(min(1.0, eta * (1 + delta) ** k))
    return out, sum(a - b for a, b in zip(out, p))


def approx_pbar(p, eps):
    """Value V with Pbar(p) <= V <= Pbar(p) + eps (k = 2), and the number of distinct rounded values."""
    if certainty(p):
        return 1.0, 0
    q, err = round_up(p, eps)
    assert err <= eps + 1e-12
    vals = sorted(set(q))
    sizes = [q.count(v) for v in vals]
    return group_pbar(vals, sizes), len(vals)
