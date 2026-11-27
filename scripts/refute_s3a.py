"""Exact (rational) refutation of hypothesis S3a at a point made of exactly equal groups.

    python -m scripts.refute_s3a                                  # n = 14 point of claims C39 (~3 s)
    python -m scripts.refute_s3a 0.002347,0.00873,0.0177,0.3695 1,11,9,3   # n = 24 point (~1 h)
    python -m scripts.refute_s3a 0.003,0.0075,0.01875,0.35 3,5,3,3 3 2   # family F(3,2), claims C41

Lower bound on Pbar (exact): the group-count LP is solved on its HiGHS support with exact rationals.
Its weights are >= 0 and its count moments are the ones pairwise independence fixes, so the
symmetrised law (uniform within each group) is pairwise independent with marginals p and
P(S >= 2) = L. Hence Pbar >= L.

Upper bound on the S3a LP (exact): the float dual of the S3a column generation is pinned to a
rational vector by the equalities on its tight columns, and E_col q >= obj(col) is checked
exactly on every S3a column (all O(n^7) of them, interval prefix sums in rationals). Weak duality
gives S3a <= U. If U < L, the S3a LP is strictly below Pbar: hypothesis S3a is false at this point.
"""
import itertools
import sys
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog

from pwbound.colgen import s3a_value
from pwbound.rational import nullspace
from pwbound.segment_lp import s3a_columns
from scripts.certify_s3a import exact_entries_seg, rref_solve

DEFAULT = (["0.012", "0.036", "0.37"], [6, 5, 3])


def exact_count_lower_bound(vals, sizes, k=2):
    g = len(sizes)
    states = list(itertools.product(*[range(m + 1) for m in sizes]))
    rows, rhs = [[Fr(1)] * len(states)], [Fr(1)]
    for a in range(g):
        rows.append([Fr(s[a]) for s in states]); rhs.append(sizes[a] * vals[a])
        if sizes[a] >= 2:
            rows.append([Fr(s[a] * (s[a] - 1)) for s in states]); rhs.append(sizes[a] * (sizes[a] - 1) * vals[a] ** 2)
    for a, b in itertools.combinations(range(g), 2):
        rows.append([Fr(s[a] * s[b]) for s in states]); rhs.append(sizes[a] * vals[a] * sizes[b] * vals[b])
    obj = [1 if sum(s) >= k else 0 for s in states]
    res = linprog([-float(o) for o in obj], A_eq=np.array([[float(v) for v in r] for r in rows]),
                  b_eq=np.array([float(v) for v in rhs]), bounds=(0, None), method="highs-ds",
                  options={"primal_feasibility_tolerance": 1e-11, "dual_feasibility_tolerance": 1e-11})
    sup = [i for i in range(len(states)) if res.x[i] > 1e-12]
    M = [[rows[r][i] for i in sup] + [-rhs[r]] for r in range(len(rows))]
    for v in nullspace(M):
        if v[-1] != 0:
            w = [t / v[-1] for t in v][:-1]
            if min(w) >= 0:
                law = {states[i]: w[t] for t, i in enumerate(sup)}
                return sum(wt for s, wt in law.items() if sum(s) >= k), law, -res.fun
    raise RuntimeError("no exact nonnegative solution on the support")


def exact_s3a_upper_bound(p):
    n = len(p)
    pf = [float(v) for v in p]
    val, M, dual, slack = s3a_value(pf)
    pairs, pos, m = M.pairs, M.pos, M.m
    y = np.concatenate([[dual[0]], dual[1], [dual[2][i, j] for i, j in pairs]])
    rows = []
    for key, ent in M.cols:
        obj = 1 if sum(c for _, _, c in key[1]) >= 2 else 0
        if abs(obj - sum(v * y[r] for r, v in ent.items())) < 1e-9:
            e = exact_entries_seg(key[1], pos)
            rows.append([e.get(r, Fr(0)) for r in range(m)] + [Fr(obj)])
    q, nfree = rref_solve(rows, m, y)
    b = [Fr(1)] + list(p) + [p[i] * p[j] for i, j in pairs]
    U = sum(q[r] * b[r] for r in range(m))
    # exact check over every S3a column via rational prefix sums
    yv = q[1:1 + n]
    Y = [[Fr(0)] * n for _ in range(n)]
    for t, (i, j) in enumerate(pairs):
        Y[i][j] = Y[j][i] = q[1 + n + t]
    P1 = [Fr(0)]
    for v in yv:
        P1.append(P1[-1] + v)
    C = [[Fr(0)] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(n):
            C[i + 1][j + 1] = C[i][j + 1] + C[i + 1][j] - C[i][j] + Y[i][j]

    def rect(a1, b1, a2, b2):
        return C[b1 + 1][b2 + 1] - C[a1][b2 + 1] - C[b1 + 1][a2] + C[a1][a2]

    S1 = {}
    W = {}
    for a in range(n):
        for bb in range(a, n):
            S1[(a, bb)] = P1[bb + 1] - P1[a]
            W[(a, bb)] = rect(a, bb, a, bb) / 2
    worst, count = None, 0
    for segs in s3a_columns(n):
        count += 1
        tot = q[0]
        fs = []
        for a, bb, c in segs:
            L = bb - a + 1
            f = Fr(c, L)
            g = Fr(c * (c - 1), L * (L - 1)) if L > 1 else Fr(0)
            tot += f * S1[(a, bb)] + g * W[(a, bb)]
            fs.append((a, bb, f))
        for s in range(len(fs)):
            for t in range(s + 1, len(fs)):
                tot += fs[s][2] * fs[t][2] * rect(fs[s][0], fs[s][1], fs[t][0], fs[t][1])
        slackc = tot - (1 if sum(c for _, _, c in segs) >= 2 else 0)
        if worst is None or slackc < worst:
            worst = slackc
    return U, worst, count, nfree, val


def main(vals_s, sizes):
    vals = [Fr(v) for v in vals_s]
    p = sorted(v for v, m in zip(vals, sizes) for _ in range(m))
    L, law, Lf = exact_count_lower_bound(vals, sizes)
    print(f"n = {len(p)}, groups {sizes} with values {vals_s}")
    print(f"  Pbar >= L = {L} ~ {float(L):.15f} (exact symmetrised law on {len(law)} count vectors; HiGHS {Lf:.15f})")
    U, worst, count, nfree, vf = exact_s3a_upper_bound(p)
    print(f"  S3a LP <= U = {U} ~ {float(U):.15f} (rational dual, free directions {nfree}; "
          f"min over all {count} S3a columns of E_col q - obj = {float(worst):.3e}, valid: {worst >= 0}; HiGHS {vf:.15f})")
    ok = worst >= 0 and U < L
    print(f"  L - U = {float(L - U):.6e}.  VERDICT: S3a LP < Pbar exactly (S3a refuted here): {ok}")
    return ok




def family_columns(n, max_items, max_designs):
    """All columns of F(max_items, max_designs): <= max_items pairwise disjoint intervals with counts,
    at most max_designs proper designs (c < L), no two touching full runs (pwbound.colgen.FamilyPricer)."""
    items = [(a, b, c) for a in range(n) for b in range(a, n) for c in range(1, b - a + 2)]

    def ok(x, y):
        if not (x[0] > y[1] or y[0] > x[1]):
            return False
        runs = x[2] == x[1] - x[0] + 1 and y[2] == y[1] - y[0] + 1
        return not (runs and (x[0] == y[1] + 1 or y[0] == x[1] + 1))

    yield ()
    for r in range(1, max_items + 1):
        for col in itertools.combinations(items, r):
            if sum(1 for a, b, c in col if c < b - a + 1) > max_designs:
                continue
            if all(ok(col[i], col[j]) for i in range(r) for j in range(i + 1, r)):
                yield col


def exact_family_upper_bound(p, max_items, max_designs):
    """Rational dual of the F(max_items, max_designs) LP, checked exactly on every column of the family."""
    from pwbound.colgen import family_value
    n = len(p)
    val, M, dual, slack = family_value([float(v) for v in p], max_items, max_designs)
    pairs, pos, m = M.pairs, M.pos, M.m
    y = np.concatenate([[dual[0]], dual[1], [dual[2][i, j] for i, j in pairs]])
    rows = []
    for key, ent in M.cols:
        obj = 1 if sum(c for _, _, c in key[1]) >= 2 else 0
        if abs(obj - sum(v * y[r] for r, v in ent.items())) < 1e-9:
            e = exact_entries_seg(key[1], pos)
            rows.append([e.get(r, Fr(0)) for r in range(m)] + [Fr(obj)])
    q, nfree = rref_solve(rows, m, y)
    b = [Fr(1)] + list(p) + [p[i] * p[j] for i, j in pairs]
    U = sum(q[r] * b[r] for r in range(m))
    yv = q[1:1 + n]
    Y = [[Fr(0)] * n for _ in range(n)]
    for t, (i, j) in enumerate(pairs):
        Y[i][j] = Y[j][i] = q[1 + n + t]
    P1 = [Fr(0)]
    for v in yv:
        P1.append(P1[-1] + v)
    C = [[Fr(0)] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(n):
            C[i + 1][j + 1] = C[i][j + 1] + C[i + 1][j] - C[i][j] + Y[i][j]

    def rect(a1, b1, a2, b2):
        return C[b1 + 1][b2 + 1] - C[a1][b2 + 1] - C[b1 + 1][a2] + C[a1][a2]

    unary = {}
    for a in range(n):
        for bb in range(a, n):
            L = bb - a + 1
            S1, W = P1[bb + 1] - P1[a], rect(a, bb, a, bb) / 2
            for c in range(1, L + 1):
                f = Fr(c, L)
                g = Fr(c * (c - 1), L * (L - 1)) if L > 1 else Fr(0)
                unary[(a, bb, c)] = (f, f * S1 + g * W)
    worst, count = None, 0
    for col in family_columns(n, max_items, max_designs):
        count += 1
        tot = q[0] + sum(unary[it][1] for it in col)
        for s in range(len(col)):
            for t in range(s + 1, len(col)):
                tot += unary[col[s]][0] * unary[col[t]][0] * rect(col[s][0], col[s][1], col[t][0], col[t][1])
        sl = tot - (1 if sum(c for _, _, c in col) >= 2 else 0)
        if worst is None or sl < worst:
            worst = sl
    return U, worst, count, nfree, val


def main_family(vals_s, sizes, max_items, max_designs):
    vals = [Fr(v) for v in vals_s]
    p = sorted(v for v, m in zip(vals, sizes) for _ in range(m))
    L, law, Lf = exact_count_lower_bound(vals, sizes)
    print(f"n = {len(p)}, groups {sizes} with values {vals_s}; family F({max_items},{max_designs})")
    print(f"  Pbar >= L = {L} ~ {float(L):.15f}")
    U, worst, count, nfree, vf = exact_family_upper_bound(p, max_items, max_designs)
    print(f"  F LP <= U = {U} ~ {float(U):.15f} (free directions {nfree}; min over all {count} columns of "
          f"E_col q - obj = {float(worst):.3e}, valid: {worst >= 0}; HiGHS {vf:.15f})")
    ok = worst >= 0 and U < L
    print(f"  L - U = {float(L - U):.6e}.  VERDICT: F({max_items},{max_designs}) LP < Pbar exactly: {ok}")
    return ok

if __name__ == "__main__":
    if len(sys.argv) == 5:     # values sizes max_items max_designs  (family F(r, d))
        main_family(sys.argv[1].split(","), [int(s) for s in sys.argv[2].split(",")], int(sys.argv[3]), int(sys.argv[4]))
    elif len(sys.argv) == 3:
        main(sys.argv[1].split(","), [int(s) for s in sys.argv[2].split(",")])
    else:
        main(*DEFAULT)
