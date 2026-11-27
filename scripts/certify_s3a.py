"""Exact (rational) check of hypothesis S3a at one point, for n up to ~24, from a column-generation run.

    python -m scripts.certify_s3a 0.0219 0.0219 ... 0.4033

1. pwbound.colgen finds the S3a optimum and checks its dual on all 2^n states (float).
2. Lower bound L: the support of the final law (S3a columns only) is solved exactly for its weights;
   they must be >= 0, and L = their mass on columns with >= 2 ones. So Pbar >= L.
3. Upper bound U: the dual quadratic q is pinned by the equalities E_col q = obj(col) on the tight
   columns (and q(x) = 1{|x|>=2} on the atoms of tight columns, which validity forces); free
   directions, if any, are fixed by rounding the float dual. q is then checked exactly on every
   x in {0,1}^n with integer arithmetic (common denominator, meet in the middle). U = E q, so Pbar <= U.
4. L == U means Pbar = L exactly and S3a attains it at this point.
Marginals are read as exact decimals (Fraction(str)).
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import numpy as np

from pwbound.colgen import pbar_value, s3a_value


def exact_entries_seg(segs, pos):
    marg, block = {}, {}
    for t, (a, b, c) in enumerate(segs):
        for i in range(a, b + 1):
            marg[i] = Fr(c, b - a + 1)
            block[i] = t
    within = {t: (Fr(c * (c - 1), (b - a + 1) * (b - a)) if b > a else Fr(0)) for t, (a, b, c) in enumerate(segs)}
    e = {0: Fr(1)}
    idx = sorted(marg)
    for i in idx:
        e[1 + i] = marg[i]
    for i, j in itertools.combinations(idx, 2):
        v = within[block[i]] if block[i] == block[j] else marg[i] * marg[j]
        if v:
            e[pos[(i, j)]] = v
    return e


def exact_entries(key, pos):
    kind, data = key
    if kind == "seg":
        return exact_entries_seg(data, pos)
    ones = [i for i, v in enumerate(data) if v]
    e = {0: Fr(1)}
    for i in ones:
        e[1 + i] = Fr(1)
    for i, j in itertools.combinations(ones, 2):
        e[pos[(i, j)]] = Fr(1)
    return e


def obj_of(key):
    kind, data = key
    return 1 if (sum(c for _, _, c in data) if kind == "seg" else sum(data)) >= 2 else 0


def rref_solve(rows, m, guess):
    """Solve rows (each [coeffs..., rhs]) for m unknowns exactly; free unknowns take Fraction(guess)."""
    R = [list(r) for r in rows]
    pivcols, r = [], 0
    for col in range(m):
        piv = next((i for i in range(r, len(R)) if R[i][col] != 0), None)
        if piv is None:
            continue
        R[r], R[piv] = R[piv], R[r]
        pv = R[r][col]
        R[r] = [v / pv for v in R[r]]
        for i in range(len(R)):
            if i != r and R[i][col] != 0:
                f = R[i][col]
                R[i] = [a - f * b for a, b in zip(R[i], R[r])]
        pivcols.append(col)
        r += 1
    if any(all(v == 0 for v in row[:m]) and row[m] != 0 for row in R[r:]):
        raise ValueError("inconsistent tight system")
    free = [c for c in range(m) if c not in set(pivcols)]
    x = [Fr(0)] * m
    for c in free:
        x[c] = Fr(guess[c]).limit_denominator(10 ** 6)
    for i, c in enumerate(pivcols):
        x[c] = R[i][m] - sum(R[i][f] * x[f] for f in free)
    return x, len(free)


def exact_valid(q, n, pairs):
    """min over x of q(x) - 1{|x|>=2}, exactly (q rational, integer arithmetic)."""
    D = math.lcm(*[v.denominator for v in q])
    Q = [int(v * D) for v in q]
    y0, yv = Q[0], np.array(Q[1:1 + n], dtype=object)
    Y = np.zeros((n, n), dtype=object)
    for t, (i, j) in enumerate(pairs):
        Y[i, j] = Q[1 + n + t]
    big = max(abs(v) for v in Q) * (n * n + 1)
    dt = np.int64 if big < 2 ** 62 else object
    n1 = n // 2; n2 = n - n1

    def half(lo, m):
        X = ((np.arange(2 ** m)[:, None] >> np.arange(m)[None, :]) & 1).astype(dt)
        Yh = Y[lo:lo + m, lo:lo + m].astype(dt)
        q_ = X @ yv[lo:lo + m].astype(dt) + np.einsum("si,ij,sj->s", X, Yh, X)
        return X, q_, X.sum(1)

    XL, qL, pL = half(0, n1)
    XR, qR, pR = half(n1, n2)
    YLR = (Y[:n1, n1:] + Y[n1:, :n1].T).astype(dt)
    worst = None
    step = 1024
    for s in range(0, len(XL), step):
        tot = y0 + qL[s:s + step, None] + qR[None, :] + (XL[s:s + step] @ YLR) @ XR.T
        g = D * ((pL[s:s + step, None] + pR[None, :]) >= 2)
        w = (tot - g).min()
        worst = w if worst is None else min(worst, w)
    return Fr(int(worst), D)


def certify(p_str, verbose=True):
    p = sorted(Fr(s) for s in p_str)
    pf = [float(v) for v in p]
    v, M, dual, slack = s3a_value(pf)
    w, M, dual, slack2 = pbar_value(pf, master=M)
    n = M.n
    pairs, pos = M.pairs, M.pos
    m = M.m
    b = [Fr(1)] + p + [p[i] * p[j] for i, j in pairs]
    support = [key for key, wt in M.weights.items() if wt > 1e-11]
    only_s3a = all(k[0] == "seg" for k in support)
    # exact primal on the support
    ents = [exact_entries(k, pos) for k in support]
    rows = [[e.get(r, Fr(0)) for e in ents] + [b[r]] for r in range(m)]
    wts, nfree = rref_solve(rows, len(support), [M.weights[k] for k in support])
    L = sum(wt * obj_of(k) for wt, k in zip(wts, support))
    primal_ok = min(wts) >= 0 and nfree == 0
    # exact dual on tight columns
    y = np.concatenate([[dual[0]], dual[1], [dual[2][i, j] for i, j in pairs]])
    tight_rows = []
    for key, ent in M.cols:
        red = obj_of(key) - sum(val * y[r] for r, val in ent.items())
        if abs(red) < 1e-9:
            e = exact_entries(key, pos)
            tight_rows.append([e.get(r, Fr(0)) for r in range(m)] + [Fr(obj_of(key))])
            if key[0] == "seg":                       # atoms of a tight column are tight for a valid q
                atoms_lists = []
                for a, bb, c in key[1]:
                    atoms_lists.append(list(itertools.islice(itertools.combinations(range(a, bb + 1), c), 40)))
                for combo in itertools.islice(itertools.product(*atoms_lists), 40):
                    x = [0] * n
                    for part in combo:
                        for i in part:
                            x[i] = 1
                    ea = exact_entries(("atom", tuple(x)), pos)
                    tight_rows.append([ea.get(r, Fr(0)) for r in range(m)] + [Fr(1 if sum(x) >= 2 else 0)])
    q, qfree = rref_solve(tight_rows, m, y)
    U = sum(q[r] * b[r] for r in range(m))
    gapmin = exact_valid(q, n, pairs)
    res = dict(n=n, float_s3a=v, float_pbar=w, only_s3a_support=only_s3a, primal_ok=primal_ok,
               L=L, U=U, dual_free=qfree, dual_valid=gapmin >= 0, min_slack=gapmin,
               equal=primal_ok and gapmin >= 0 and L == U and only_s3a)
    if verbose:
        print(f"n = {n}: S3a law L = {L} ({float(L):.12f}), primal ok {primal_ok}, S3a columns only {only_s3a}")
        print(f"  dual U = {U} ({float(U):.12f}), free directions {qfree}, valid on all 2^{n} states: {gapmin >= 0} (min slack {float(gapmin):.3e})")
        print(f"  VERDICT: Pbar = S3a value exactly: {res['equal']}")
    return res


if __name__ == "__main__":
    certify(sys.argv[1:])
