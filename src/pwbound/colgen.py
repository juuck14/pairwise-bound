"""Column generation for Pbar(n,2,p) and the S3a segment-design LP at larger n (float, exploration).

Rows of every LP here: 1 (total mass), n (E x_i = p_i), C(n,2) (E x_i x_j = p_i p_j), with p sorted
ascending. A dual vector y = (y0, y_i, y_ij) is the quadratic q(x) = y0 + sum y_i x_i + sum y_ij x_i x_j;
an LP optimum over a family of columns means E_col q >= obj(col) for every column of the family.

* S3a pricing: an S3a column (pwbound.segment_lp.s3a_columns) is <= 3 separated intervals in sorted
  order, at most one a uniform c-subset design (c < L), the others full runs. E_col q has a closed
  form in interval sums of y_i and rectangle sums of y_ij, so all O(n^7) columns are priced with
  prefix sums, without listing them.
* Atom pricing: max_x 1{|x| >= 2} - q(x) over all 2^n states by meet-in-the-middle (two halves,
  one matrix product per chunk); exact enumeration, practical up to n ~ 28.

s3a_value(p) runs column generation over the S3a family only (a lower bound on Pbar);
pbar_value(p) continues with atoms until no state violates the dual, which gives Pbar itself.
Everything is HiGHS floating point with tight tolerances: use the results to locate cases, then
certify with exact rational arithmetic.
"""
from itertools import combinations

import numpy as np

TOL = 1e-10
BIG = 10.0


def _pairs(n):
    pairs = list(combinations(range(n), 2))
    return pairs, {pr: 1 + n + t for t, pr in enumerate(pairs)}


def segment_entries(segs, n, pos):
    """Sparse moment column {row: value} of a segment-design column [(a, b, c), ...]."""
    marg, block = {}, {}
    for t, (a, b, c) in enumerate(segs):
        L = b - a + 1
        for i in range(a, b + 1):
            marg[i] = c / L
            block[i] = t
    within = {t: (c * (c - 1) / (L * (L - 1)) if (L := b - a + 1) > 1 else 0.0)
              for t, (a, b, c) in enumerate(segs)}
    ent = {0: 1.0}
    idx = sorted(marg)
    for i in idx:
        ent[1 + i] = marg[i]
    for x in range(len(idx)):
        for z in range(x + 1, len(idx)):
            i, j = idx[x], idx[z]
            v = within[block[i]] if block[i] == block[j] else marg[i] * marg[j]
            if v:
                ent[pos[(i, j)]] = v
    return ent


def atom_entries(x, pos):
    ones = [i for i, v in enumerate(x) if v]
    ent = {0: 1.0}
    for i in ones:
        ent[1 + i] = 1.0
    for i, j in combinations(ones, 2):
        ent[pos[(i, j)]] = 1.0
    return ent


class Master:
    """Restricted master LP max sum obj_c w_c s.t. sum w_c col_c = b, w >= 0 (with penalised slacks)."""

    def __init__(self, p):
        self.p = np.array(sorted(float(v) for v in p))
        self.n = n = len(self.p)
        self.pairs, self.pos = _pairs(n)
        self.m = 1 + n + len(self.pairs)
        self.b = np.concatenate([[1.0], self.p, [self.p[i] * self.p[j] for i, j in self.pairs]])
        self.cols, self.obj, self.keys = [], [], set()

    def add(self, key, entries, obj):
        if key in self.keys:
            return False
        self.keys.add(key)
        self.cols.append((key, entries))
        self.obj.append(obj)
        return True

    def solve(self):
        from scipy.optimize import linprog
        from scipy.sparse import csc_matrix
        data, rows, cidx = [], [], []
        for c, (_, ent) in enumerate(self.cols):
            for r, v in ent.items():
                data.append(v); rows.append(r); cidx.append(c)
        nc = len(self.cols)
        for r in range(self.m):               # slacks +e_r, -e_r
            data += [1.0, -1.0]; rows += [r, r]; cidx += [nc + 2 * r, nc + 2 * r + 1]
        A = csc_matrix((data, (rows, cidx)), shape=(self.m, nc + 2 * self.m))
        cost = -np.concatenate([np.array(self.obj, dtype=float), -BIG * np.ones(2 * self.m)])
        res = linprog(cost, A_eq=A, b_eq=self.b, bounds=(0, None), method="highs",
                      options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
        if res.status != 0:
            raise RuntimeError(res.message)
        y = -res.eqlin.marginals
        slack = float(res.x[nc:].sum())
        self.weights = {self.cols[c][0]: res.x[c] for c in range(nc) if res.x[c] > 1e-12}
        return -res.fun, y, slack

    def split_dual(self, y):
        n = self.n
        Y = np.zeros((n, n))
        for t, (i, j) in enumerate(self.pairs):
            Y[i, j] = Y[j, i] = y[1 + n + t]
        return y[0], y[1:1 + n].copy(), Y


class S3aPricer:
    """Price every S3a column against a dual (y0, yv, Y) with interval prefix sums."""

    def __init__(self, n):
        self.n = n
        self.iv = [(a, b) for a in range(n) for b in range(a, n)]
        A = np.array([a for a, _ in self.iv]); B = np.array([b for _, b in self.iv])
        self.A, self.B, self.L = A, B, B - A + 1
        self.sep = (A[None, :] >= B[:, None] + 2) | (A[:, None] >= B[None, :] + 2)
        NI = len(self.iv)
        self.after = np.arange(NI)[None, :] > np.arange(NI)[:, None]    # ordered by (a, b)

    def price(self, y0, yv, Y, top=200):
        n, A, B, L = self.n, self.A, self.B, self.L
        P1 = np.concatenate([[0.0], np.cumsum(yv)])
        C = np.zeros((n + 1, n + 1))
        C[1:, 1:] = Y.cumsum(0).cumsum(1)
        S1 = P1[B + 1] - P1[A]
        W = (C[B + 1, B + 1] - C[A, B + 1] - C[B + 1, A] + C[A, A]) / 2
        R = (C[B[:, None] + 1, B[None, :] + 1] - C[A[:, None], B[None, :] + 1]
             - C[B[:, None] + 1, A[None, :]] + C[A[:, None], A[None, :]])
        u = S1 + W                                   # full run on each interval
        cands = []                                   # (profit, segs)

        def add(profit, segs):
            if profit > TOL:
                cands.append((float(profit), tuple(sorted((int(a), int(b), int(c)) for a, b, c in segs))))

        NI = len(self.iv)
        # singles
        for I in range(NI):
            a, b = self.iv[I]
            add((1.0 if L[I] >= 2 else 0.0) - y0 - u[I], [(a, b, L[I])])
            for c in range(1, L[I]):
                f, g = c / L[I], c * (c - 1) / (L[I] * (L[I] - 1))
                add((1.0 if c >= 2 else 0.0) - y0 - f * S1[I] - g * W[I], [(a, b, c)])
        # two runs
        M2 = u[:, None] + u[None, :] + R
        M2 = np.where(self.sep & self.after, M2, np.inf)
        flat = np.argsort(M2, axis=None)[:top]
        for t in flat:
            I, J = divmod(int(t), NI)
            if np.isfinite(M2[I, J]):
                add(1.0 - y0 - M2[I, J], [(*self.iv[I], L[I]), (*self.iv[J], L[J])])
        # three runs
        for I in range(NI):
            mask = self.sep[I][:, None] & self.sep[I][None, :] & self.sep & self.after & self.after[I][:, None]
            if not mask.any():
                continue
            M3 = np.where(mask, u[:, None] + u[None, :] + R + R[I][:, None] + R[I][None, :], np.inf)
            t = int(np.argmin(M3))
            J, K = divmod(t, NI)
            if np.isfinite(M3[J, K]):
                add(1.0 - y0 - u[I] - M3[J, K], [(*self.iv[I], L[I]), (*self.iv[J], L[J]), (*self.iv[K], L[K])])
        # one design + up to two runs
        base2 = np.where(self.sep & self.after, u[:, None] + u[None, :] + R, np.inf)
        for D in range(NI):
            if L[D] < 2:
                continue
            a, b = self.iv[D]
            sd = self.sep[D]
            Bm = np.where(sd[:, None] & sd[None, :], base2, np.inf)
            G = R[D][:, None] + R[D][None, :]
            for c in range(1, L[D]):
                f, g = c / L[D], c * (c - 1) / (L[D] * (L[D] - 1))
                ud = f * S1[D] + g * W[D]
                v1 = np.where(sd, u + f * R[D], np.inf)     # design + one run
                J = int(np.argmin(v1))
                if np.isfinite(v1[J]):
                    add(1.0 - y0 - ud - v1[J], [(a, b, c), (*self.iv[J], L[J])])
                M = Bm + f * G
                t = int(np.argmin(M))
                J, K = divmod(t, NI)
                if np.isfinite(M[J, K]):
                    add(1.0 - y0 - ud - M[J, K], [(a, b, c), (*self.iv[J], L[J]), (*self.iv[K], L[K])])
        cands.sort(key=lambda z: -z[0])
        out, seen = [], set()
        for pr, segs in cands:
            if segs not in seen:
                seen.add(segs); out.append((pr, segs))
            if len(out) >= top:
                break
        return out


def max_violation(y0, yv, Y, k=2, top=50, chunk_bits=10):
    """Exact max over x in {0,1}^n of 1{|x|>=k} - q(x); returns (value, [best atoms])."""
    n = len(yv)
    n1 = n // 2
    n2 = n - n1

    def half(lo, m):
        X = ((np.arange(2 ** m)[:, None] >> np.arange(m)[None, :]) & 1).astype(float)
        Yh = np.triu(Y[lo:lo + m, lo:lo + m], 1)
        q = X @ yv[lo:lo + m] + np.einsum("si,ij,sj->s", X, Yh, X)
        return X, q, X.sum(1)

    XL, qL, pL = half(0, n1)
    XR, qR, pR = half(n1, n2)
    YLR = Y[:n1, n1:]
    best = []
    step = 2 ** chunk_bits
    for s in range(0, len(XL), step):
        cross = (XL[s:s + step] @ YLR) @ XR.T
        tot = y0 + qL[s:s + step, None] + qR[None, :] + cross
        viol = (pL[s:s + step, None] + pR[None, :] >= k).astype(float) - tot
        flat = viol.ravel()
        kk = min(top, flat.size)
        idx = np.argpartition(-flat, kk - 1)[:kk]
        for t in idx:
            i, j = divmod(int(t), len(XR))
            best.append((float(flat[t]), tuple(int(v) for v in np.concatenate([XL[s + i], XR[j]]))))
    best.sort(key=lambda z: -z[0])
    return best[0][0], best[:top]


def s3a_value(p, max_iter=500, verbose=False, master=None):
    """Column generation over the S3a family. Returns (value, master, last dual)."""
    M = master or Master(p)
    n = M.n
    pr = S3aPricer(n)
    if master is None:
        M.add(("seg", ()), {0: 1.0}, 0.0)
        for a in range(n):                       # singletons and full runs to start
            for b in range(a, n):
                segs = ((a, b, b - a + 1),)
                M.add(("seg", segs), segment_entries(segs, n, M.pos), 1.0 if b > a else 0.0)
    for it in range(max_iter):
        val, y, slack = M.solve()
        y0, yv, Y = M.split_dual(y)
        cands = pr.price(y0, yv, Y)
        if verbose:
            print(f"  s3a it {it}: value {val:.12f} slack {slack:.2e} cols {len(M.cols)} best {cands[0][0] if cands else 0:.2e}")
        added = 0
        for profit, segs in cands:
            obj = 1.0 if sum(c for _, _, c in segs) >= 2 else 0.0
            added += M.add(("seg", segs), segment_entries(segs, n, M.pos), obj)
        if not added:
            return val, M, (y0, yv, Y), slack
    raise RuntimeError("S3a column generation did not converge")


def pbar_value(p, max_iter=500, verbose=False, master=None):
    """Column generation over S3a columns and atoms until the dual is valid on all 2^n states."""
    if master is None:
        val, M, dual, slack = s3a_value(p, verbose=verbose)
    else:
        M = master
    n = M.n
    pr = S3aPricer(n)
    for it in range(max_iter):
        val, y, slack = M.solve()
        y0, yv, Y = M.split_dual(y)
        v, atoms = max_violation(y0, yv, Y)
        cands = pr.price(y0, yv, Y, top=50)
        if verbose:
            print(f"  full it {it}: value {val:.12f} slack {slack:.2e} atom-viol {v:.2e} seg {cands[0][0] if cands else 0:.2e}")
        added = 0
        for vv, x in atoms:
            if vv > TOL:
                added += M.add(("atom", x), atom_entries(x, M.pos), 1.0 if sum(x) >= 2 else 0.0)
        for profit, segs in cands:
            obj = 1.0 if sum(c for _, _, c in segs) >= 2 else 0.0
            added += M.add(("seg", segs), segment_entries(segs, n, M.pos), obj)
        if not added:
            return val, M, (y0, yv, Y), slack
    raise RuntimeError("full column generation did not converge")


def group_pbar(values, sizes, k=2):
    """Pbar for marginals made of exactly equal groups (value v_t repeated m_t times): by
    symmetrisation the group-count LP is exact."""
    from .aggregation import aggregated_bound
    p, groups, start = [], [], 0
    for v, m in zip(values, sizes):
        p += [v] * m
        groups.append(list(range(start, start + m)))
        start += m
    return aggregated_bound(p, groups, k)


class FamilyPricer:
    """Exact pricing for segment-design families F(r, d) with r <= 3 items, at most d designs.

    Items are full runs (c = L) or designs (c < L) on intervals; the intervals of a column are pairwise
    disjoint (designs may touch other intervals; two touching runs are not allowed since they are one run).
    Cost is O(N^3) per call for N items (~n^3/6), so this is for n <= ~17."""

    def __init__(self, n, max_items=3, max_designs=2):
        assert max_items <= 3
        self.n, self.r, self.d = n, max_items, max_designs
        self.iv = [(a, b) for a in range(n) for b in range(a, n)]
        A = np.array([a for a, _ in self.iv]); B = np.array([b for _, b in self.iv])
        self.A, self.B = A, B
        items = []                                   # (interval index, c)
        for I, (a, b) in enumerate(self.iv):
            L = b - a + 1
            for c in range(1, L + 1):
                items.append((I, c))
        self.items = items
        I = np.array([i for i, _ in items]); c = np.array([cc for _, cc in items], dtype=float)
        L = (B - A + 1)[I].astype(float)
        self.It, self.f = I, c / L
        self.g = np.where(L > 1, c * (c - 1) / np.maximum(L * (L - 1), 1), 0.0)
        self.design = c < L
        self.count = c
        ai, bi = A[I], B[I]
        disjoint = (ai[None, :] > bi[:, None]) | (ai[:, None] > bi[None, :])
        touching_runs = (~self.design[:, None]) & (~self.design[None, :]) & (
            (ai[None, :] == bi[:, None] + 1) | (ai[:, None] == bi[None, :] + 1))
        self.ok = disjoint & ~touching_runs
        N = len(items)
        self.after = np.arange(N)[None, :] > np.arange(N)[:, None]

    def price(self, y0, yv, Y, top=200):
        n, A, B = self.n, self.A, self.B
        P1 = np.concatenate([[0.0], np.cumsum(yv)])
        C = np.zeros((n + 1, n + 1)); C[1:, 1:] = Y.cumsum(0).cumsum(1)
        S1 = (P1[B + 1] - P1[A])[self.It]
        W = ((C[B + 1, B + 1] - C[A, B + 1] - C[B + 1, A] + C[A, A]) / 2)[self.It]
        Ri = (C[B[:, None] + 1, B[None, :] + 1] - C[A[:, None], B[None, :] + 1]
              - C[B[:, None] + 1, A[None, :]] + C[A[:, None], A[None, :]])
        R = Ri[self.It][:, self.It]
        u = self.f * S1 + self.g * W
        Pm = np.where(self.ok, self.f[:, None] * self.f[None, :] * R, np.inf)
        dz = self.design.astype(int)
        cands = []

        def add(profit, idxs):
            if profit > TOL:
                segs = tuple(sorted((int(self.iv[self.It[t]][0]), int(self.iv[self.It[t]][1]), int(self.count[t])) for t in idxs))
                cands.append((float(profit), segs))

        N = len(self.items)
        obj1 = (self.count >= 2).astype(float)
        prof1 = obj1 - y0 - u
        for t in np.where(prof1 > TOL)[0]:
            add(prof1[t], [t])
        if self.r >= 2:
            dd2 = dz[:, None] + dz[None, :]
            M2 = np.where(self.after & (dd2 <= self.d), u[:, None] + u[None, :] + Pm, np.inf)
            flat = np.argsort(M2, axis=None)[:top]
            for t in flat:
                s, v = divmod(int(t), N)
                if np.isfinite(M2[s, v]):
                    add(1.0 - y0 - M2[s, v], [s, v])
        if self.r >= 3:
            base = u[:, None] + u[None, :] + Pm
            dd2 = dz[:, None] + dz[None, :]
            for s in range(N):
                mask = self.after & self.after[s][:, None] & self.ok[s][:, None] & self.ok[s][None, :] & (dd2 + dz[s] <= self.d)
                if not mask.any():
                    continue
                M3 = np.where(mask, base + Pm[s][:, None] + Pm[s][None, :], np.inf)
                t = int(np.argmin(M3))
                a, b = divmod(t, N)
                if np.isfinite(M3[a, b]):
                    add(1.0 - y0 - u[s] - M3[a, b], [s, a, b])
        cands.sort(key=lambda z: -z[0])
        out, seen = [], set()
        for pr, segs in cands:
            if segs not in seen:
                seen.add(segs); out.append((pr, segs))
            if len(out) >= top:
                break
        return out


def family_value(p, max_items=3, max_designs=2, max_iter=1000, verbose=False):
    """Column generation over F(max_items, max_designs) (see FamilyPricer). Returns (value, master, dual, slack)."""
    M = Master(p)
    n = M.n
    pr = FamilyPricer(n, max_items, max_designs)
    M.add(("seg", ()), {0: 1.0}, 0.0)
    for a in range(n):
        for b in range(a, n):
            segs = ((a, b, b - a + 1),)
            M.add(("seg", segs), segment_entries(segs, n, M.pos), 1.0 if b > a else 0.0)
    for it in range(max_iter):
        val, y, slack = M.solve()
        y0, yv, Y = M.split_dual(y)
        cands = pr.price(y0, yv, Y)
        if verbose:
            print(f"  F it {it}: value {val:.12f} slack {slack:.2e} best {cands[0][0] if cands else 0:.2e}", flush=True)
        added = 0
        for profit, segs in cands:
            obj = 1.0 if sum(c for _, _, c in segs) >= 2 else 0.0
            added += M.add(("seg", segs), segment_entries(segs, n, M.pos), obj)
        if not added:
            return val, M, (y0, yv, Y), slack
    raise RuntimeError("family column generation did not converge")
