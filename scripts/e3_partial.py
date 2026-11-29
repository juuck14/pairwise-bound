"""Conjecture E3 (k2_structure §21): partial results for the explicit triangle decomposition of product weights.

Notation (S = 1): D_ij = 1 - 2p_i - 2p_j, W_ij = p_j / D_ij, h_i = sum_j W_ij.
beta solves (I + diag(h) + W) beta = 1/2; then alpha_ij = (beta_i + beta_j)/D_ij and
psi_ijl = p_i p_j p_l (alpha_ij + alpha_il + alpha_jl) covers every pair {i,j} exactly p_i p_j.

  n5_check()         n = 5: the ansatz equals the unique decomposition (inverse of the Petersen adjacency matrix).
  verify_fifth()     max p <= 1/5: rigorous interval-arithmetic proof that F_i = sum_j W_ij/(1+h_j) < 1 for all i
                     (Jensen lower bound for h_j and a moment relaxation over the other coordinates); this implies
                     beta > 0 by the Neumann pairing beta = sum_m T^{2m}(I - T)v.
  block_check()      max p < 1/4: the first-zero reduction with J = (top four coordinates) minus i, on random and
                     near-threshold instances. The worst ratio must stay below 1.
Run: python -m scripts.e3_partial [--fast]
"""
import itertools
import sys
import time

import mpmath as mp
import numpy as np
from mpmath import iv


def parts(p):
    p = np.asarray(p, float)
    p = p / p.sum()
    D = 1 - 2 * p[:, None] - 2 * p[None, :]
    W = p[None, :] / D
    np.fill_diagonal(W, 0)
    return p, D, W, W.sum(1)


def beta_of(p):
    p, D, W, h = parts(p)
    n = len(p)
    return np.linalg.solve(np.eye(n) + np.diag(h) + W, 0.5 * np.ones(n))


def n5_check(trials=20000, seed=5):
    rng = np.random.default_rng(seed)
    cnt, err, minpsi = 0, 0.0, np.inf
    for _ in range(trials):
        p = rng.dirichlet(np.ones(5) * rng.choice([0.5, 1, 3]))
        if p.max() >= 0.25:
            continue
        cnt += 1
        _, D, _, _ = parts(p)
        b = beta_of(p)
        al = (b[:, None] + b[None, :]) / D
        e2 = (1 - (p * p).sum()) / 2
        for T in itertools.combinations(range(5), 3):
            i, j, l = T
            a, c = [x for x in range(5) if x not in T]
            ans = p[i] * p[j] * p[l] * (al[i, j] + al[i, l] + al[j, l])
            pet = 0.5 * (p[a] * p[c] + p[i] * p[j] + p[i] * p[l] + p[j] * p[l]) - e2 / 6
            err = max(err, abs(ans - pet))
            minpsi = min(minpsi, pet)
    ok = err < 1e-12 and minpsi > 0
    print(f"n=5: {cnt} instances, max |ansatz - Petersen inverse| = {err:.1e}, min psi = {minpsi:.2e}  {'OK' if ok else 'FAIL'}")
    return ok


# ---------- max p <= 1/5: rigorous check ----------
C = mp.mpf(1) / 5


def _phi_f(x, y, M):
    r = 1 - x - y
    yb = np.maximum((M - y * y) / r, 0)
    return 1 / ((1 - 2 * x - 2 * y) * (1 + x / (1 - 2 * x - 2 * y) + r / (1 - 2 * y - 2 * yb)))


def _phi_iv(X, Y, M):
    R = 1 - X - Y
    yb = (M - Y * Y) / R
    yb = iv.mpf([max(mp.mpf(0), yb.a), max(mp.mpf(0), yb.b)])  # the true ybar is >= 0
    return 1 / ((1 - 2 * X - 2 * Y) * (1 + X / (1 - 2 * X - 2 * Y) + R / (1 - 2 * Y - 2 * yb)))


def _lambda(xc, Mc):
    m = 1 - xc
    ymax = min(0.2, np.sqrt(Mc)) if Mc > 0 else 0.0
    if ymax <= 1e-12:
        return 0.0
    ys = np.linspace(0, ymax, 400)
    f = _phi_f(xc, ys, Mc)
    lams = np.linspace(-2, 20, 441)
    vals = [(f - l * ys).max() + l * Mc / m for l in lams]
    return float(lams[int(np.argmin(vals))])  # any lambda gives a valid bound; this one is near-optimal


def _box(xa, xb, Ma, Mb, ny):
    lam = _lambda(float(xa + xb) / 2, float(Ma + Mb) / 2)
    pad = mp.mpf(10) ** -25  # outward padding: covers the rounding of the box ends and of 1/5
    X, Mi = iv.mpf([xa - pad, xb + pad]), iv.mpf([Ma - pad, Mb + pad])
    ymax = min(C, iv.sqrt(iv.mpf(Mb + pad)).b) + pad
    best = None
    for k in range(ny):
        Y = iv.mpf([ymax * k / ny, ymax * (k + 1) / ny])
        v = (_phi_iv(X, Y, Mi) - lam * Y).b
        best = v if best is None or v > best else best
    G = (1 - X) * best + lam * Mi  # F_i <= (1-x) sup_y (phi(y) - lam y) + lam M
    return G.b < 1, float(G.b)


def verify_fifth(nx=8, nm=8, ny=16):
    iv.dps = 30
    mp.mp.dps = 30   # so that box endpoints and the 1e-25 padding are represented (default precision is 15 digits)
    t0 = time.time()
    stack = []
    for a in range(nx):
        xa, xb = mp.mpf(a) / (5 * nx), mp.mpf(a + 1) / (5 * nx)
        Mtop = C * (1 - xa)  # sum_{j != i} p_j^2 <= (max p) * sum_{j != i} p_j
        for b in range(nm):
            stack.append((xa, xb, Mtop * b / nm, Mtop * (b + 1) / nm, ny, 0))
    done, worst = 0, 0.0
    while stack:
        xa, xb, Ma, Mb, ny_, d = stack.pop()
        ok, g = _box(xa, xb, Ma, Mb, ny_)
        if ok:
            done += 1
            worst = max(worst, g)
            continue
        if d > 12:
            print("FAIL at box", xa, xb, Ma, Mb, g)
            return False
        xm, Mm = (xa + xb) / 2, (Ma + Mb) / 2
        for (p_, q_) in [(xa, xm), (xm, xb)]:
            for (r_, s_) in [(Ma, Mm), (Mm, Mb)]:
                stack.append((p_, q_, r_, s_, ny_ * 2 if d % 2 == 1 else ny_, d + 1))
    print(f"max p <= 1/5: F_i < 1 verified on {done} boxes (largest upper bound {worst:.4f}, {time.time() - t0:.0f} s)  OK")
    return True


# ---------- max p < 1/4: block test ----------
def block_ratio(p, i, J):
    p, D, W, h = parts(p)
    n = len(p)
    b = 1 / (2 * (1 + h))
    A_full = np.eye(n) + np.diag(h) + W
    R = [l for l in range(n) if l != i and l not in J]
    A = A_full[np.ix_(J, J)]
    tau = W[i, J] @ np.linalg.solve(A, np.ones(len(J)))
    c = W[i, R] - W[i, J] @ np.linalg.solve(A, W[np.ix_(J, R)])
    t = (1 - tau) / 2
    return (np.maximum(c, 0) * b[R]).sum() / t if t > 0 else np.inf


def block_score(p):
    p = np.asarray(p, float)
    order = list(np.argsort(-p))
    return max(block_ratio(p, i, [j for j in order[:4] if j != i]) for i in range(len(p)))


def block_check(trials=1500, seed=1):
    rng = np.random.default_rng(seed)
    worst, cnt = 0.0, 0
    for K in range(5):
        for _ in range(trials):
            n = int(rng.integers(5, 20))
            p = rng.random(n) ** rng.choice([1, 2, 4, 8])
            p /= p.sum()
            if K > 0:
                big = 0.25 - 0.25 * 10 ** rng.uniform(-5, -0.5, size=K)
                if big.sum() >= 1 or n <= K:
                    continue
                p[:K] = big
                p[K:] *= (1 - big.sum()) / p[K:].sum()
            if p.max() >= 0.25:
                continue
            cnt += 1
            worst = max(worst, block_score(p))
    ok = worst < 1
    print(f"max p < 1/4, block test with J = top-4 minus i: {cnt} instances, worst ratio {worst:.4f}  {'OK' if ok else 'FAIL'}")
    return ok


def main(fast=False):
    ok = n5_check()
    ok &= block_check(trials=300 if fast else 1500)
    if not fast:
        ok &= verify_fifth()
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main(fast="--fast" in sys.argv) else 1)
