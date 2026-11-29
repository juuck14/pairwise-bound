"""C63(e)/(f) (notes/k2_structure.md §21): the explicit triangle decomposition E3 is valid whenever max p <= C*S (C = 0.23 and C = 0.24).

Rigorous check of the first-zero criterion (E3-R) with J = {j}, j = the largest coordinate other than i:
    kappa + sum_{r in R} max(c_r, 0)/(1 + h_r) < 1,
    kappa = W_ij/(1 + h_j),  c_r = W_ir - kappa*W_jr,  R = all coordinates except i, j,
for every p with S = 1, max p <= C and every i.  Variables: x = p_i, y = p_j, and the weighted measure
nu = sum_{r in R} p_r delta_{p_r} on [0, y] with mass rho = 1 - x - y, moments Mr = sum p_r^2, Tr = sum p_r^3.
  - h_j = x/(1-2y-2x) + int g_y dnu, g_y(z) = 1/(1-2y-2z) with g''' > 0:
      lower bound by Jensen and by the Hermite interpolant at 0, s, s; upper bound by the Hermite interpolant of g_yb at t, t, yb.
  - h_r >= x/(1-2z-2x) + y/(1-2z-2y) + max(Jensen, Hermite (0,s,s)) bound for the rest of nu (mass rho - z, moments Mr - z^2, Tr - z^3).
  - integrality cut: the rest has entries <= y summing to rho, so Mr <= k y^2 + (rho - k y)^2 for every integer k >= 0.
  - kappa enters twice (added, and subtracted inside each term); the criterion is convex in kappa, so it is bounded by the
    larger of the two bounds computed with kappa = k_lo and kappa = k_hi throughout.
  - sum_r p_r Phi(p_r) <= L0 rho + l1 Mr + l2 Tr whenever L0 + l1 z + l2 z^2 >= Phi(z) on [0, yb]
    (checked cell by cell with interval upper bounds of Phi; the slack is added to L0).
Interval arithmetic: mpmath iv (30 digits).
Usage: python -m scripts.e3_single_j [C [slabs|all [checkpoint.pkl]]]   (slabs: comma-separated x-slab indices 0..3;
       the claim needs all four; a run with a checkpoint path saves its queue every 2000 boxes and resumes from it)
"""
import sys, time
import numpy as np
import mpmath as mp
from mpmath import iv
from scipy.optimize import linprog

iv.dps = 30
mp.mp.dps = 30
# C is the upper end of the decimal's enclosure, so the check covers max p <= C exactly (mp.mpf('0.23') rounds down)
C = mp.mpf(iv.mpf(sys.argv[1] if (__name__ == "__main__" and len(sys.argv) > 1) else "0.23").b)
assert C < mp.mpf(1) / 4, "the bounds need 1 - 4C > 0"
NZ = 60
ONE = iv.mpf(1)
TWO = iv.mpf(2)


def lo(v):
    return mp.mpf(v.a)


def hi(v):
    return mp.mpf(v.b)


def box_bound(xa, xb, ya, yb, Ma, Mb, Ta, Tb):
    """rigorous upper bound of the criterion over the box, or None if the box holds no feasible point"""
    X = iv.mpf([xa, xb]); Y = iv.mpf([ya, yb]); Mr = iv.mpf([Ma, Mb]); Tr = iv.mpf([Ta, Tb])
    rho = ONE - X - Y
    # ---- h_j bounds ----
    gx_lo = lo(iv.mpf(xa) / (ONE - TWO * iv.mpf(ya) - TWO * iv.mpf(xa)))
    gx_hi = hi(iv.mpf(xb) / (ONE - TWO * iv.mpf(yb) - TWO * iv.mpf(xb)))
    # Jensen: int g_y dnu >= rho*g_y(Mr/rho) = rho^2/(rho(1-2y) - 2 Mr); increasing in y and Mr, so use ya, Ma
    jen = []
    for r_ in (lo(rho), hi(rho)):        # rho^2/(rho c - 2m) is not monotone in rho: take the min over the rho-interval ends
        R_ = iv.mpf(r_)                   # and its interior critical point rho = 4m/c (below)
        jen.append(lo(R_ * R_ / (R_ * (ONE - TWO * iv.mpf(ya)) - TWO * iv.mpf(Ma))))
    cc = ONE - TWO * iv.mpf(ya)
    rc = 4 * iv.mpf(Ma) / cc
    if lo(rc) <= hi(rho) and hi(rc) >= lo(rho):
        jen.append(lo(4 * iv.mpf(Ma) / (cc * cc) * 2 * ONE))   # value at the critical point: 8m/c^2
    J_lo = max(min(jen), mp.mpf(0))
    # two-moment bounds via Hermite interpolation (g = 1/(c - 2z) has g''' > 0):
    #   upper: Q interpolating g_yb at t, t, yb satisfies Q >= g_yb on [0, yb] (error g'''/6 (z-t)^2 (z-yb) <= 0)
    #   lower: Q interpolating g_ya at 0, s, s satisfies Q <= g_ya on [0, yb] (error g'''/6 z (z-s)^2 >= 0)
    rc_ = float(1 - (xa + xb) / 2 - (ya + yb) / 2); mu1 = float((Ma + Mb) / 2) / rc_; mu2 = float((Ta + Tb) / 2) / rc_
    ybf = float(yb)
    t = (ybf * mu1 - mu2) / (ybf - mu1) if ybf - mu1 > 1e-12 else 0.0
    t = mp.mpf(min(max(t, 0.0), 0.999 * ybf))
    cU = ONE - TWO * iv.mpf(yb)
    gt = ONE / (cU - TWO * iv.mpf(t)); dgt = TWO / (cU - TWO * iv.mpf(t)) ** 2; gb = ONE / (cU - TWO * iv.mpf(yb))
    K = (gb - gt - dgt * (iv.mpf(yb) - iv.mpf(t))) / (iv.mpf(yb) - iv.mpf(t)) ** 2
    ch_hi = hi(rho * (gt - dgt * iv.mpf(t) + K * iv.mpf(t) ** 2) + Mr * (dgt - TWO * K * iv.mpf(t)) + Tr * K)
    s_ = mu2 / mu1 if mu1 > 1e-12 else 0.0
    if s_ > 1e-9:
        s_ = mp.mpf(min(s_, ybf))
        gs = ONE / (cc - TWO * iv.mpf(s_)); dgs = TWO / (cc - TWO * iv.mpf(s_)) ** 2; g0 = ONE / cc
        K2 = (g0 - gs + dgs * iv.mpf(s_)) / iv.mpf(s_) ** 2
        J_lo = max(J_lo, lo(rho * (gs - dgs * iv.mpf(s_) + K2 * iv.mpf(s_) ** 2) + Mr * (dgs - TWO * K2 * iv.mpf(s_)) + Tr * K2))
    hj_lo = lo(iv.mpf(gx_lo) + iv.mpf(J_lo))
    hj_hi = hi(iv.mpf(gx_hi) + iv.mpf(ch_hi))
    # kappa = y/((1-2x-2y)(1+h_j)): y/(1-2x-2y) increasing in x, y
    k_lo = lo(iv.mpf(ya) / ((ONE - TWO * iv.mpf(xa) - TWO * iv.mpf(ya)) * (ONE + iv.mpf(hj_hi))))
    k_hi = hi(iv.mpf(yb) / ((ONE - TWO * iv.mpf(xb) - TWO * iv.mpf(yb)) * (ONE + iv.mpf(hj_lo))))
    # ---- per-cell upper bounds of Phi(z), z in [0, yb] ----
    cells = []
    for k in range(NZ):
        z0 = yb * (1 - (mp.mpf(NZ - k) / NZ) ** 2)
        z1 = yb if k == NZ - 1 else yb * (1 - (mp.mpf(NZ - k - 1) / NZ) ** 2)
        if lo(iv.mpf(z0) * iv.mpf(z0)) > Mb:   # an atom z needs z^2 <= Mr
            continue
        Z = iv.mpf([z0, z1])
        A1 = ONE / (ONE - TWO * iv.mpf(xb) - TWO * iv.mpf(z1))     # >= 1/(1-2x-2z) on the cell
        B1 = ONE / (ONE - TWO * iv.mpf(ya) - TWO * iv.mpf(z0))     # <= 1/(1-2y-2z) on the cell
        a_up = hi(A1 - iv.mpf(k_lo) * B1)
        if a_up <= 0:                      # then a(z) <= 0 for every kappa >= k_lo
            cells.append((z0, z1, A1, B1, None))
            continue
        # h_r lower bound
        t1 = lo(iv.mpf(xa) / (ONE - TWO * iv.mpf(z0) - TWO * iv.mpf(xa)))
        t2 = lo(iv.mpf(ya) / (ONE - TWO * iv.mpf(z0) - TWO * iv.mpf(ya)))
        rr = rho - Z
        rr = iv.mpf([max(lo(rr), mp.mpf(0)), max(hi(rr), mp.mpf(0))])
        m = Mr - Z * Z
        m_lo = max(lo(m), mp.mpf(0))
        # Jensen for the rest: rr^2/(rr(1-2z) - 2m) >= rr^2/(rr(1-2z0) - 2 m_lo); minimise over rr in its interval
        c0 = ONE - TWO * iv.mpf(z0)
        cand = []
        for r_ in (lo(rr), hi(rr)):
            R_ = iv.mpf(r_)
            den = R_ * c0 - TWO * iv.mpf(m_lo)
            cand.append(lo(R_ * R_ / den) if lo(den) > 0 else mp.mpf(0))
        rc = 4 * iv.mpf(m_lo) / c0
        if lo(rc) <= hi(rr) and hi(rc) >= lo(rr):
            cand.append(lo(8 * iv.mpf(m_lo) / (c0 * c0)))
        t3 = max(min(cand), mp.mpf(0))
        # Hermite minorant (0, s, s) of g_z0(w) = 1/(1 - 2 z0 - 2 w) <= g_z(w) applied to the rest of nu
        # (mass rho - z, moments Mr - z^2, Tr - z^3); valid for any s > 0 (error g'''/6 w (w - s)^2 >= 0)
        zc = float((z0 + z1) / 2); m1c = float((Ma + Mb) / 2) - zc * zc; m2c = float((Ta + Tb) / 2) - zc ** 3
        if m1c > 1e-12 and m2c > 0:
            sq = mp.mpf(min(m2c / m1c, float(yb)))
            gs = ONE / (c0 - TWO * iv.mpf(sq)); dgs = TWO / (c0 - TWO * iv.mpf(sq)) ** 2; g0_ = ONE / c0
            K3 = (g0_ - gs + dgs * iv.mpf(sq)) / iv.mpf(sq) ** 2
            T3 = Tr - Z ** 3
            T3 = iv.mpf([max(lo(T3), mp.mpf(0)), max(hi(T3), mp.mpf(0))])
            M3_ = iv.mpf([m_lo, max(hi(m), mp.mpf(0))])
            t3 = max(t3, lo(rr * (gs - dgs * iv.mpf(sq) + K3 * iv.mpf(sq) ** 2) + M3_ * (dgs - TWO * K3 * iv.mpf(sq)) + T3 * K3))
        cells.append((z0, z1, A1, B1, ONE + iv.mpf(t1) + iv.mpf(t2) + iv.mpf(t3)))   # last entry: lower bound of 1 + h_r
    if not cells:
        return None
    # The criterion f(kappa) = kappa + sum_r p_r max(0, A_r - kappa B_r)/(1 + h_r) is convex in kappa, so over
    # kappa in [k_lo, k_hi] it is at most max(f(k_lo), f(k_hi)); bound each endpoint with the same kappa throughout.
    best = None
    for kap in (k_lo, k_hi):
        cp = []
        for z0, z1, A1, B1, H in cells:
            if H is None:
                cp.append((z0, z1, mp.mpf(0))); continue
            a = hi(A1 - iv.mpf(kap) * B1)
            cp.append((z0, z1, mp.mpf(hi(iv.mpf(a) / H)) if a > 0 else mp.mpf(0)))
        v = _kappa_bound(kap, cp, xa, xb, ya, yb, Ma, Mb, Ta, Tb, rho, Mr, Tr)
        best = v if best is None or v > best else best
    return best


def _kappa_bound(kap, cells, xa, xb, ya, yb, Ma, Mb, Ta, Tb, rho, Mr, Tr):
    """upper bound of kap + sum_r p_r Phi_kap(p_r) given per-cell upper bounds pu of Phi_kap"""
    # ---- quadratic majorant: min t s.t. q >= pu at cell ends, t >= L0 rho + l1 Mr + l2 Tr at box corners ----
    A = []; bvec = []
    for z0, z1, pu in cells:
        for z in (float(z0), float(z1)):
            A.append([-1.0, -z, -z * z, 0.0]); bvec.append(-float(pu))
    for x_ in (float(xa), float(xb)):
        for y_ in (float(ya), float(yb)):
            for M_ in (float(Ma), float(Mb)):
                for T_ in (float(Ta), float(Tb)):
                    A.append([1 - x_ - y_, M_, T_, -1.0]); bvec.append(0.0)
    res = linprog([0, 0, 0, 1.0], A_ub=np.array(A), b_ub=np.array(bvec), bounds=[(None, None)] * 4, method="highs")
    # always-valid fallback: Phi <= max over cells of pu on [0, yb], so sum_r p_r Phi(p_r) <= rho * max pu
    fb = hi(iv.mpf(kap) + rho * iv.mpf(max(pu for _, _, pu in cells)))
    if res.status != 0:
        return fb
    l0, l1, l2 = [mp.mpf(v) for v in res.x[:3]]
    slack = mp.mpf(0)
    for z0, z1, pu in cells:
        qv = [lo(iv.mpf(l0) + iv.mpf(l1) * iv.mpf(z) + iv.mpf(l2) * iv.mpf(z) ** 2) for z in (z0, z1)]
        if l2 > 0 and z0 < -l1 / (2 * l2) < z1:          # interior vertex of a convex quadratic
            qv.append(lo(iv.mpf(l0) - iv.mpf(l1) ** 2 / (4 * iv.mpf(l2))))
        slack = max(slack, hi(iv.mpf(pu) - iv.mpf(min(qv))))
    L0 = hi(iv.mpf(l0) + iv.mpf(slack))
    outer = hi(iv.mpf(L0) * rho + iv.mpf(l1) * Mr + iv.mpf(l2) * Tr)
    return min(fb, mp.mpf(hi(iv.mpf(kap) + iv.mpf(outer))))


import hashlib as _hl
with open(__file__, "rb") as _fh:
    _CODE_HASH = _hl.sha256(_fh.read()).hexdigest()


def run(nx=4, ny=4, nm=4, nt=3, maxdepth=40, verbose=True, slabs=None, ckpt=None, ckpt_every=2000):
    """slabs: optional list of x-slab indices (0..nx-1) to check; the full claim needs every slab.
    ckpt: optional pickle path; the pending stack and counters are saved atomically every ckpt_every boxes and a run resumes from it."""
    import os, pickle
    t0 = time.time(); stack = []; t_prev = 0.0
    for a in (range(nx) if slabs is None else slabs):
        xa = C * a / nx; xb = C if a == nx - 1 else C * (a + 1) / nx
        for b_ in range(ny):
            ya = C * b_ / ny; yb = C if b_ == ny - 1 else C * (b_ + 1) / ny
            Mtop = yb * (1 - xa - ya)
            for c_ in range(nm):
                Ma = Mtop * c_ / nm; Mb = Mtop if c_ == nm - 1 else Mtop * (c_ + 1) / nm
                Tlo = Ma * Ma / (1 - xa - ya); Thi = yb * Mb
                for d_ in range(nt):
                    Ta = Tlo + (Thi - Tlo) * d_ / nt
                    Tb = Thi if d_ == nt - 1 else Tlo + (Thi - Tlo) * (d_ + 1) / nt
                    stack.append((xa, xb, ya, yb, Ma, Mb, Ta, Tb, 0))
    n = 0; worst = mp.mpf(0); maxd = 0
    if ckpt and os.path.exists(ckpt):
        with open(ckpt, "rb") as fh:
            st = pickle.load(fh)
        assert st["C"] == C and st["slabs"] == slabs, "checkpoint is for another run"
        assert st.get("code") == _CODE_HASH, "checkpoint was written by another version of this script"
        stack, n, worst, maxd, t_prev = st["stack"], st["n"], st["worst"], st["maxd"], st["elapsed"]
        print(f"  resumed from {ckpt}: {n} boxes, queue {len(stack)}", flush=True)
    while stack:
        if ckpt and n % ckpt_every == 0 and n > 0:
            with open(ckpt + ".tmp", "wb") as fh:
                pickle.dump({"code": _CODE_HASH, "C": C, "slabs": slabs, "stack": stack, "n": n, "worst": worst, "maxd": maxd, "elapsed": t_prev + time.time() - t0}, fh)
            os.replace(ckpt + ".tmp", ckpt)
        xa, xb, ya, yb, Ma, Mb, Ta, Tb, d = stack.pop()
        n += 1
        # skip boxes with no feasible point: Mr <= y rho, rho Tr >= Mr^2, Tr <= y Mr
        tol = 1 + mp.mpf("1e-20")      # skip only boxes that are clearly infeasible (rounding margin)
        # (atoms lie in [0, min(y, sqrt(Mr))], so Tr <= min(y, sqrt(Mr)) Mr)
        if Ma > yb * (1 - xa - ya) * tol or Ta > min(yb, mp.sqrt(Mb)) * Mb * tol or Tb * (1 - xa - ya) * tol < Ma * Ma:
            continue
        # integrality: entries <= y summing to rho have sum of squares <= k y^2 + (rho - k y)^2 for every integer k >= 0
        # (the maximum is the value at k = floor(rho/y)); it increases with y and rho, so evaluate at yb, rho_max = 1 - xa - ya
        rh = 1 - xa - ya; kq = int(mp.floor(rh / yb)) if yb > 0 else 0
        if Ma > hi(kq * iv.mpf(yb) ** 2 + (iv.mpf(rh) - kq * iv.mpf(yb)) ** 2) * tol:
            continue
        bd = box_bound(xa, xb, ya, yb, Ma, Mb, Ta, Tb)
        if bd is None or bd < 1:
            if bd is not None:
                worst = max(worst, bd)
            continue
        if d >= maxdepth:
            print("FAIL", [float(v) for v in (xa, xb, ya, yb, Ma, Mb, Ta, Tb)], float(bd), flush=True)
            return False
        maxd = max(maxd, d + 1)
        wx = (xb - xa) / C; wy = (yb - ya) / C
        wm = (Mb - Ma) / max(yb * (1 - xa - ya), mp.mpf("1e-30")); wt = (Tb - Ta) / max(yb * Mb, mp.mpf("1e-30"))
        w = [wx, wy, wm, wt]; kk = int(np.argmax([float(v) for v in w]))
        box = [xa, xb, ya, yb, Ma, Mb, Ta, Tb]
        mid = (box[2 * kk] + box[2 * kk + 1]) / 2
        L = box.copy(); H = box.copy(); L[2 * kk + 1] = mid; H[2 * kk] = mid
        stack += [tuple(L) + (d + 1,), tuple(H) + (d + 1,)]
        if verbose and n % 500 == 0:
            print(f"  {n} boxes, queue {len(stack)}, initial boxes left {sum(1 for e in stack if e[-1] == 0)}, depth {maxd}, worst {float(worst):.4f}, {time.time() - t0:.0f}s", flush=True)
    print(f"C={C}, x-slabs {list(range(nx)) if slabs is None else slabs}: all boxes verified, {n} boxes, largest bound {float(worst):.4f}, depth {maxd}, {time.time() - t0:.0f}s", flush=True)
    return True


if __name__ == "__main__":
    sl = [int(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 and sys.argv[2] != "all" else None
    raise SystemExit(0 if run(slabs=sl, ckpt=sys.argv[3] if len(sys.argv) > 3 else None) else 1)
