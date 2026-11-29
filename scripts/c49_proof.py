"""Theorem C49 (notes/proofs/c49.md): for k = 2, U(p) = min(e2, S1/2, 1) <= R* Pbar(n,2,p) for all p, R* = 1.50714...

Computer-assisted parts of the proof of Lemma C (G >= 0 on the domain D):
  bb_region()   part (iii): interval branch-and-bound over (mu, w, v, t) in [0.44, 2] x [0,1]^3 outside the box N,
                vectorised interval arithmetic with outward rounding (numpy nextafter).
  n_checks()    part (iv): inside N, the slope condition (C2), b1 - m >= 0, m(mu,E) <= mu/2 (mpmath interval arithmetic),
                and F >= 0 on Q (strip monotonicity + mean-value branch-and-bound).
  lp_sanity()   exact-LP sanity check of U/Pbar <= R* on random small instances (not part of the proof).
Parts (i) mu >= 2 and (ii) mu <= 0.44 are analytic (see the notes), as is the reduction to C49_1 at b = 1.
Run: python -m scripts.c49_proof [--quick]   (full run: long, see notes; --quick: N checks and the LP sanity check only)
"""
import sys
import time
import itertools
import numpy as np
import mpmath as mp
import sympy as sp
from mpmath import iv

INF=np.inf
def dn(x): return np.nextafter(x,-INF)
def up(x): return np.nextafter(x,INF)
class I:
    __slots__=('lo','hi')
    def __init__(s,lo,hi=None):
        s.lo=np.asarray(lo,float); s.hi=np.asarray(lo if hi is None else hi,float)
    def __add__(a,b):
        b=b if isinstance(b,I) else I(b); return I(dn(a.lo+b.lo),up(a.hi+b.hi))
    __radd__=__add__
    def __neg__(a): return I(-a.hi,-a.lo)
    def __sub__(a,b):
        b=b if isinstance(b,I) else I(b); return I(dn(a.lo-b.hi),up(a.hi-b.lo))
    def __rsub__(a,b): return I(b)-a
    def __mul__(a,b):
        b=b if isinstance(b,I) else I(b)
        p=np.stack([a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi])
        return I(dn(p.min(0)),up(p.max(0)))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=b if isinstance(b,I) else I(b)
        assert (b.lo>0).all()
        p=np.stack([a.lo/b.lo,a.lo/b.hi,a.hi/b.lo,a.hi/b.hi])
        return I(dn(p.min(0)),up(p.max(0)))
def imin(*xs): return I(np.minimum.reduce([x.lo if isinstance(x,I) else np.full_like(xs[0].lo,x) for x in xs]),
                        np.minimum.reduce([x.hi if isinstance(x,I) else np.full_like(xs[0].lo,x) for x in xs]))
def imax(*xs): return I(np.maximum.reduce([x.lo if isinstance(x,I) else np.full_like(xs[0].lo,x) for x in xs]),
                        np.maximum.reduce([x.hi if isinstance(x,I) else np.full_like(xs[0].lo,x) for x in xs]))
C_LO=1.5071411506052476   # <= R* (R* = 1.50714115060524768...)
C=I(dn(C_LO),dn(C_LO))
def G_lower(mu,w,v,t):
    one=I(np.ones_like(mu.lo))
    mn1=imin(mu,1.0)
    m=w*mn1
    b=m+(one-m)*v
    E=(mu-m)*(mu+t*m)*0.5
    K=imin(one, mu-m*(mu-m))
    a=[E, mu*0.5, one]; s=[mu, I(np.full_like(mu.lo,0.5)), I(np.zeros_like(mu.lo))]
    # differences a_i - a_j computed from formulas
    d={}
    d[(0,1)]=((mu-m)*(mu+t*m)-mu)*0.5; d[(1,0)]=-d[(0,1)]
    d[(0,2)]=E-one; d[(2,0)]=-d[(0,2)]
    # mu/2 - 1 is exact in floating point for 1 <= mu <= 2 (mu*0.5 exact, then Sterbenz); keep it unrounded there so the
    # exact zero at mu = 2 is not pushed below 0 by outward rounding
    d12=mu*0.5-one
    ex=(mu.lo>=1.0)&(mu.hi<=2.0)
    d[(1,2)]=I(np.where(ex,mu.lo*0.5-1.0,d12.lo),np.where(ex,mu.hi*0.5-1.0,d12.hi)); d[(2,1)]=-d[(1,2)]
    mx1=imax(mu,1.0)
    rho=E/(mx1*mx1)
    UR=imin(E,mu*0.5,one)
    M=imax(UR,C*rho)
    best=np.full_like(mu.lo,-INF)
    for j in range(3):
        # U_R - a_j = min(0, a_i - a_j)
        z=I(np.zeros_like(mu.lo))
        URmj=imin(z,*[d[(i,j)] for i in range(3) if i!=j])
        Mmj=imax(URmj, C*rho-a[j])
        slope=C*K-M-s[j]
        lj=(Mmj+b*slope).lo
        # both parts provably >= 0 (b >= 0): the piece is >= 0 exactly; avoids rounding 0 down to -1e-323 at b = 0
        lj=np.where((Mmj.lo>=0)&(slope.lo>=0),np.maximum(lj,0.0),lj)
        best=np.maximum(best,lj)
    return best
# extremal point in (mu,w,v,t)
MU=0.6523297993822069; MS=0.27904115564596792; WS=MS/MU
NBOX=dict(mu=(MU-0.01,MU+0.01),w=(WS-0.03,WS+0.03),v=(0.9,1.0),t=(0.9,1.0))
def inside_N(B):
    return ((B[:,0]>=NBOX['mu'][0])&(B[:,1]<=NBOX['mu'][1])&(B[:,2]>=NBOX['w'][0])&(B[:,3]<=NBOX['w'][1])
            &(B[:,4]>=NBOX['v'][0])&(B[:,6]>=NBOX['t'][0]))
def bb_region(mu0=0.44, mu1=2.0, maxboxes=2_000_000_000, batch=200_000):
    t0=time.time()
    g=np.linspace(mu0,mu1,13); u=np.linspace(0,1,5)
    B=np.array([[g[i],g[i+1],u[j],u[j+1],u[k],u[k+1],u[l],u[l+1]] for i in range(12) for j in range(4) for k in range(4) for l in range(4)])
    depth=np.zeros(len(B),int)
    total=0; inN=0; maxd=0; it=0
    while len(B):
        take=B[-batch:]; dt=depth[-batch:]; B=B[:-batch] if len(B)>batch else B[:0]; depth=depth[:-batch] if len(depth)>batch else depth[:0]
        nin=inside_N(take); inN+=nin.sum(); take=take[~nin]; dt=dt[~nin]
        it+=1
        if len(take):
            gl=G_lower(I(take[:,0],take[:,1]),I(take[:,2],take[:,3]),I(take[:,4],take[:,5]),I(take[:,6],take[:,7]))
            ok=gl>=0; total+=ok.sum()
            bad=take[~ok]; bd=dt[~ok]
            if len(bad):
                if bd.max()>70:
                    i=int(np.argmax(bd)); print('FAIL: depth exceeded at',bad[i],gl[~ok][i],flush=True); return False
                maxd=max(maxd,bd.max()+1)
                wid=np.stack([(bad[:,1]-bad[:,0])/2,bad[:,3]-bad[:,2],bad[:,5]-bad[:,4],bad[:,7]-bad[:,6]],1)
                k=np.argmax(wid,1)
                lo=bad.copy(); hi=bad.copy()
                for kk in range(4):
                    sel=k==kk; mid=(bad[sel,2*kk]+bad[sel,2*kk+1])/2
                    lo[sel,2*kk+1]=mid; hi[sel,2*kk]=mid
                B=np.concatenate([B,lo,hi]); depth=np.concatenate([depth,bd+1,bd+1])
        if it%200==0: print(f'  it {it}: certified {total}, in N {inN}, queue {len(B)}, max depth {maxd}, {time.time()-t0:.0f}s',flush=True)
        if total>maxboxes: print('too many boxes',flush=True); return False
    print(f'mu in [{mu0}, {mu1}]: certified {total} boxes, {inN} boxes inside N, max depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    return True

# ---------------- part (iv): inside N ----------------
def _grid(a, b, n):
    return [iv.mpf([a + (b - a) * k / n, a + (b - a) * (k + 1) / n]) for k in range(n)]


def n_checks(verbose=True):
    iv.dps = 30
    CI = iv.mpf(['1.5071411506052476831', '1.5071411506052476832'])  # encloses R*
    MUs = mp.mpf('0.65232979938220694001')
    WSs = mp.mpf('0.279041155645967919') / MUs
    # N must match NBOX used by bb_region
    assert abs(NBOX['mu'][0] - float(MUs - mp.mpf('0.01'))) < 1e-12 and abs(NBOX['w'][1] - float(WSs + mp.mpf('0.03'))) < 1e-12
    assert NBOX['v'][0] >= 0.9 and NBOX['t'][0] >= 0.9
    mu_r = (MUs - mp.mpf('0.01'), MUs + mp.mpf('0.01'))
    w_r = (WSs - mp.mpf('0.03'), WSs + mp.mpf('0.03'))
    t_r = (mp.mpf('0.9'), mp.mpf(1))
    ok = True
    Emax, worstC2, minb1m = mp.mpf(0), -mp.inf, mp.inf
    for Mu in _grid(*mu_r, 20):
        for W in _grid(*w_r, 20):
            for T in _grid(*t_r, 10):
                m = W * Mu
                E = (Mu - m) * (Mu + T * m) / 2
                K = Mu - m * (Mu - m)
                worstC2 = max(worstC2, (CI * K - CI * E - Mu).b)
                Emax = max(Emax, E.b)
                minb1m = min(minb1m, ((Mu / 2 - E) / (Mu - mp.mpf(0.5)) - m).a)
    ok &= worstC2 < 0 and minb1m >= 0 and (WSs + mp.mpf('0.03')) < mp.mpf('0.5') and mu_r[0] > 0.5 and mu_r[1] < 1
    UMAX = mp.mpf('0.017')
    ok &= Emax <= (1 - mu_r[1]) / 2 + UMAX  # Q covers the E-range of N
    # F on Q, variable u = E - (1-mu)/2
    mu, u, c = sp.symbols('mu u c')
    E = (1 - mu) / 2 + u
    msym = sp.sqrt(mu ** 2 - 2 * E)
    b1 = (mu / 2 - E) / (mu - sp.Rational(1, 2))
    Ksym = mu - msym * mu + msym ** 2
    F = c * (b1 * Ksym + (1 - b1) * E) - (b1 + mu) / 2
    mods = [{'sqrt': iv.sqrt, 'mpf': iv.mpf}, 'mpmath']
    fF = sp.lambdify((mu, u, c), F, modules=mods)
    fu = sp.lambdify((mu, u, c), sp.diff(F, u), modules=mods)
    fmu = sp.lambdify((mu, u, c), sp.diff(F, mu), modules=mods)
    fm = sp.lambdify((mu, u), msym - mu / 2, modules=mods)
    worst_mm = max(fm(Mu, U).b for Mu in _grid(*mu_r, 40) for U in _grid(mp.mpf(0), UMAX, 40))
    ok &= worst_mm <= 0
    a, b = MUs - mp.mpf('0.001'), MUs + mp.mpf('0.001')
    strip = min(fu(Mu, U, CI).a for Mu in _grid(a, b, 20) for U in _grid(mp.mpf(0), UMAX, 40))
    ok &= strip >= 0

    def bbF(lo, hi):
        stack, n = [(lo, hi, mp.mpf(0), UMAX, 0)], 0
        while stack:
            ma, mb, ua, ub, d = stack.pop()
            n += 1
            Mu, U = iv.mpf([ma, mb]), iv.mpf([ua, ub])
            mc, uc = (ma + mb) / 2, (ua + ub) / 2
            val = fF(iv.mpf(mc), iv.mpf(uc), CI) + fmu(Mu, U, CI) * (Mu - mc) + fu(Mu, U, CI) * (U - uc)
            if val.a > 0:
                continue
            if d > 40:
                return False, n
            if mb - ma >= ub - ua:
                stack += [(ma, mc, ua, ub, d + 1), (mc, mb, ua, ub, d + 1)]
            else:
                stack += [(ma, mb, ua, uc, d + 1), (ma, mb, uc, ub, d + 1)]
        return True, n
    ok1, n1 = bbF(mu_r[0], a)
    ok2, n2 = bbF(b, mu_r[1])
    ok &= ok1 and ok2
    if verbose:
        print(f"N checks: (C2) max slope {mp.nstr(worstC2, 4)} < 0; min(b1 - m) {mp.nstr(minb1m, 4)} >= 0; "
              f"max(m(mu,E) - mu/2) {mp.nstr(worst_mm, 4)} <= 0; strip min dF/dE {mp.nstr(strip, 4)} >= 0; "
              f"F > 0 off the strip on {n1 + n2} boxes  {'OK' if ok else 'FAIL'}")
    return ok


# ---------------- sanity check against the exact LP (not part of the proof) ----------------
def lp_sanity(trials=150, seed=0):
    sys.path.insert(0, "src")
    from pwbound.general import float_tight
    R = 1.5071411506052476
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        n = int(rng.integers(2, 8))
        p = rng.random(n) ** rng.choice([0.3, 1, 3])
        if rng.random() < 0.3:
            p[0] = 1.0
        s = p.sum()
        e2 = (s * s - (p * p).sum()) / 2
        U = min(e2, s / 2, 1)
        P = float_tight(list(p), 2)[0]
        if P > 1e-9:
            worst = max(worst, U / P)
    ok = worst <= R + 1e-7
    print(f"LP sanity: max U/Pbar over {trials} random instances = {worst:.5f} <= R* = {R:.5f}  {'OK' if ok else 'FAIL'}")
    return ok


def main(quick=False):
    ok = n_checks()
    ok &= lp_sanity(trials=60 if quick else 300)
    if quick:
        print("(quick mode: branch-and-bound of part (iii) skipped)")
    else:
        ok &= bb_region()
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main(quick="--quick" in sys.argv) else 1)
