"""Theorem K3 (notes/proofs/k3.md): V_3(p) = min(1, e2(p minus its largest entry)) <= 3.1 * Pbar(n,3,p) for all p.

Computer-assisted part: interval branch-and-bound proving Lemma K3 (c3*LB - min(1,E) >= 0, c3 = 3.1) for mu in [0.67, 6.5];
the cases mu <= 0.67 and mu >= 6.3 are analytic (see the notes). Uses Theorem C49 for the k = 2 branch.
Run: python -m scripts.k3_proof   (about 15 minutes on one core)
"""
import numpy as np, time, sys
from scripts.c49_proof import I, imin, imax, dn, up
C3=3.1   # certified constant (Theorem K3); earlier versions certified 3.4 (no Theorem S bound) and 3.2 (decomposition only for max <= S/5)
# fl(3.1) is slightly above 3.1: multiply by the float below 3.1, divide (induction hypothesis) by fl(3.1) >= 3.1
C3MUL=float(np.nextafter(C3,-np.inf))
RLO=np.nextafter(1.5071411506052476,-np.inf)       # <= R*  (P2R uses U(R)/R*: larger R* gives smaller bound, so use an upper bound!)
RHI=np.nextafter(1.5071411506052477,np.inf)        # >= R*
# theta = j/1024, so theta^2 and theta^3 are exact in floating point
THETAS=np.unique(np.round(np.concatenate([np.linspace(0.05,1,40),np.geomspace(0.05,1,30)])*1024)/1024)
THREE=None  # set below
def zeros(x): return I(np.zeros_like(x.lo))
def _three(x): return I(np.full_like(x.lo,3.0))
def pk(S,e2,Etop,mx):
    """lower bound (array) of the triple-packing value max over theta, certified validity"""
    global THREE
    THREE=_three(S)
    best=np.zeros_like(S.lo)
    P2=imax(S*S-e2*2.0, 0.0)
    for th in THETAS:
        t=float(th)
        St=S*t; E2=e2*(t*t); Q2=P2*(t*t); M=mx*t
        if (St.lo<=0).all(): continue
        Spos=I(np.maximum(St.lo,1e-300),np.maximum(St.hi,1e-300))
        sing=St-St*St+E2
        e3hi=(St*E2*3.0-St*St*St+M*Q2)/THREE
        tot=St-E2+e3hi/Spos
        e3lo_a=St*(Etop*(t*t))/THREE
        e3lo_b=(St*E2*3.0-St*St*St+Q2*Q2/Spos)/THREE
        val=imax(e3lo_a,e3lo_b)/Spos
        ok=(sing.lo>=1e-12)&(tot.hi<=1-1e-12)&(St.lo>0)
        best=np.where(ok,np.maximum(best,val.lo),best)
    return best
def thS(S,e2,mx):
    """Theorem S (exactness.md §4) with the triangle decomposition of C63(d): if max <= 0.21 S (scale invariant),
    theta*S <= 2 (so every LOO <= 2) and 1 - theta*S + 2 theta^2 e2/3 >= 0, then Pbar_3 >= Pbar_3(theta q) = theta^2 e2/3."""
    best=np.zeros_like(S.lo)
    okE=(mx*100.0-S*21.0).hi<=0     # max <= 0.21 S  (C63(d), scripts/e3_two_moment.py)
    THREE=I(np.full_like(S.lo,3.0))
    for th in THETAS:
        t=float(th); St=S*t; E2=e2*(t*t)
        cond=(1.0-St+E2*2.0/THREE)
        ok=okE&(St.hi<=2.0)&(cond.lo>=1e-12)
        best=np.where(ok,np.maximum(best,(E2/THREE).lo),best)
    return best
def G3_lower(mu,w,v,t):
    one=I(np.ones_like(mu.lo))
    m=w*imin(mu,1.0); b=m+(one-m)*v
    E=(mu-m)*(mu+t*m)*0.5
    V3p=imin(E,one)
    UR=imin(E,mu*0.5,one)
    mx1=imax(mu,1.0)
    P2R=imax(UR/I(np.full_like(mu.lo,RHI)), E/(mx1*mx1))
    ER=imax(E-m*(mu-m),0.0); V3R=imin(ER,one)
    P3R_lo=np.maximum.reduce([(V3R/I(np.full_like(mu.lo,C3))).lo, pk(mu,E,ER,m), thS(mu,E,m)])
    branch=dn((b*P2R).lo + ((one-b)*I(P3R_lo,P3R_lo)).lo)   # b,(1-b)>=0; sum rounded down
    S1=b+mu; e2=E+b*mu
    top=np.maximum(pk(S1,e2,E,b),thS(S1,e2,b))
    LB=np.maximum(branch,top)
    g=dn(dn(C3MUL*LB) - V3p.hi)
    # second certificate (no cancellation as E -> 0): V3 <= E and LB >= b*E/max(1,mu)^2, so G3 >= E*(C3*b - max(1,mu)^2)/max(1,mu)^2
    cert2=((b*C3MUL)-mx1*mx1).lo>=0
    # small mass (analytic, Theorem K): S1 <= 1 gives Pbar_3 >= e3/e1 >= E/3, and C3 >= 3
    cert2=cert2|(S1.hi<=1.0)
    return np.where(cert2,np.maximum(g,0.0),g)
def run(mu0,mu1,batch=100_000,maxdepth=60,verbose=False):
    t0=time.time()
    g=np.linspace(mu0,mu1,25); u=np.linspace(0,1,5)
    B=np.array([[g[i],g[i+1],u[j],u[j+1],u[k],u[k+1],u[l],u[l+1]] for i in range(24) for j in range(4) for k in range(4) for l in range(4)])
    depth=np.zeros(len(B),int); total=0; it=0; maxd=0
    while len(B):
        take=B[-batch:]; dt=depth[-batch:]; B=B[:-batch] if len(B)>batch else B[:0]; depth=depth[:-batch] if len(depth)>batch else depth[:0]
        it+=1
        gl=G3_lower(I(take[:,0],take[:,1]),I(take[:,2],take[:,3]),I(take[:,4],take[:,5]),I(take[:,6],take[:,7]))
        ok=gl>=0; total+=ok.sum(); bad=take[~ok]; bd=dt[~ok]
        if len(bad):
            if bd.max()>maxdepth:
                i=int(np.argmax(bd)); print('FAIL',bad[i],gl[~ok][i],flush=True); return False
            maxd=max(maxd,bd.max()+1)
            wid=np.stack([(bad[:,1]-bad[:,0])/4,bad[:,3]-bad[:,2],bad[:,5]-bad[:,4],bad[:,7]-bad[:,6]],1)
            k=np.argmax(wid,1); lo=bad.copy(); hi=bad.copy()
            for kk in range(4):
                sel=k==kk; mid=(bad[sel,2*kk]+bad[sel,2*kk+1])/2
                lo[sel,2*kk+1]=mid; hi[sel,2*kk]=mid
            B=np.concatenate([B,lo,hi]); depth=np.concatenate([depth,bd+1,bd+1])
        if it%100==0 and verbose: print(f'  it {it}: certified {total}, queue {len(B)}, depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    print(f'mu in [{mu0},{mu1}]: certified {total} boxes, max depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    return True
def main():
    # analytic outside: mu <= 0.67 (then b >= 0.33 >= 1/C3 or S1 <= 1) and mu >= 6.3 (packing with theta = 2/(S+b))
    ok = all(run(a, b) for a, b in [(0.67, 1.2), (1.2, 1.6), (1.6, 2.4), (2.4, 6.5)])
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
