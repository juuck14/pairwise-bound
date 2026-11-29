"""Theorem K4 (notes/proofs/k4.md): V_4(p) = min(1, e2(p minus its two largest entries)) <= c4 * Pbar(n,4,p),
certified for c4 = 9 (and earlier c4 = 10); c4 = 8 is being attempted.

Computer-assisted part: interval branch-and-bound proving Lemma K4 (c4*LB >= min(1,E1)) for b < C3/C4, r <= 2;
b >= C3/C4 (= 1/3 for c4 = 9 with the sharp K3, C3 = 3) and E1 > 1 are reduced analytically (see the notes).
Uses Theorems K3 (sharp) and C49. The constant c4 is read from K4_C4 (default 8.0).
For each box the packing scale theta is chosen at the box centre in floating point (the best grid value and three
smaller ones); any theta gives a valid bound, so this only affects speed. Interval arithmetic with outward rounding.
Run: K4_C4=9.0 python -m scripts.k4_proof b0 b1 [checkpoint.npz]  for [0,0.1], [0.1,0.2], [0.2,0.3], [0.3,0.345]
     (the recorded c4 = 9 certificate was assembled from c4 = 8 runs and a c4 = 9 completion; see results/k4_branch_and_bound.txt).
"""
import numpy as np, time, sys, os
from scripts.c49_proof import I, imin, imax, dn, up
C3=3.0; C4=float(os.environ.get('K4_C4','8.0'))   # c4 (exact float: 8 or 9). Theorem K3 (sharp): Pbar_3 >= V_3/3 (exact in floating point). The c4 = 8 run used C3 = 3.1 before this
                 # change (dividing by fl(3.1) >= 3.1 was safe); the c4 = 10 version used C3 = 3.4
# theta = j/1024, so theta^2, theta^3, theta^4 are exact in floating point
TG=np.unique(np.round(np.concatenate([np.linspace(0.05,1,40),np.geomspace(0.05,1,30)])*1024)/1024)
def full(x,v): return I(np.full_like(x.lo,v))
# Note: divisions by the 1e-300 guard can overflow to inf and occasionally give NaN. NaN propagates through
# np.maximum/np.minimum and fails every comparison, so such a box is never certified (it is only split again).
# ---------- float versions for choosing theta ----------
def f_pk3(S,e2,Etop,mx,th):
    St=S*th; E2=e2*th*th; Q2=np.maximum(S*S-2*e2,0)*th*th; M=mx*th
    Sp=np.maximum(St,1e-300)
    e3hi=(3*St*E2-St**3+M*Q2)/3; tot=St-E2+e3hi/Sp; sing=St-St*St+E2
    val=np.maximum(St*Etop*th*th/3,(3*St*E2-St**3+Q2*Q2/Sp)/3)/Sp
    return np.where((sing>=1e-9)&(tot<=1-1e-9)&(St>0),val,-1.0)
def f_pk4(S,e2,Etop2,mx,th):
    St=S*th; E2=e2*th*th; Q2=np.maximum(S*S-2*e2,0)*th*th; M=mx*th
    Sp=np.maximum(St,1e-300); E2p=np.maximum(E2,1e-300)
    P3lo=Q2*Q2/Sp; P3hi=M*Q2
    e3lo=np.maximum((3*St*E2-St**3+P3lo)/3,0); e3hi=(3*St*E2-St**3+P3hi)/3
    xs=np.linspace(0,1,9)[None,:]*M[...,None] if np.ndim(M) else np.linspace(0,1,9)*M
    f=(-xs+2*xs*xs*(St[...,None]-xs)/E2p[...,None]).min(-1)
    sing=1-St+2*e3lo/E2p+f
    P4lo=np.where(Q2>0,P3lo*P3lo/np.maximum(Q2,1e-300),0)
    e4hi=np.minimum(St*e3hi/4,(St*e3hi-E2*Q2+St*P3hi-P4lo)/4)
    tot=St-E2+3*e4hi/E2p
    return np.where((sing>=1e-9)&(tot<=1-1e-9)&(E2>0),Etop2*th*th/6,-1.0)
def best_thetas(fn,args,k=2):
    vals=np.stack([fn(*args,th) for th in TG],0)    # (T,N)
    ib=np.argmax(vals,0)                            # best theta index per box (TG is increasing)
    # the best theta and a few smaller ones (validity is more robust at smaller theta)
    return [TG[np.clip(ib-d,0,len(TG)-1)] for d in (0,1,3,6)]
# ---------- interval versions with per-box theta arrays ----------
def i_pk3(S,e2,Etop,mx,t,X3hi=None):
    THREE=full(S,3.0); P2=imax(S*S-e2*2.0,0.0)
    St=S*t; E2=e2*(t*t); Q2=P2*(t*t); M=mx*t
    Sp=I(np.maximum(St.lo,1e-300),np.maximum(St.hi,1e-300))
    sing=St-St*St+E2; e3hi=(St*E2*3.0-St*St*St+M*Q2)/THREE
    if X3hi is not None: e3hi=I(e3hi.lo,np.minimum(e3hi.hi,(X3hi*(t*t*t)).hi))
    tot=St-E2+e3hi/Sp
    tot=I(tot.lo,np.where(St.lo>=1e-300,tot.hi,np.inf))
    tot_alt=St-E2*(2.0/3.0)   # 3e3 <= S e2 ; (2/3) rounds to nearest: compensate below
    tot=I(tot.lo,np.minimum(tot.hi,up(tot_alt.hi+1e-15)))
    val=imax(St*(Etop*(t*t))/THREE,(St*E2*3.0-St*St*St+Q2*Q2/Sp)/THREE)/Sp
    ok=(sing.lo>=1e-12)&(tot.hi<=1-1e-12)&(St.lo>0)
    return np.where(ok,val.lo,0.0), np.where(ok,t,0.0)
def i_pk4(S,e2,Etop2,mx,t,X3lo=None,X3hi=None,X4hi=None):
    THREE=full(S,3.0); SIX=full(S,6.0); FOUR=full(S,4.0); P2=imax(S*S-e2*2.0,0.0)
    St=S*t; E2=e2*(t*t); Q2=P2*(t*t); M=mx*t
    Sp=I(np.maximum(St.lo,1e-300),np.maximum(St.hi,1e-300)); E2p=I(np.maximum(E2.lo,1e-300),np.maximum(E2.hi,1e-300))
    P3lo=Q2*Q2/Sp; P3hi=M*Q2
    e3lo=imax((St*E2*3.0-St*St*St+P3lo)/THREE,0.0); e3hi=(St*E2*3.0-St*St*St+P3hi)/THREE
    if X3lo is not None: e3lo=I(np.maximum(e3lo.lo,(X3lo*(t*t*t)).lo),np.maximum(e3lo.hi,(X3lo*(t*t*t)).lo))
    if X3hi is not None: e3hi=I(e3hi.lo,np.minimum(e3hi.hi,(X3hi*(t*t*t)).hi))
    fmin=np.full_like(S.lo,np.inf)
    for j in range(8):
        X=I(M.lo*j/8,M.hi*(j+1)/8)
        f=X*(-1.0)+X*X*imax(St-X,0.0)*2.0/E2p   # every coordinate is <= S, so S - x >= 0
        fmin=np.minimum(fmin,f.lo)
    sing=(1.0-St+e3lo*2.0/E2p).lo+fmin
    P4lo=imax(P3lo*P3lo/I(np.maximum(Q2.lo,1e-300),np.maximum(Q2.hi,1e-300)),0.0)
    e4a=St*e3hi/FOUR; e4b=(St*e3hi-E2*Q2+St*P3hi-P4lo)/FOUR
    e4hi=np.minimum(e4a.hi,e4b.hi)
    if X4hi is not None: e4hi=np.minimum(e4hi,(X4hi*(t*t*t*t)).hi)
    tot=(St-E2).hi+(I(e4hi,e4hi)*3.0/E2p).hi
    tot=np.where(E2.lo>=1e-300,tot,np.inf)   # division form only where e2 is provably >= the guard
    tot_alt=(St-E2+St*St*0.25).hi   # e4/e2 <= S^2/12 (scaled), so 3 e4/e2 <= S^2/4 ; no division
    tot=np.minimum(tot,tot_alt)
    val=(Etop2*(t*t))/SIX
    ok=(sing>=1e-12)&(tot<=1-1e-12)   # if e2 = 0 then V4 = 0 and nothing is needed
    return np.where(ok,val.lo,0.0), np.where(ok,t,0.0)
def stats(b,w1,w2,r,t):
    m=b*w1; m2=m*w2; mu=m+m2+r
    Elo=m*m2+(m+m2)*r+imax((r*r-m2*r)*0.5,0.0); Ehi=m*m2+(m+m2)*r+r*r*0.5
    E=imax(Elo+(Ehi-Elo)*t,0.0)      # true E >= Elo >= 0
    E1=imax(E-m*(mu-m),0.0); E2R=imax(E1-m2*(mu-m-m2),0.0)
    # integrality: the rest (mass r) has entries <= m2, so e2(rest) >= k m2 (2r - (k+1) m2)/2 for every integer k >= 0
    # (sum q^2 <= k m2^2 + (r - k m2)^2). Raise the lower ends of E2R = e2(rest), E1 = m2 r + e2(rest), E = m m2 + (m+m2) r + e2(rest).
    k0=np.floor(((r.lo+r.hi)/2)/np.maximum((m2.lo+m2.hi)/2,1e-300))
    cut=np.zeros_like(r.lo)
    for dk in (-1.0,0.0,1.0):
        kk=np.clip(k0+dk,0.0,2.0**40)
        cut=np.maximum(cut,(m2*kk*(r*2.0-m2*(kk+1.0))*0.5).lo)
    raise_lo=lambda X,v: I(np.maximum(X.lo,v),np.maximum(X.hi,v))   # true value >= v, so [max(lo,v), max(hi,v)] still contains it
    E2R=raise_lo(E2R,cut); E1=raise_lo(E1,dn((m2*r).lo+cut)); E=raise_lo(E,dn((m*m2+(m+m2)*r).lo+cut))
    return m,m2,mu,E,E1,E2R
def G4_lower(b,w1,w2,r,t):
    one=full(b,1.0)
    m,m2,mu,E,E1,E2R=stats(b,w1,w2,r,t)
    c=lambda x:(x.lo+x.hi)/2
    th3=best_thetas(f_pk3,(c(mu),c(E),c(E1),c(m)))
    th4R=best_thetas(f_pk4,(c(mu),c(E),c(E2R),c(m)))
    th4p=best_thetas(f_pk4,(c(b+mu),c(E+b*mu),c(E1),c(b)))
    V4p=imin(E1,one); V4R=imin(E2R,one)
    p3b=np.zeros_like(b.lo); t3=np.zeros_like(b.lo)
    THREE=full(b,3.0); TWELVE=full(b,12.0)
    rest=mu-m                                   # mass of R minus its top
    # structured bounds without cancellation: e3(R) = m E1 + e3(R\m) <= m E1 + rest E1/3 ; e4(R) <= m rest E1/3 + rest^2 E1/12
    R3lo=m*E1; R3hi=m*E1+rest*E1/THREE; R4hi=m*rest*E1/THREE+rest*rest*E1/TWELVE
    # e3(p) = b E + e3(R) <= b E + mu E/3 ; e4(p) = b e3(R) + e4(R) <= b R3hi + R4hi
    P3lo_=b*E; P3hi_=b*E+mu*E/THREE; P4hi_=b*R3hi+R4hi
    for th in th3:
        v,tt=i_pk3(mu,E,E1,m,th,X3hi=R3hi); p3b=np.maximum(p3b,v); t3=np.maximum(t3,tt)
    p4R=np.zeros_like(b.lo)
    for th in th4R:
        v,_=i_pk4(mu,E,E2R,m,th,X3lo=R3lo,X3hi=R3hi,X4hi=R4hi); p4R=np.maximum(p4R,v)
    top=np.zeros_like(b.lo); t4=np.zeros_like(b.lo)
    for th in th4p:
        v,tt=i_pk4(b+mu,E+b*mu,E1,b,th,X3lo=P3lo_,X3hi=P3hi_,X4hi=P4hi_); top=np.maximum(top,v); t4=np.maximum(t4,tt)
    P3R=np.maximum((V4p/full(b,C3)).lo,p3b)
    P4R=np.maximum((V4R/full(b,C4)).lo,p4R)
    branch=dn((b*I(P3R,P3R)).lo+((one-b)*I(P4R,P4R)).lo)
    LB=np.maximum(branch,top)
    g=dn(dn(C4*LB)-V4p.hi)
    cert=(t4*t4*C4>=6.0+1e-9)|((b*full(b,C4)).lo*t3*t3>=3.0+1e-9)
    g=np.where(cert,np.maximum(g,0.0),g)
    g=np.where(E1.lo>1.0,np.maximum(g,0.0),g)
    g=np.where((b*full(b,C4)).lo>=C3,np.maximum(g,0.0),g)   # b >= C3/C4: C4 b Pbar_3(R) >= C4 b V_3(R)/C3 >= V_4(p)
    return g
def run(b0,b1,rmax=2.0,batch=50_000,maxdepth=60,verbose=True,ckpt=None,ckpt_every=100):
    """ckpt: optional .npz path; the pending boxes and counters are saved every ckpt_every iterations (atomically)
    and a run resumes from the file if it exists. The certified set is the same: every box is either certified,
    or pending in the saved queue."""
    t0=time.time(); t_prev=0.0
    if ckpt and os.path.exists(ckpt):
        z=np.load(ckpt)
        assert float(z['b0'])==b0 and float(z['b1'])==b1 and float(z['rmax'])==rmax, 'checkpoint is for another range'
        B=z['B']; depth=z['depth']; total=int(z['total']); it=int(z['it']); maxd=int(z['maxd']); t_prev=float(z['elapsed'])
        print(f'  resumed from {ckpt}: it {it}, certified {total}, queue {len(B)}, {t_prev:.0f}s before',flush=True)
    else:
        gb=np.linspace(b0,b1,9); u=np.linspace(0,1,4); gr=np.linspace(0,rmax,9)
        B=np.array([[gb[i],gb[i+1],u[j],u[j+1],u[k],u[k+1],gr[l],gr[l+1],u[q],u[q+1]] for i in range(8) for j in range(3) for k in range(3) for l in range(8) for q in range(3)])
        depth=np.zeros(len(B),int); total=0; it=0; maxd=0
    while len(B):
        take=B[-batch:]; dt=depth[-batch:]; B=B[:-batch] if len(B)>batch else B[:0]; depth=depth[:-batch] if len(depth)>batch else depth[:0]
        it+=1
        gl=G4_lower(*[I(take[:,2*k],take[:,2*k+1]) for k in range(5)])
        ok=gl>=0; total+=ok.sum(); bad=take[~ok]; bd=dt[~ok]
        if len(bad):
            if bd.max()>maxdepth:
                i=int(np.argmax(bd)); print('FAIL',bad[i],gl[~ok][i],flush=True); return False
            maxd=max(maxd,bd.max()+1)
            wid=np.stack([(bad[:,1]-bad[:,0])*3,bad[:,3]-bad[:,2],bad[:,5]-bad[:,4],(bad[:,7]-bad[:,6])/2,bad[:,9]-bad[:,8]],1)
            k=np.argmax(wid,1); lo=bad.copy(); hi=bad.copy()
            for kk in range(5):
                sel=k==kk; mid=(bad[sel,2*kk]+bad[sel,2*kk+1])/2
                lo[sel,2*kk+1]=mid; hi[sel,2*kk]=mid
            B=np.concatenate([B,lo,hi]); depth=np.concatenate([depth,bd+1,bd+1])
        if verbose and it%50==0: print(f'  it {it}: certified {total}, queue {len(B)}, depth {maxd}, b_lo_pending {B[:,0].min() if len(B) else b1:.4f}, b_hi_pending {B[:,1].max() if len(B) else b0:.4f}, {t_prev+time.time()-t0:.0f}s',flush=True)
        if ckpt and it%ckpt_every==0:
            tmp=ckpt+'.tmp.npz'
            np.savez(tmp,B=B,depth=depth,total=total,it=it,maxd=maxd,elapsed=t_prev+time.time()-t0,b0=b0,b1=b1,rmax=rmax)
            os.replace(tmp,ckpt)
    print(f'b in [{b0},{b1}]: certified {total} boxes, max depth {maxd}, {t_prev+time.time()-t0:.0f}s',flush=True)
    return True
def main():
    # b >= C3/C4 = 0.375 is analytic (branch 1 with Theorem K3, sharp); the box run covers b <= 0.388
    ok = all(run(a, b, verbose=False) for a, b in [(0.0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.345), (0.345, 0.388)])
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    if len(sys.argv) in (3, 4):
        ok = run(float(sys.argv[1]), float(sys.argv[2]), ckpt=sys.argv[3] if len(sys.argv) == 4 else None,
                 maxdepth=int(os.environ.get('K4_MAXDEPTH', '60')))
        raise SystemExit(0 if ok else 1)
    else:
        raise SystemExit(0 if main() else 1)
