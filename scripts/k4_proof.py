"""Theorem K4 (notes/proofs/k4.md): V_4(p) = min(1, e2(p minus its two largest entries)) <= 10 * Pbar(n,4,p).

Computer-assisted part: interval branch-and-bound proving Lemma K4 (c4*LB >= min(1,E1)) for b < 3.4/10, r <= 2;
b >= 0.34 and E1 > 1 are reduced analytically (see the notes). Uses Theorems K3 and C49.
Run: python -m scripts.k4_proof   (long: about an hour per b-range on one core; ranges can run in parallel)
"""
import numpy as np, time, sys
from scripts.c49_proof import I, imin, imax, dn, up
C3=3.4; C4=10.0
THETAS=np.unique(np.concatenate([np.linspace(0.05,1,40),np.geomspace(0.05,1,30)]))
def full(x,v): return I(np.full_like(x.lo,v))
def pk3(S,e2,Etop,mx):
    best=np.zeros_like(S.lo); th_ok=np.zeros_like(S.lo); THREE=full(S,3.0)
    P2=imax(S*S-e2*2.0,0.0)
    for t in THETAS:
        t=float(t); St=S*t; E2=e2*(t*t); Q2=P2*(t*t); M=mx*t
        Sp=I(np.maximum(St.lo,1e-300),np.maximum(St.hi,1e-300))
        sing=St-St*St+E2
        e3hi=(St*E2*3.0-St*St*St+M*Q2)/THREE
        tot=St-E2+e3hi/Sp
        val=imax(St*(Etop*(t*t))/THREE,(St*E2*3.0-St*St*St+Q2*Q2/Sp)/THREE)/Sp
        ok=(sing.lo>=1e-12)&(tot.hi<=1-1e-12)&(St.lo>0)
        best=np.where(ok,np.maximum(best,val.lo),best); th_ok=np.where(ok,np.maximum(th_ok,t),th_ok)
    return best,th_ok
def pk4(S,e2,Etop2,mx):
    """4-set packing; returns (value lower bound, largest certified theta)."""
    best=np.zeros_like(S.lo); th_ok=np.zeros_like(S.lo); THREE=full(S,3.0); SIX=full(S,6.0); FOUR=full(S,4.0)
    P2=imax(S*S-e2*2.0,0.0)
    for t in THETAS:
        t=float(t); St=S*t; E2=e2*(t*t); Q2=P2*(t*t); M=mx*t
        if (E2.lo<=0).all(): continue
        Sp=I(np.maximum(St.lo,1e-300),np.maximum(St.hi,1e-300)); E2p=I(np.maximum(E2.lo,1e-300),np.maximum(E2.hi,1e-300))
        P3lo=Q2*Q2/Sp; P3hi=M*Q2
        e3lo=imax((St*E2*3.0-St*St*St+P3lo)/THREE,0.0); e3hi=(St*E2*3.0-St*St*St+P3hi)/THREE
        # min over x in [0,M] of f(x) = -x + 2 x^2 (S - x)/e2, on 8 sub-intervals
        fmin=np.full_like(S.lo,np.inf)
        for j in range(8):
            X=I(M.lo*j/8,M.hi*(j+1)/8)   # covers [0, M.hi]
            f=X*(-1.0)+X*X*(St-X)*2.0/E2p
            fmin=np.minimum(fmin,f.lo)
        sing=(1.0-St+e3lo*2.0/E2p).lo+fmin
        P4lo=imax(P3lo*P3lo/I(np.maximum(Q2.lo,1e-300),np.maximum(Q2.hi,1e-300)),0.0)
        e4a=St*e3hi/FOUR; e4b=(St*e3hi-E2*Q2+St*P3hi-P4lo)/FOUR
        e4hi=np.minimum(e4a.hi,e4b.hi)
        tot=(St-E2).hi+(I(e4hi,e4hi)*3.0/E2p).hi
        val=(Etop2*(t*t))/SIX
        ok=(sing>=1e-12)&(tot<=1-1e-12)&(E2.lo>0)
        best=np.where(ok,np.maximum(best,val.lo),best); th_ok=np.where(ok,np.maximum(th_ok,t),th_ok)
    return best,th_ok
def G4_lower(b,w1,w2,r,t):
    one=full(b,1.0)
    m=b*w1; m2=m*w2; mu=m+m2+r
    Elo=m*m2+(m+m2)*r+imax((r*r-m2*r)*0.5,0.0); Ehi=m*m2+(m+m2)*r+r*r*0.5
    E=Elo+(Ehi-Elo)*t
    E1=imax(E-m*(mu-m),0.0); V4p=imin(E1,one)
    E2R=imax(E1-m2*(mu-m-m2),0.0); V4R=imin(E2R,one)
    p3a=(V4p/full(b,C3)).lo; p3b,th3=pk3(mu,E,E1,m)
    P3R=np.maximum(p3a,p3b)
    p4a=(V4R/full(b,C4)).lo; p4b,_=pk4(mu,E,E2R,m)
    P4R=np.maximum(p4a,p4b)
    branch=dn((b*I(P3R,P3R)).lo+((one-b)*I(P4R,P4R)).lo)
    top,th4=pk4(b+mu,E+b*mu,E1,b)
    LB=np.maximum(branch,top)
    g=dn(dn(C4*LB)-V4p.hi)
    # non-cancellation certificates as E1 -> 0 (V4 <= E1):
    cert_top=(th4*th4*C4>=6.0+1e-9)                       # c4*theta^2*E1/6 >= E1
    cert_br=((b*full(b,C4)).lo*th3*th3>=3.0+1e-9)          # c4*b*theta^2*E1/3 >= E1
    g=np.where(cert_top|cert_br,np.maximum(g,0.0),g)
    # region E1 > 1 is reduced by scaling (not needed); boxes entirely there are certified
    g=np.where(E1.lo>1.0,np.maximum(g,0.0),g)
    return g
def run(b0,b1,rmax=2.0,batch=50_000,maxdepth=60,verbose=True):
    t0=time.time()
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
        if verbose and it%50==0: print(f'  it {it}: certified {total}, queue {len(B)}, depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    print(f'b in [{b0},{b1}]: certified {total} boxes, max depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    return True
def main():
    ok = all(run(a, b, verbose=False) for a, b in [(0.0, 0.085), (0.085, 0.17), (0.17, 0.255), (0.255, 0.34)])
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    if len(sys.argv) == 3:
        run(float(sys.argv[1]), float(sys.argv[2]))
    else:
        raise SystemExit(0 if main() else 1)
