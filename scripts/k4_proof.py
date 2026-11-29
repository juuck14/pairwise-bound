"""Theorem K4 (notes/proofs/k4.md): V_4(p) = min(1, e2(p minus its two largest entries)) <= c4 * Pbar(n,4,p).
Target c4 = 6 (sharp: the Poisson limit gives the ratio C(4,2) = 6); c4 = 9 and 10 were certified with earlier versions.

Computer-assisted part: interval branch-and-bound proving Lemma K4 (c4*LB >= min(1,E1)) for b < C3/C4, r <= 2;
b >= C3/C4 (C3 = 3, sharp Theorem K3: 1/2 for c4 = 6, 3/7 for c4 = 7) and E1 > 1 are reduced analytically (see the notes).
Uses Theorems K3 (sharp), C49 and C63(f). The constant c4 is read from K4_C4 (default 6.0).
Lower bounds for Pbar_3(R) (version 8): the reduced triple packing, Theorem K3, the exact three-atom value, the
two-large-entries laws (rest mass r <= x and r >= x), conditioning on the top of R, Theorem S on R with its top lowered.
Exact certificates: the 4-set packing valid at theta with c4 theta^2 >= 6 (exact in floating point; theta = 1 on the
Poisson face, where the ratio tends to 6), the triple packing with c4 b theta^2 >= 3, the two-large-entries form.
For each box the packing scale theta is chosen at the box centre in floating point (the best grid value and three
smaller ones); any theta gives a valid bound, so this only affects speed. Interval arithmetic with outward rounding.
Run: K4_C4=6.0 python -m scripts.k4_proof b0 b1 [checkpoint.npz]  for the ranges in main();
     python -m scripts.k4_proof  runs all of them in one process.
Checkpoints record c4 and a hash of this file and are refused for any other c4 or code version.
Version 8.5 additions: triple packing p3_pack for R (two large entries + rest), the 4-set packing value e4/e2 with
structured lower bounds of e4, and the total-mass condition with S - e2 = (S - S^2/2) + sum q^2/2 (concave part exact).
"""
import numpy as np, time, sys, os, hashlib
_CODE_HASH=hashlib.sha256(open(__file__,'rb').read()).hexdigest()[:16]
from scripts.c49_proof import I, imin, imax, dn, up
from scripts.k3_sharp import thS_reduced, E3C_NUM   # Theorem S + C63(f) (threshold 0.24) with the top entry lowered
C3=3.0; C4=float(os.environ.get('K4_C4','6.0'))   # c4 (an exact float such as 6, 7, 8, 9). Theorem K3 (sharp): Pbar_3 >= V_3/3 (exact in floating point). The c4 = 8 run used C3 = 3.1 before this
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
def f_pk4a(S,e2,Etop2,mx,a1,a2,rmax,th):
    # f_pk4 with f taken at the atoms a1, a2 and on [0, rmax] (as in i_pk4 with atoms; version 8.1)
    St=S*th; E2=e2*th*th; Q2=np.maximum(S*S-2*e2,0)*th*th; M=mx*th
    Sp=np.maximum(St,1e-300); E2p=np.maximum(E2,1e-300)
    P3lo=Q2*Q2/Sp; P3hi=M*Q2
    e3lo=np.maximum((3*St*E2-St**3+P3lo)/3,0); e3hi=(3*St*E2-St**3+P3hi)/3
    xs=np.concatenate([np.linspace(0,1,9)[None,:]*(rmax*th)[:,None],(a1*th)[:,None],(a2*th)[:,None]],1)
    f=(-xs+2*xs*xs*(St[:,None]-xs)/E2p[:,None]).min(-1)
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
def i_pk4(S,e2,Etop2,mx,t,X3lo=None,X3hi=None,X4hi=None,atoms=None,restmax=None,top=None,X4lo=None,sq2hi=None):
    """atoms, restmax (version 8.1): the coordinates are the listed atoms (intervals) and entries <= restmax; the
    singles condition needs min f over the actual coordinates only, so f is taken at the atoms and on [0, restmax].
    top = (x, s) (version 8.2): the top coordinate x with the rest of mass s; then e2 = x s + e2(rest) <= x s + s^2/2,
    so f(x theta) = -x theta + 2 x^2 theta s/e2 >= theta (-x + 2 x^2/(x + s/2)) (no cancellation as s -> 0)."""
    THREE=full(S,3.0); SIX=full(S,6.0); FOUR=full(S,4.0); P2=imax(S*S-e2*2.0,0.0)
    St=S*t; E2=e2*(t*t); Q2=P2*(t*t); M=mx*t
    Sp=I(np.maximum(St.lo,1e-300),np.maximum(St.hi,1e-300)); E2p=I(np.maximum(E2.lo,1e-300),np.maximum(E2.hi,1e-300))
    P3lo=Q2*Q2/Sp; P3hi=M*Q2
    e3lo=imax((St*E2*3.0-St*St*St+P3lo)/THREE,0.0); e3hi=(St*E2*3.0-St*St*St+P3hi)/THREE
    if X3lo is not None: e3lo=I(np.maximum(e3lo.lo,(X3lo*(t*t*t)).lo),np.maximum(e3lo.hi,(X3lo*(t*t*t)).lo))
    if X3hi is not None: e3hi=I(e3hi.lo,np.minimum(e3hi.hi,(X3hi*(t*t*t)).hi))
    fmin=np.full_like(S.lo,np.inf)
    ff=lambda X: X*(-1.0)+X*X*imax(St-X,0.0)*2.0/E2p   # every coordinate is <= S, so S - x >= 0
    if atoms is not None:
        for a in atoms: fmin=np.minimum(fmin,ff(a*t).lo)
        M=restmax*t
    if top is not None:
        x,sx=top
        pos=x.lo>0; den=x+sx*0.5
        deng=I(np.where(pos,den.lo,1.0),np.where(pos,den.hi,1.0))   # x + s/2 >= x > 0 where used
        fx=np.where(pos,np.maximum(ff(x*t).lo,((x*(-1.0)+x*x*2.0/deng)*t).lo),ff(x*t).lo)
        fmin=np.minimum(fmin,fx)
    for j in range(8):
        X=I(M.lo*j/8,M.hi*(j+1)/8)
        fmin=np.minimum(fmin,ff(X).lo)
    sing=(1.0-St+e3lo*2.0/E2p).lo+fmin
    P4lo=imax(P3lo*P3lo/I(np.maximum(Q2.lo,1e-300),np.maximum(Q2.hi,1e-300)),0.0)
    e4a=St*e3hi/FOUR; e4b=(St*e3hi-E2*Q2+St*P3hi-P4lo)/FOUR
    e4hi=np.minimum(e4a.hi,e4b.hi)
    if X4hi is not None: e4hi=np.minimum(e4hi,(X4hi*(t*t*t*t)).hi)
    smE=(St-E2).hi
    if sq2hi is not None:
        # (version 8.5) theta S - theta^2 e2 = u - u^2/2 + theta^2 sum q^2/2 with u = theta S: the concave part's maximum on
        # [u.lo, u.hi] is at clip(1, u.lo, u.hi); sq2hi >= sum q^2 (unscaled) comes from monotone closed forms
        uc=np.clip(1.0,St.lo,St.hi); U=I(uc,uc)
        smE=np.minimum(smE,up((U-U*U*0.5).hi+(I(sq2hi,sq2hi)*(t*t)*0.5).hi))
    tot=smE+(I(e4hi,e4hi)*3.0/E2p).hi
    tot=np.where(E2.lo>=1e-300,tot,np.inf)   # division form only where e2 is provably >= the guard
    tot_alt=up(smE+(St*St*0.25).hi)   # e4/e2 <= S^2/12 (scaled), so 3 e4/e2 <= S^2/4 ; no division
    tot=np.minimum(tot,tot_alt)
    val=(Etop2*(t*t))/SIX
    if X4lo is not None:
        # (version 8.5) the packing's value is e4/e2 itself (P(sum >= 4) = sum_A prod_A q / e2); X4lo <= e4 (unscaled)
        v2=np.where(E2.lo>=1e-300,(imax(X4lo,0.0)*(t*t*t*t)/E2p).lo,0.0)
        val=I(np.maximum(val.lo,v2),np.maximum(val.hi,v2))
    ok=(sing>=1e-12)&(tot<=1-1e-12)   # if e2 = 0 then V4 = 0 and nothing is needed
    return np.where(ok,val.lo,0.0), np.where(ok,t,0.0)
DIRECT_STATS=os.environ.get('K4_DIRECT','1')=='1'
def stats(b,w1,w2,r,t):
    m=b*w1; m2=m*w2; mu=m+m2+r
    if DIRECT_STATS:
        # the same parametrization E = Elo + t (Ehi - Elo) evaluated without cancellation:
        # e2(rest) = (1-t) L + t U with L = max(0, r(r-m2)/2), U = r^2/2; E1 = m2 r + e2(rest); E = m m2 + (m+m2) r + e2(rest)
        one=full(b,1.0)
        L=imax(r*(r-m2)*0.5,0.0); U=r*r*0.5
        E2R=imax(L*(one-t)+U*t,0.0)
        A2=L+t*r*imin(r,m2)*0.5      # the same value: U - L = r min(r, m2)/2 >= 0; both enclose it, so intersect
        E2R=I(np.maximum(E2R.lo,A2.lo),np.minimum(E2R.hi,A2.hi))
        E1=m2*r+E2R; E=m*m2+(m+m2)*r+E2R
        # (version 8.4) monotone closed forms, exact ranges from the box corners. With m = b w1, m2 = b w1 w2 (increasing in
        # b, w1, w2, all >= 0): if r >= m2 on the box, e2(rest) = r^2/2 - (1-t) m2 r/2 (increasing in r and t since
        # r >= m2 >= (1-t) m2/2, decreasing in m2), E1 = m2 r (1+t)/2 + r^2/2, E = m m2 + m r + m2 r (1+t)/2 + r^2/2
        # (increasing in all); if r <= m2 on the box, e2(rest) = t r^2/2, E1 = m2 r + t r^2/2, E = m m2 + (m + m2) r + t r^2/2.
        def mono(lo_args,hi_args,fn):
            return fn(*[I(x,x) for x in lo_args]).lo, fn(*[I(x,x) for x in hi_args]).hi
        A=r.lo>=m2.hi; Bm=r.hi<=m2.lo
        one_=lambda x: full(x,1.0)
        fE2a=lambda rr,tt,mm2: rr*rr*0.5-(one_(rr)-tt)*mm2*rr*0.5
        fE1a=lambda mm2,rr,tt: mm2*rr*(one_(rr)+tt)*0.5+rr*rr*0.5
        fEa=lambda mm,mm2,rr,tt: mm*mm2+mm*rr+mm2*rr*(one_(rr)+tt)*0.5+rr*rr*0.5
        fE2b=lambda rr,tt: tt*rr*rr*0.5
        fE1b=lambda mm2,rr,tt: mm2*rr+tt*rr*rr*0.5
        fEb=lambda mm,mm2,rr,tt: mm*mm2+(mm+mm2)*rr+tt*rr*rr*0.5
        e2a=mono((r.lo,t.lo,m2.hi),(r.hi,t.hi,m2.lo),fE2a); e1a=mono((m2.lo,r.lo,t.lo),(m2.hi,r.hi,t.hi),fE1a)
        ea=mono((m.lo,m2.lo,r.lo,t.lo),(m.hi,m2.hi,r.hi,t.hi),fEa)
        e2b=mono((r.lo,t.lo),(r.hi,t.hi),fE2b); e1b=mono((m2.lo,r.lo,t.lo),(m2.hi,r.hi,t.hi),fE1b)
        eb=mono((m.lo,m2.lo,r.lo,t.lo),(m.hi,m2.hi,r.hi,t.hi),fEb)
        def tighten(X,ma,mb):
            lo=np.where(A,np.maximum(X.lo,ma[0]),np.where(Bm,np.maximum(X.lo,mb[0]),X.lo))
            hi=np.where(A,np.minimum(X.hi,ma[1]),np.where(Bm,np.minimum(X.hi,mb[1]),X.hi))
            return I(lo,hi)
        E2R=tighten(E2R,e2a,e2b); E1=tighten(E1,e1a,e1b); E=tighten(E,ea,eb)
    else:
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
def p3_three(b,m,m2,r,E2R):
    """Lower bound on Pbar_3(R), R = (m, m2, rest), from its three largest entries m >= m2 >= q (q = top of rest).
    Three atoms x >= y >= z <= 1/2: the law on {0,1}^3 with pairwise products xy, xz, yz and P(111) = P exists iff
    max(0, xy+xz-x, xy+yz-y, xz+yz-z) <= P <= min(yz, 1-x-y-z+xy+yz+xz); for x, y, z <= 1/2 the lower side is <= 0, so
    Pbar_3(x,y,z) = min(yz, (1-x)(1-y)(1-z)+xyz). Extra coordinates taken independent keep pairwise independence
    and only raise the sum, so Pbar_3(R) >= Pbar_3(m, m2, q) (monotone: yz increases in z, the other term decreases
    in z because x + y < 1). The top q of the rest (mass r, entries <= m2) satisfies q r >= sum q_i^2 = r^2 - 2 e2(rest),
    so q >= r - 2 E2R/r, and q <= min(m2, r). Used only where b <= 1/2 (every entry is <= b)."""
    pos=r.lo>0
    rg=I(np.where(pos,r.lo,1.0),np.where(pos,r.hi,1.0))
    qlo=np.where(pos,np.maximum((rg-E2R*2.0/rg).lo,0.0),0.0)
    Q=I(qlo,qlo); zhi=np.minimum(m2.hi,r.hi); Z=I(zhi,zhi); one=full(b,1.0)
    v=imin(m2*Q,(one-m)*(one-m2)*(one-Z)+m*m2*Q).lo
    v=np.where(qlo>0,np.maximum(v,0.0),0.0)
    # Two large entries x = m >= y = m2 and a rest q_j of mass r <= x (x + y <= 1): the law with weights
    # W(x,y,j) = y q_j, W(x,j) = (x-y) q_j, W(j,k) = q_j q_k, W(x,y) = y(x-r), W(x) = x(1-y)-(x-y)r, W(y) = y(1-x),
    # W(j) = q_j(1-x-r+q_j), W(empty) = (1-x)(1-y-r)+e2(rest) is pairwise independent with these marginals and has
    # P(sum >= 3) = y r. So Pbar_3(R) >= m2 r when r <= m (all weights >= 0 since r <= x <= 1/2).
    v2=np.where(r.hi<=m.lo,(m2*r).lo,0.0)
    # extended law for rest mass r >= x (r <= 1): W(x,y,j) = (xy/r) q_j, W(x,j) = x q_j (1 - y/r), W(y,j) = y q_j (1 - x/r),
    # W(j,k) = q_j q_k, W(x) = x(1-r), W(y) = y(1-r), W(j) = q_j (1 - x - y - r + q_j + xy/r), W(empty) = (1-r)(1-x-y) + e2(rest):
    # P(sum >= 3) = xy, valid if 1 - x - y - r + xy/r >= 0. Where r may lie on either side of m: Pbar_3 >= m2 min(r, m).
    cext=pos&(r.hi<=1.0)&((one-m-m2-rg+m*m2/rg).lo>=0)
    v2=np.where((r.hi>m.lo)&cext,(m2*imin(r,m)).lo,v2)
    return np.where(b.hi<=0.5,np.maximum(np.maximum(v,v2),0.0),0.0), qlo
def p3_cond(b,m,m2,r,E1,E2R,qlo):
    """Conditioning on the top m of R (independent of the rest; mix the optimal laws of the two branches):
    Pbar_3(R) >= m Pbar_2(R minus m) + (1-m) Pbar_3(R minus m), where R minus m = (m2, rest) has mass s = m2 + r, e2 = E1.
    Pbar_2: the law on layers {0,1,2} of theta q (pairs theta^2 q_i q_j, singles theta q_i (1 - theta s + theta q_i),
    empty 1 - theta s + theta^2 E1) is valid for theta s <= 1, so Pbar_2 >= theta^2 E1 with theta = 1/max(1, s).
    Pbar_3(m2, rest) >= min(1, E2R)/3 (Theorem K3 sharp: V_3(m2, rest) = min(1, e2(rest))), and >= q (r - q) by the
    two-large-entries law (x = m2, y = q = top of rest, remaining mass r - q <= m2). Used where b <= 1/2."""
    one=full(b,1.0)
    s_hi=(m2+r).hi
    th=dn(1.0/np.maximum(1.0,s_hi))          # <= 1/max(1, s)
    th2=dn(th*th)
    P2=np.maximum(dn(th2*E1.lo),0.0)
    P3a=(imin(E2R,1.0)/full(b,3.0)).lo
    qhi=np.minimum(m2.hi,r.hi)
    va=np.minimum((I(qlo,qlo)*(r-I(qlo,qlo))).lo,(I(qhi,qhi)*(r-I(qhi,qhi))).lo)   # q (r - q) is concave in q
    Qlo=I(qlo,qlo); rq=r-Qlo
    cext=(qlo>0)&(rq.lo>0)&(rq.hi<=1.0)
    rqg=I(np.where(cext,rq.lo,1.0),np.where(cext,rq.hi,1.0))
    cext=cext&((one-m2-r+m2*Qlo/rqg).lo>=0)   # extended law for (x = m2, y = q, remaining r - q >= m2); increasing in q
    va=np.where((qlo>0)&(up(r.hi-qlo)<=m2.lo),np.maximum(va,0.0),np.where(cext,np.maximum(np.minimum(va,(m2*Qlo).lo),0.0),0.0))
    P3m=np.maximum(np.maximum(P3a,va),0.0)
    v=(m*I(P2,P2)+(one-m)*I(P3m,P3m)).lo
    return np.where(b.hi<=0.5,np.maximum(v,0.0),0.0)
def p3_pack(x,y,r,E2R,E,S):
    """(version 8.5) Triple packing for R = (x >= y, rest q_j of mass r, e2(rest) = E2R), e2(R) = E, sum R = S:
    weights alpha x y q_j on {x,y,j}, beta x q_j q_k on {x,j,k}, gamma y q_j q_k on {y,j,k}; pairs and singles topped up.
    Valid if alpha r <= 1, alpha y + beta r <= 1, alpha x + gamma r <= 1, beta x + gamma y <= 1 (pair coverage, using
    r - q_j <= r), the singles q_j: 1 - S + alpha x y + (beta x + gamma y) r >= 0, x: 1 - S + x + alpha y r + beta E2R >= 0,
    y: 1 - S + y + alpha x r + gamma E2R >= 0, and total S - E + W <= 1; then Pbar_3(R) >= W = alpha x y r + (beta x + gamma y) E2R.
    alpha, beta, gamma are fixed numbers per box (rounded down), and every condition is checked with intervals."""
    pos=r.lo>0
    rh=np.where(pos,r.hi,1.0)
    al=dn(1.0/np.maximum(rh,x.hi))
    be=np.maximum(dn(dn(1.0-up(al*y.hi))/rh),0.0); ga=np.maximum(dn(dn(1.0-up(al*x.hi))/rh),0.0)
    sc=up(up(be*x.hi)+up(ga*y.hi)); f=np.where(sc>1.0,dn(1.0/sc),1.0); be=dn(be*f); ga=dn(ga*f)
    A=I(al,al); Bt=I(be,be); G=I(ga,ga); one=full(x,1.0)
    ok=pos&((A*r).hi<=1.0)&((A*y+Bt*r).hi<=1.0)&((A*x+G*r).hi<=1.0)&((Bt*x+G*y).hi<=1.0)
    W=A*x*y*r+(Bt*x+G*y)*E2R
    ok=ok&((one-S+A*x*y+(Bt*x+G*y)*r).lo>=0)&((one-S+x+A*y*r+Bt*E2R).lo>=0)&((one-S+y+A*x*r+G*E2R).lo>=0)&((S-E+W).hi<=1.0)
    return np.where(ok,np.maximum(W.lo,0.0),0.0)
USE_P3X=os.environ.get('K4_P3X','1')=='1'
def G4_lower(b,w1,w2,r,t):
    one=full(b,1.0)
    m,m2,mu,E,E1,E2R=stats(b,w1,w2,r,t)
    c=lambda x:(x.lo+x.hi)/2
    th3=best_thetas(f_pk3,(c(mu),c(E),c(E1),c(m)))
    th4R=best_thetas(f_pk4a,(c(mu),c(E),c(E2R),c(m),c(m),c(m),c(m2)))
    th4p=best_thetas(f_pk4a,(c(b+mu),c(E+b*mu),c(E1),c(b),c(b),c(m),c(m2)))+[np.ones_like(b.lo)]   # theta = 1: exact certificate
    V4p=imin(E1,one); V4R=imin(E2R,one)
    p3b=np.zeros_like(b.lo); t3=np.zeros_like(b.lo)
    THREE=full(b,3.0); TWELVE=full(b,12.0)
    rest=m2+r                                   # mass of R minus its top (= mu - m, without cancellation)
    # structured bounds without cancellation: e3(R) = m E1 + e3(R\m) <= m E1 + rest E1/3 ; e4(R) <= m rest E1/3 + rest^2 E1/12
    R3lo=m*E1; R3hi=m*E1+rest*E1/THREE; R4hi=m*rest*E1/THREE+rest*rest*E1/TWELVE
    # e3(p) = b E + e3(R) <= b E + mu E/3 ; e4(p) = b e3(R) + e4(R) <= b R3hi + R4hi
    P3lo_=b*E; P3hi_=b*E+mu*E/THREE; P4hi_=b*R3hi+R4hi
    for th in th3:
        v,tt=i_pk3(mu,E,E1,m,th,X3hi=R3hi); p3b=np.maximum(p3b,v); t3=np.maximum(t3,tt)
    p4R=np.zeros_like(b.lo)
    # (version 8.5) sum of squares of the rest: r^2 - 2 e2(rest) = (1-t) m2 r if r >= m2 on the box, (1-t) r^2 if r <= m2
    sqr=(r*r-E2R*2.0).hi
    omt=I(up(1.0-t.lo),up(1.0-t.lo))   # >= 1 - t on the box
    sqr=np.where(r.lo>=m2.hi,np.minimum(sqr,(omt*I(m2.hi,m2.hi)*I(r.hi,r.hi)).hi),sqr)
    sqr=np.where(r.hi<=m2.lo,np.minimum(sqr,(omt*I(r.hi,r.hi)*I(r.hi,r.hi)).hi),sqr)
    sqR=up(up((m*m).hi+(m2*m2).hi)+sqr); sqP=up((b*b).hi+sqR)
    # (version 8.5) lower bounds of e3, e4 of the rest (entries <= m2): k e_k >= e_{k-1} (r - (k-1) m2)
    e3r=imax(E2R*(r-m2*2.0)/THREE,0.0); e4r=imax(e3r*(r-m2*3.0)/full(b,4.0),0.0)
    R4lo=m*m2*E2R+(m+m2)*e3r+e4r                      # e4(R) = m m2 e2(rest) + (m+m2) e3(rest) + e4(rest)
    R3lo2=m*m2*r+(m+m2)*E2R+e3r                       # e3(R) = m m2 r + (m+m2) e2(rest) + e3(rest)
    P4lo_=b*imax(R3lo2,R3lo)+R4lo                     # e4(p) = b e3(R) + e4(R)
    for th in th4R:
        v,_=i_pk4(mu,E,E2R,m,th,X3lo=R3lo,X3hi=R3hi,X4hi=R4hi,atoms=[],restmax=m2,top=(m,rest),X4lo=R4lo,sq2hi=sqR); p4R=np.maximum(p4R,v)
    top=np.zeros_like(b.lo); t4=np.zeros_like(b.lo)
    for th in th4p:
        v,tt=i_pk4(b+mu,E+b*mu,E1,b,th,X3lo=P3lo_,X3hi=P3hi_,X4hi=P4hi_,atoms=[m],restmax=m2,top=(b,mu),X4lo=P4lo_,sq2hi=sqP); top=np.maximum(top,v); t4=np.maximum(t4,tt)
    P3R=np.maximum((V4p/full(b,C3)).lo,p3b)
    if USE_P3X:
        v3,qlo=p3_three(b,m,m2,r,E2R)
        P3R=np.maximum(P3R,v3)
        P3R=np.maximum(P3R,p3_cond(b,m,m2,r,E1,E2R,qlo))
        # Theorem S on R (top m, second m2, e2(R minus m) = E1, mass of R minus m = mu - m), top lowered (k3_sharp.thS_reduced)
        P3R=np.maximum(P3R,thS_reduced(rest,E1,m2,m))
        P3R=np.maximum(P3R,p3_pack(m,m2,r,E2R,E,mu))
    P4R=np.maximum((V4R/full(b,C4)).lo,p4R)
    branch=dn((b*I(P3R,P3R)).lo+((one-b)*I(P4R,P4R)).lo)
    LB=np.maximum(branch,top)
    g=dn(dn(C4*LB)-V4p.hi)
    cert=(t4*t4*C4>=6.0)|((b*full(b,C4)).lo*t3*t3>=3.0+1e-9)
    g=np.where(cert,np.maximum(g,0.0),g)
    if USE_P3X:
        # cancellation-free form of the two-large-entries bound: Pbar_4(p) >= b Pbar_3(R) >= b m2 r (r <= m, b <= 1/2)
        # and V_4(p) <= E1 = m2 r + e2(rest) <= m2 r + r^2/2, so c4 Pbar_4 - V_4 >= r ((c4 b - 1) m2 - r/2)
        cp=(r.hi<=m.lo)&(b.hi<=0.5)&(((b*full(b,C4)-1.0)*m2-r*0.5).lo>=0)
        g=np.where(cp,np.maximum(g,0.0),g)
        # (version 8.3) cancellation-free form of the conditioning bound: Pbar_4(p) >= b Pbar_3(R) >= b m Pbar_2(R minus m)
        # >= b m theta^2 E1 (theta = 1/max(1, m2 + r)) and V_4(p) <= E1, so c4 Pbar_4 - V_4 >= E1 (c4 b m theta^2 - 1)
        thc=dn(1.0/np.maximum(1.0,(m2+r).hi)); thc2=dn(thc*thc)
        cc=dn(dn((b*m).lo*C4)*thc2)>=1.0
        g=np.where(cc,np.maximum(g,0.0),g)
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
        assert 'c4' in z and float(z['c4'])==C4 and str(z['code'])==_CODE_HASH, 'checkpoint is for another c4 or code version'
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
            np.savez(tmp,B=B,depth=depth,total=total,it=it,maxd=maxd,elapsed=t_prev+time.time()-t0,b0=b0,b1=b1,rmax=rmax,c4=C4,code=_CODE_HASH)
            os.replace(tmp,ckpt)
    print(f'b in [{b0},{b1}]: certified {total} boxes, max depth {maxd}, {t_prev+time.time()-t0:.0f}s',flush=True)
    return True
def main():
    # b >= C3/C4 is analytic (branch 1 with Theorem K3, sharp): 1/2 for c4 = 6, 3/7 for c4 = 7, 3/8 for c4 = 8
    R = [(0.0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.345), (0.345, 0.388)]
    if C3 / C4 > 0.388: R += [(0.388, 0.45)] + ([(0.45, 0.5)] if C3 / C4 > 0.45 else [])   # b <= 1/2 is needed by p3_three
    assert C3 / C4 <= R[-1][1]
    ok = all(run(a, b, verbose=False, maxdepth=80) for a, b in R)
    print("ALL OK" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == "__main__":
    if len(sys.argv) in (3, 4):
        ok = run(float(sys.argv[1]), float(sys.argv[2]), ckpt=sys.argv[3] if len(sys.argv) == 4 else None,
                 maxdepth=int(os.environ.get('K4_MAXDEPTH', '60')))
        raise SystemExit(0 if ok else 1)
    else:
        raise SystemExit(0 if main() else 1)
