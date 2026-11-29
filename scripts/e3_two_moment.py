"""C63(d) (notes/k2_structure.md §21): the explicit triangle decomposition E3 is valid whenever max p <= 0.21 S.
Rigorous check that F_i = sum_j W_ij/(1+h_j) < 1 for all i whenever S = 1 and max p <= C (two-moment relaxation).
Inner: sum_{l != i,j} p_l g_y(p_l) >= max_k (a_k r + b_k m1 + c_k m2) with verified quadratic minorants q_k <= g_{Y.lo} on [0,C].
Outer: phi(y) <= l0 + l1 y + l2 y^2 on [0,C]  =>  F_i <= l0 m + l1 M + l2 M3."""
import numpy as np, mpmath as mp, time, sys
from mpmath import iv
from scipy.optimize import linprog
iv.dps=30; mp.mp.dps=30
C=mp.mpf(sys.argv[1]) if (__name__=='__main__' and len(sys.argv)>1) else mp.mpf('0.21')
Cf=float(C)
NY=60                                   # y-cells
YE=[C*k/NY for k in range(NY+1)]
ZG=np.linspace(0,Cf,61)
def g_f(y,z): return 1/(1-2*y-2*z)
# ---- precompute verified minorants per y-cell ----
MINOR=[]
reps=[]
for a1 in np.linspace(0.0,Cf,9):
    for f in np.linspace(0,1,5):
        a2=a1*a1+(Cf*a1-a1*a1)*f
        reps.append((1.0,a1,a2))          # minorants are scale-free in r, so mass 1 suffices
t0=time.time()
for k in range(NY):
    ylo=float(YE[k]); cands=[]
    g=g_f(ylo,ZG)
    for (r,m1,m2) in reps:
        # LP: max a r + b m1 + c m2 s.t. a + b z + c z^2 <= g(z) on grid
        res=linprog(-np.array([r,m1,m2]),A_ub=np.vstack([np.ones_like(ZG),ZG,ZG*ZG]).T,b_ub=g,bounds=[(None,None)]*3,method='highs')
        if res.status==0: cands.append(res.x)
    # verify each candidate rigorously on [0,C] with interval subcells, shifting a down by the max violation
    ok=[]
    for (a,b,c) in cands:
        A,B,Cq=mp.mpf(a),mp.mpf(b),mp.mpf(c)
        worst=mp.mpf(0)
        for j in range(100):
            Zc=iv.mpf([C*j/100,C*(j+1)/100])
            v=(iv.mpf(A)+iv.mpf(B)*Zc+iv.mpf(Cq)*Zc*Zc)-1/(1-2*iv.mpf(YE[k])-2*Zc)
            worst=max(worst,mp.mpf(v.b))
        A=A-max(worst,0)-mp.mpf('1e-20')
        ok.append((A,B,Cq))
    MINOR.append(ok)
print(f'minorants ready ({time.time()-t0:.0f}s)',flush=True)
def G_low(k,R,M1,M2):
    """interval lower bound (mpf) of sum p_l g_y(p_l) for y in cell k, given interval moments"""
    best=None
    for (A,B,Cq) in MINOR[k]:
        v=mp.mpf((iv.mpf(A)*R+iv.mpf(B)*M1+iv.mpf(Cq)*M2).a)
        best=v if best is None or v>best else best
    return best
def phi_upper(k,X,M,M3):
    """upper bound of phi(y) over y in cell k, box (X,M,M3); None if no atom can lie in the cell"""
    Y=iv.mpf([YE[k],YE[k+1]])
    if YE[k]**2>mp.mpf(M.b): return None             # y^2 <= sum_{j!=i} y_j^2
    R=1-X-Y; M1=M-Y*Y; M2=M3-Y*Y*Y
    M1=iv.mpf([max(mp.mpf(0),mp.mpf(M1.a)),max(mp.mpf(0),mp.mpf(M1.b))]); M2=iv.mpf([max(mp.mpf(0),mp.mpf(M2.a)),max(mp.mpf(0),mp.mpf(M2.b))])
    R=iv.mpf([max(mp.mpf(0),mp.mpf(R.a)),mp.mpf(R.b)])
    G=G_low(k,R,M1,M2)
    D=1-2*X-2*Y
    return mp.mpf((1/(D*(1+X/D+iv.mpf(G)))).b)
def phi_point(x,M,M3,y):
    r=1-x-y; m1=max(M-y*y,0); m2=max(M3-y**3,0)
    g=g_f(y,ZG)
    res=linprog(g,A_eq=np.vstack([np.ones_like(ZG),ZG,ZG*ZG]),b_eq=[r,m1,m2],bounds=(0,None),method='highs')
    G=res.fun if res.status==0 else 0.0
    D=1-2*x-2*y
    return 1/(D*(1+x/D+G))
def box_ok(xa,xb,Ma,Mb,Ta,Tb):
    X=iv.mpf([xa,xb]); M=iv.mpf([Ma,Mb]); M3=iv.mpf([Ta,Tb])
    m=1-X
    # rigorous per-cell upper bounds of phi on this box
    cells=[]
    for k in range(NY):
        pu=phi_upper(k,X,M,M3)
        if pu is not None: cells.append((k,pu))
    if not cells: return True,0.0
    # choose multipliers robustly: min t s.t. q(y) >= pu at cell ends, t >= l0*m + l1*M + l2*M3 at box corners
    A=[]; bvec=[]
    for k,pu in cells:
        for y in (float(YE[k]),float(YE[k+1])):
            A.append([-1.0,-y,-y*y,0.0]); bvec.append(-float(pu))
    for x_ in (float(xa),float(xb)):
        for M_ in (float(Ma),float(Mb)):
            for T_ in (float(Ta),float(Tb)):
                A.append([1-x_,M_,T_,-1.0]); bvec.append(0.0)
    res=linprog([0,0,0,1.0],A_ub=np.array(A),b_ub=np.array(bvec),bounds=[(None,None)]*4,method='highs')
    if res.status!=0: return False,None
    l0,l1,l2=[mp.mpf(v) for v in res.x[:3]]
    slack=mp.mpf(0)
    for k,pu in cells:
        Y=iv.mpf([YE[k],YE[k+1]])
        qlo=mp.mpf((iv.mpf(l0)+iv.mpf(l1)*Y+iv.mpf(l2)*Y*Y).a)
        slack=max(slack,pu-qlo)
    L0=l0+slack+mp.mpf('1e-25')   # covers the round-to-nearest error of the mp arithmetic in slack/L0
    bound=mp.mpf((iv.mpf(L0)*m+iv.mpf(l1)*M+iv.mpf(l2)*M3).b)
    return bound<1,float(bound)
def run(nx=6,nm=6,nt=4,maxdepth=14):
    t0=time.time(); stack=[]
    for a in range(nx):
        xa=C*a/nx; xb=C*(a+1)/nx
        Mtop=C*(1-xa)
        for b_ in range(nm):
            Ma=Mtop*b_/nm; Mb=Mtop if b_==nm-1 else Mtop*(b_+1)/nm      # exact top endpoint
            # M3 in [M^2/m, C*M]
            Tlo=Ma*Ma/(1-xa); Thi=C*Mb
            for c_ in range(nt):
                Tb=Thi if c_==nt-1 else Tlo+(Thi-Tlo)*(c_+1)/nt          # exact top endpoint
                stack.append((xa,xb,Ma,Mb,Tlo+(Thi-Tlo)*c_/nt,Tb,0))
    n=0; worst=0; maxd=0
    while stack:
        xa,xb,Ma,Mb,Ta,Tb,d=stack.pop()
        # skip boxes inconsistent with M3 in [M^2/m, C M]
        # skip boxes containing no feasible point: M <= C(1-x), M^2/(1-x) <= M3 <= C M
        if Ma>C*(1-xa) or Ta>C*Mb or Tb<Ma*Ma/(1-xa): n+=1; continue
        ok,bd=box_ok(xa,xb,Ma,Mb,Ta,Tb); n+=1
        if ok: worst=max(worst,bd); continue
        if d>=maxdepth: print('FAIL',xa,xb,Ma,Mb,Ta,Tb,bd,flush=True); return False
        maxd=max(maxd,d+1)
        # split widest relative dimension
        wx=(xb-xa)/C; wm=(Mb-Ma)/(C*(1-xa)); wt=(Tb-Ta)/max(C*Mb,mp.mpf('1e-30'))
        if wx>=wm and wx>=wt:
            mid=(xa+xb)/2; stack+=[(xa,mid,Ma,Mb,Ta,Tb,d+1),(mid,xb,Ma,Mb,Ta,Tb,d+1)]
        elif wm>=wt:
            mid=(Ma+Mb)/2; stack+=[(xa,xb,Ma,mid,Ta,Tb,d+1),(xa,xb,mid,Mb,Ta,Tb,d+1)]
        else:
            mid=(Ta+Tb)/2; stack+=[(xa,xb,Ma,Mb,Ta,mid,d+1),(xa,xb,Ma,Mb,mid,Tb,d+1)]
        if n%200==0: print(f'  {n} boxes, queue {len(stack)}, depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    print(f'C={C}: all boxes verified, {n} boxes, largest bound {worst:.4f}, depth {maxd}, {time.time()-t0:.0f}s',flush=True)
    return True
if __name__=="__main__":
    raise SystemExit(0 if run(maxdepth=int(sys.argv[2]) if len(sys.argv)>2 else 14) else 1)
