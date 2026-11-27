"""End-to-end numerical test of the Theorem M construction (k2_structure §24), floating point.
Run: python -m scripts.merge_construction SEED N_G TAUS   (e.g. 1 50 0.15,0.3; about 2-5 minutes)

L = large coordinates (own variables), G = small group. Build the optimal law for p~ (G merged, exchangeable),
mix with Lambda_L x Bernoulli(a)^G (tau), realise for heterogeneous p_G with exact-first-order CPS designs,
x-independent Bernoulli(rho p_i) G-part, and x-independent pair/single events; check all moments."""
import itertools, math, random, sys
import numpy as np
from scipy.optimize import linprog

def esym(a, K):
    e = np.zeros(K + 1); e[0] = 1.0
    for v in a:
        e[1:] = e[1:] + v * e[:-1]
    return e

def cps(target, m, iters=2000):
    a = target.copy()
    for _ in range(iters):
        E = esym(a, m)
        pi = np.array([a[i] * esym(np.delete(a, i), m - 1)[m - 1] / E[m] for i in range(len(a))])
        a = a * target / pi
    E = esym(a, m)
    n = len(a)
    P2 = np.zeros((n, n))
    if m >= 2:
        for i in range(n):
            for j in range(i + 1, n):
                P2[i, j] = P2[j, i] = a[i] * a[j] * esym(np.delete(a, [i, j]), m - 2)[m - 2] / E[m]
    return pi, P2

def ptilde_law(pL, nG, a, k):
    L = len(pL)
    states = [(x, m) for x in itertools.product((0, 1), repeat=L) for m in range(nG + 1)]
    A, b = [], []
    def row(f): return [f(x, m) for x, m in states]
    A.append(row(lambda x, m: 1.0)); b.append(1.0)
    for l in range(L):
        A.append(row(lambda x, m, l=l: x[l])); b.append(pL[l])
        A.append(row(lambda x, m, l=l: x[l] * m)); b.append(pL[l] * nG * a)
        for l2 in range(l + 1, L):
            A.append(row(lambda x, m, l=l, l2=l2: x[l] * x[l2])); b.append(pL[l] * pL[l2])
    A.append(row(lambda x, m: m)); b.append(nG * a)
    A.append(row(lambda x, m: m * (m - 1))); b.append(nG * (nG - 1) * a * a)
    c = [-(1.0 if sum(x) + m >= k else 0.0) for x, m in states]
    r = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
    return -r.fun, {s: v for s, v in zip(states, r.x) if v > 1e-13}

def poisbin(probs):
    dist = np.array([1.0])
    for v in probs:
        dist = np.convolve(dist, [1 - v, v])
    return dist

def run(pL, pG, k, tau, seed=0, mode='borrow'):
    pG = np.array(pG); nG = len(pG); SG = pG.sum(); a = SG / nG; L = len(pL); eta = pG.max()
    V, lam = ptilde_law(pL, nG, a, k)
    lamL = {}
    for (x, m), v in lam.items():
        lamL[x] = lamL.get(x, 0) + v
    tmax = int(math.floor(0.5 * SG / eta))          # CPS for m <= tmax (m eta/SG <= 1/2)
    c_big = 1.0 / eta                                # large atoms: independent Bernoulli(c p_i), c p_i <= 1
    A = np.zeros((nG, nG)); marg_a = np.zeros(nG); cross_a = np.zeros((nG, L)); val_a = 0.0
    extra = {}                                       # extra probability needed in state x (borrowed from (b) empty atoms)
    Dx = {}                                          # N-mass deficit in state x (global mode)
    designs = {}
    for (x, m), v in lam.items():
        w = (1 - tau) * v
        if m == 0:
            val_a += w * (1.0 if sum(x) >= k else 0.0); continue
        if m <= tmax:
            if m not in designs: designs[m] = cps(m * pG / SG, m)
            pi, P2 = designs[m]
            marg_a += w * pi; A += w * P2
            for l in range(L): cross_a[:, l] += w * pi * x[l]
            val_a += w * (1.0 if sum(x) + m >= k else 0.0)
        else:
            c = min(c_big, m / SG)
            if mode == 'borrow':
                wp = w * m / (SG * c)                 # event probability so that first order = w m p_i / SG
                extra[x] = extra.get(x, 0) + (wp - w)
            else:
                wp = w                                # keep probability; N-mass deficit w (m - c SG) fixed globally
                Dx[x] = Dx.get(x, 0) + w * (m - c * SG)
            pi = c * pG
            marg_a += wp * pi; A += wp * np.outer(pi, pi)
            for l in range(L): cross_a[:, l] += wp * pi * x[l]
            dist = poisbin(pi)
            val_a += wp * dist[max(0, k - sum(x)):].sum()
    np.fill_diagonal(A, 0)
    delta = {}
    if mode != 'borrow' and Dx:
        D0 = sum(Dx.values()); Dl = np.array([sum(v * x[l] for x, v in Dx.items()) for l in range(L)])
        pLa = np.array(pL)
        alpha = D0; beta = (Dl - pLa * D0) / (pLa * (1 - pLa))
        for x, vx in lamL.items():
            delta[x] = vx * (alpha + float(np.dot(beta, np.array(x) - pLa)))
        # proportional singles: marginal and cross restored
        tot = sum(delta.values())
        marg_a += tot * pG / SG
        for l in range(L):
            cross_a[:, l] += sum(d * x[l] for x, d in delta.items()) * pG / SG
        val_a += sum(d * (1.0 if sum(x) + 1 >= k else 0.0) for x, d in delta.items())
    tgt = np.outer(pG, pG); np.fill_diagonal(tgt, 1)
    d = tgt - A; np.fill_diagonal(d, 0)               # pair deficits to be filled by (b)
    rel = np.array([[d[i, j] / (tau * pG[i] * pG[j]) if i != j else 9 for j in range(nG)] for i in range(nG)])
    if rel.min() < 0:
        raise AssertionError(("(a) over-covers a pair", rel.min()))
    # (b): x ~ lamL; G-law: (1-xi) Bern(p)  +  rare(theta=eta, pair fraction xi')  + residual pairs + singles
    dev = 1 - rel.min()                               # 1 - min relative deficit
    het = max((pG * (rel[i] - rel.min()))[np.arange(nG) != i].sum() for i in range(nG))
    extra_xi = (max(-dev, 0) * eta + het) / (1 - eta) + 1e-9
    b2frac = (0.25 * min(1.0, SG) / SG) if mode != 'borrow' else 0.0   # (B2) marginal per unit tau p_i
    xi = max(dev, 0) + extra_xi + b2frac / (1 - eta)
    xip = rel.min() - (1 - xi)                        # >= extra_xi > 0
    r = d - tau * (1 - xi) * np.outer(pG, pG) - tau * xip * np.outer(pG, pG); np.fill_diagonal(r, 0)
    assert r.min() >= -1e-13, r.min()
    B2 = {x: tau * 0.25 * vx * min(1.0, SG) for x, vx in lamL.items()} if mode != 'borrow' else {x: 0.0 for x in lamL}
    b2tot = sum(B2.values())
    s = pG - marg_a - tau * (1 - xi) * pG - tau * xip * eta * pG - r.sum(axis=1) - b2tot * pG / SG
    rare_prob = tau * xip * eta * eta
    empty_b = {x: tau * xi * vx + tau * (1 - xi) * vx * np.prod(1 - pG) + (1 - tau) * lam.get((x, 0), 0.0) for x, vx in lamL.items()}
    need_ps = r.sum() / 2 + s.sum() + rare_prob
    need = {x: vx * need_ps + extra.get(x, 0) + max(delta.get(x, 0), 0) + B2[x] for x, vx in lamL.items()}
    slack_ok = all(need[x] <= empty_b[x] + 1e-15 for x in lamL) and all(-delta.get(x, 0) <= B2[x] + 1e-15 for x in lamL)
    distb = poisbin(pG)
    distr = poisbin(pG / eta)
    val_b = 0.0
    for x, vx in lamL.items():
        h = sum(x)
        val_b += tau * (1 - xi) * vx * distb[max(0, k - h):].sum()
        val_b += tau * xi * vx * (1.0 if h >= k else 0.0)          # (B0) empty-G atoms
        val_b += rare_prob * vx * distr[max(0, k - h):].sum()
        val_b += vx * (r.sum() / 2) * (1.0 if h + 2 >= k else 0.0) + vx * s.sum() * (1.0 if h + 1 >= k else 0.0)
        val_b += B2[x] * (1.0 if h + 1 >= k else 0.0)
        val_b -= need[x] * (1.0 if h >= k else 0.0)   # empty atoms removed
    total = val_a + val_b
    # total probability: A (1 - tau) + extra borrowed for big atoms + B0 + B1 + rare + pairs + singles - borrowed empties
    mass = (1 - tau) + sum(extra.values()) + sum(delta.values()) + b2tot + tau * xi + tau * (1 - xi) + rare_prob + r.sum() / 2 + s.sum() - sum(need.values()) - sum(min(d, 0) for d in delta.values())
    assert abs(mass - 1) < 1e-12, mass
    marg = marg_a + tau * (1 - xi) * pG + tau * xip * eta * pG + r.sum(axis=1) + s + b2tot * pG / SG
    cross = cross_a + np.outer(tau * (1 - xi) * pG + tau * xip * eta * pG + r.sum(axis=1) + s + b2tot * pG / SG, pL)
    pair = A + tau * (1 - xi) * np.outer(pG, pG) + tau * xip * np.outer(pG, pG) + r; np.fill_diagonal(pair, 0)
    tp = np.outer(pG, pG); np.fill_diagonal(tp, 0)
    return dict(V_tilde=V, value=total, loss=V - total, s_min=s.min(), slack_ok=slack_ok, xi=xi,
                err=(np.abs(marg - pG).max(), np.abs(cross - np.outer(pG, pL)).max(), np.abs(pair - tp).max()),
                maxN=max(m for (_, m) in lam), nbig=sum(1 for (_, m) in lam if m > tmax))

if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    for trial in range(4):
        k = rng.choice([2, 3])
        pL = [rng.uniform(0.2, 0.95) for _ in range(rng.choice([1, 2]))]
        nG = int(sys.argv[2]) if len(sys.argv) > 2 else 18
        pG = [rng.uniform(0.3, 1.0) for _ in range(nG)]
        tot = rng.uniform(0.5, 1.5); pG = [v * tot / sum(pG) for v in pG]
        for tau in [float(t) for t in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["0.05", "0.1"])]:
            try:
                res = run(pL, pG, k, tau)
                print(f"k={k} pL={[round(v,3) for v in pL]} SG={tot:.3f} eta={max(pG):.3f} tau={tau}: V~={res['V_tilde']:.5f} "
                      f"value={res['value']:.5f} loss={res['loss']:.5f} s_min={res['s_min']:.2e} slack_ok={res['slack_ok']} xi={res['xi']:.3f} "
                      f"errs={res['err'][0]:.1e},{res['err'][1]:.1e},{res['err'][2]:.1e} maxN={res['maxN']} big atoms={res['nbig']}")
            except AssertionError as ex:
                print(f"k={k} tau={tau}: FAILED {ex}")
