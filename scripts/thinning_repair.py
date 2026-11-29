"""Constructive bound for Conjecture T (claims C48): thinning one marginal a into M marginals a/M.

    python -m scripts.thinning_repair 1 300     # seed, number of random instances

From an optimal thinned law (group-count LP, exact groups) set X = 1{N >= 1}, then repair the marginal and
cross deficits with the cheapest mix of (i) switching X on at N = 0 states (free), (ii) switching X off at
N >= 1 states (free unless the state has exactly one other coordinate on). Loss + repair cost is a valid
upper bound on Pbar(thin) - Pbar(single) for that instance (float LP). Reports how often it is below the
pair mass C(M,2)(a/M)^2 created inside the thinned group.
"""
import itertools, random, math, sys
import numpy as np
from scipy.optimize import linprog
from pwbound.colgen import group_pbar

def count_lp_law(vals, sizes, k=2):
    g = len(sizes)
    states = list(itertools.product(*[range(m + 1) for m in sizes]))
    rows, rhs = [[1.0] * len(states)], [1.0]
    for a in range(g):
        rows.append([s[a] for s in states]); rhs.append(sizes[a] * vals[a])
        if sizes[a] >= 2:
            rows.append([s[a] * (s[a] - 1) for s in states]); rhs.append(sizes[a] * (sizes[a] - 1) * vals[a] ** 2)
    for a, b in itertools.combinations(range(g), 2):
        rows.append([s[a] * s[b] for s in states]); rhs.append(sizes[a] * vals[a] * sizes[b] * vals[b])
    c = [-1.0 if sum(s) >= k else 0.0 for s in states]
    res = linprog(c, A_eq=np.array(rows, float), b_eq=np.array(rhs), bounds=(0, None), method="highs")
    return -res.fun, {states[i]: res.x[i] for i in range(len(states)) if res.x[i] > 1e-12}

def check(a, M, tops):
    tv = sorted(set(tops)); ts = [tops.count(x) for x in tv]
    Pthin, law = count_lp_law([a / M] + tv, [M] + ts)
    Psingle = group_pbar(sorted([a] + tv), [1] + ts) if a < tv[0] else None
    T = len(tv)
    D0 = sum(w * max(s[0] - 1, 0) for s, w in law.items())
    Dt = [sum(w * max(s[0] - 1, 0) * s[1 + t] / ts[t] for s, w in law.items()) for t in range(T)]
    loss = sum(w for s, w in law.items() if s[0] >= 2 and sum(s[1:]) == 0)
    plus = [(s, w) for s, w in law.items() if s[0] == 0]
    minus = [(s, w) for s, w in law.items() if s[0] >= 1]
    nv = len(plus) + len(minus)
    A = np.zeros((1 + T, nv)); b = np.array([D0] + Dt)
    for j, (s, w) in enumerate(plus):
        A[0, j] = 1; A[1:, j] = [s[1 + t] / ts[t] for t in range(T)]
    for j, (s, w) in enumerate(minus):
        A[0, len(plus) + j] = -1; A[1:, len(plus) + j] = [-s[1 + t] / ts[t] for t in range(T)]
    ub = [w for _, w in plus] + [w for _, w in minus]
    cost = np.array([0.0] * len(plus) + [1.0 if sum(s[1:]) == 1 else 0.0 for s, _ in minus])
    res = linprog(cost, A_eq=A, b_eq=b, bounds=list(zip([0] * nv, ub)), method="highs")
    return dict(feasible=res.status == 0, mincost=res.fun if res.status == 0 else None, diff=(Pthin - Psingle) if Psingle else None, bound=loss, pairmass=a * a * (M - 1) / (2 * M))

if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]))
    rows = []
    for trial in range(int(sys.argv[2])):
        a = rng.choice([0.01, 0.03, 0.06, 0.1]); M = 20
        tops = sorted(round(rng.uniform(0.15, 0.9), 3) for _ in range(rng.choice([1, 2, 3])))
        if sum(tops) + a - max(tops) >= 1.98 or a >= tops[0]: continue
        try:
            r = check(a, M, tops)
        except Exception:
            continue
        if r['diff'] is None or not r['feasible']: continue
        rows.append((r['mincost'], r['bound'], r['diff'], r['pairmass'], a, tops))
    costly = [x for x in rows if x[0] > 1e-12]
    print(len(rows), 'instances with a repair;', len(costly), 'need a costly removal')
    print('bound (loss + min cost) violated by the actual increase:', sum(1 for x in rows if x[2] > x[0] + x[1] + 1e-9))
    print('max (loss + min cost) / pair mass:', max((x[0] + x[1]) / x[3] for x in rows))
    for x in sorted(costly, key=lambda x: -(x[0] + x[1]) / x[3])[:4]:
        print(f'  a={x[4]} tops={x[5]}: min cost {x[0]:.2e}, loss {x[1]:.2e}, actual increase {x[2]:.2e}, pair mass {x[3]:.2e}')
