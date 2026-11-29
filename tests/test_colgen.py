"""Column generation (pwbound.colgen) agrees with the direct LPs it replaces at larger n."""
import random

import numpy as np
import pytest

from pwbound.colgen import group_pbar, max_violation, pbar_value, s3a_value
from pwbound.general import float_tight
from pwbound.segment_lp import segment_lp


def test_max_violation_matches_brute_force():
    rng = np.random.default_rng(20261127)
    for n in (5, 8, 11):
        y0 = rng.normal()
        yv = rng.normal(size=n)
        Y = rng.normal(size=(n, n)); Y = np.triu(Y, 1); Y = Y + Y.T
        best = -np.inf
        for s in range(2 ** n):
            x = np.array([(s >> i) & 1 for i in range(n)], dtype=float)
            q = y0 + yv @ x + x @ np.triu(Y, 1) @ x
            best = max(best, (1.0 if x.sum() >= 2 else 0.0) - q)
        v, _ = max_violation(y0, yv, Y)
        assert abs(v - best) < 1e-9


@pytest.mark.parametrize("seed", [5, 6])
def test_colgen_matches_direct_lps_n9(seed):
    rng = random.Random(seed)
    p = sorted(round(rng.uniform(0.01, 0.3), 4) for _ in range(9))
    s3a_direct = segment_lp(p, 2, 3, one_design=True)[0]
    full = float_tight(p, 2)[0]
    v, M, _, slack = s3a_value(p)
    w, _, _, _ = pbar_value(p, master=M)
    assert slack < 1e-9
    assert abs(v - s3a_direct) < 1e-9
    assert abs(w - full) < 1e-9


def test_colgen_reaches_c38_value():
    # claims C38: Pbar = 1949345491/3000000000 at this n = 13 point, attained by S3a columns
    p = [0.0219] * 6 + [0.0259, 0.0278, 0.0288, 0.0398, 0.3486, 0.3688, 0.4033]
    v, M, _, _ = s3a_value(p)
    w, _, _, _ = pbar_value(p, master=M)
    assert abs(v - 1949345491 / 3000000000) < 1e-10
    assert abs(w - v) < 1e-10


def test_group_pbar_equals_full_lp_for_equal_groups():
    vals, sizes = [0.04, 0.09, 0.35], [4, 3, 2]
    p = [v for v, m in zip(vals, sizes) for _ in range(m)]
    assert abs(group_pbar(vals, sizes) - float_tight(p, 2)[0]) < 1e-9


def test_s3a_refuted_exactly_n14():
    # claims C39: exact Pbar lower bound (symmetrised count law) above an exact S3a upper bound
    from fractions import Fraction as Fr
    from scripts.refute_s3a import exact_count_lower_bound, exact_s3a_upper_bound
    vals, sizes = [Fr("0.012"), Fr("0.036"), Fr("0.37")], [6, 5, 3]
    L, _, _ = exact_count_lower_bound(vals, sizes)
    assert L == Fr(32163, 50000)
    p = sorted(v for v, m in zip(vals, sizes) for _ in range(m))
    U, worst, count, nfree, _ = exact_s3a_upper_bound(p)
    assert worst >= 0 and count == 32242
    assert U < L and float(L - U) > 4e-6
    assert abs(float_tight([float(v) for v in p], 2)[0] - float(L)) < 1e-9


def test_s3a_certified_exactly_n13():
    # the C38 point again, through the large-n certifier
    from scripts.certify_s3a import certify
    p = ["0.0219"] * 6 + ["0.0259", "0.0278", "0.0288", "0.0398", "0.3486", "0.3688", "0.4033"]
    res = certify(p, verbose=False)
    assert res["equal"] and res["L"] * 3000000000 == 1949345491


def test_two_design_family_refuted_exactly_n14():
    # claims C41: two designs per column are not enough with three near-equal groups
    from fractions import Fraction as Fr
    from scripts.refute_s3a import exact_count_lower_bound, exact_family_upper_bound
    vals, sizes = [Fr("0.003"), Fr("0.0075"), Fr("0.01875"), Fr("0.35")], [3, 5, 3, 3]
    L, _, _ = exact_count_lower_bound(vals, sizes)
    assert L == Fr(63448191, 136000000)
    p = sorted(v for v, m in zip(vals, sizes) for _ in range(m))
    U, worst, count, _, _ = exact_family_upper_bound(p, 3, 2)
    assert worst >= 0 and count == 138933 and U < L


def test_pbar_is_monotone_and_one_lipschitz():
    # Lemma L1 (k2_structure §20): 0 <= Pbar(p + d e_j) - Pbar(p) <= d
    rng = random.Random(20261127)
    for _ in range(12):
        n = rng.randint(4, 7)
        p = [rng.uniform(0.01, 0.6) for _ in range(n)]
        j = rng.randrange(n)
        d = rng.uniform(0, 1 - p[j])
        q = list(p); q[j] += d
        a, b = float_tight(p, 2)[0], float_tight(q, 2)[0]
        assert -1e-9 <= b - a <= d + 1e-9


def test_rounding_approximation_scheme():
    # Proposition A3: Pbar(p) <= V <= Pbar(p) + eps with few distinct values
    from pwbound.approx import approx_pbar, round_up
    rng = random.Random(7)
    for _ in range(6):
        n = rng.randint(6, 9)
        p = [rng.uniform(0.002, 0.45) for _ in range(n)]
        eps = 0.05
        V, g = approx_pbar(p, eps)
        P = float_tight(p, 2)[0]
        assert P - 1e-9 <= V <= P + eps + 1e-9
        q, err = round_up(p, eps)
        assert all(a >= b for a, b in zip(q, p)) and err <= eps + 1e-12


def test_merging_lowers_pbar_at_most_second_order():
    # Lemma E3 (claims C46): Pbar(p) <= Pbar(p~) + sum (p_i - mean)^2 / (m - 1)
    rng = random.Random(46)
    checked = 0
    for _ in range(40):
        m = rng.randint(2, 6); big = rng.randint(1, 3)
        if m + big > 9:
            continue
        eta = rng.choice([0.02, 0.08, 0.2])
        small = [rng.uniform(0.05, 1) * eta for _ in range(m)]
        top = [rng.uniform(0.1, 0.7) for _ in range(big)]
        p = small + top
        if sum(p) - max(p) >= 1.98:
            continue
        vb = sum(small) / m
        a = float_tight(p, 2)[0]
        b = float_tight([vb] * m + top, 2)[0]
        sq = sum((x - vb) ** 2 for x in small)
        assert a <= b + sq / (m - 1) + 1e-9
        checked += 1
    assert checked >= 20


def test_rounding_scheme_any_k():
    # Proposition A3' (k2_structure §20.5): |V - Pbar(n,k,p)| <= eps for k = 3, no certainty criterion used
    from pwbound.approx import approx_pbar_k
    rng = random.Random(33)
    for _ in range(6):
        n = rng.randint(6, 9)
        p = [rng.uniform(0.01, 0.6) for _ in range(n)]
        eps = 0.05
        V, kind, g = approx_pbar_k(p, 3, eps)
        P = float_tight(p, 3)[0]
        assert P - 1e-9 <= V <= P + eps + 1e-9


def test_bp_over_pbar_limit_constant():
    # claims C49: with p = (1, b, s/m x m), Pbar = b + s - b s (KHW on the rest) and BP -> min(S2, S1/2),
    # so the ratio tends to R(b, s); on the curve b + s + 2bs + s^2 = 1 its maximum is
    # R* = (s^2 + 2s + 2) / (2 (s^3 + 2s^2 - s + 1)) at the root s* of s^4 + 4s^3 + 11s^2 + 6s - 4.
    from fractions import Fraction as Fr
    import sympy as sp
    s = sp.symbols("s")
    root = sp.nsolve(s**4 + 4 * s**3 + 11 * s**2 + 6 * s - 4, s, 0.37, prec=30)
    Rstar = (root**2 + 2 * root + 2) / (2 * (root**3 + 2 * root**2 - root + 1))
    assert abs(float(Rstar) - 1.5071411506052477) < 1e-12
    b0, s0 = Fr(279041, 10**6), Fr(373289, 10**6)
    def r_inf(b, s):
        S1, S2 = 1 + b + s, b + s + b * s + s * s / 2
        return min(S2, S1 / 2) / (b + s - b * s)
    assert abs(float(r_inf(b0, s0)) - float(Rstar)) < 1e-6   # the maximum sits on a kink: rounding costs first order
    for i in range(-20, 21, 5):
        for j in range(-20, 21, 5):
            assert r_inf(b0 + Fr(i, 10**4), s0 + Fr(j, 10**4)) <= float(Rstar) + 1e-12
    # finite m: the exact BP of the m-point instance is below the limit and approaches it
    from pwbound.general import bp_value
    m = 60
    p = [Fr(1), b0] + [s0 / m] * m
    ratio = bp_value(p, 2) / (b0 + s0 - b0 * s0)
    assert Fr(15, 10) < ratio < Rstar + Fr(1, 10**9)


def _p_ge2_indep(p):
    """P(S >= 2) for independent Bernoulli(p_i), by the O(n) recursion on P(S = 0), P(S = 1)."""
    q0, q1 = 1.0, 0.0
    for v in p:
        q0, q1 = q0 * (1 - v), q1 * (1 - v) + q0 * v
    return 1 - q0 - q1


def test_theorem_i_independent_law_constant():
    # claims C50 / k2_structure §22.1: P_ind(S >= 2) >= c min(e2, S1/2, 1), c = 2(e - 2)/e, with the
    # computer-assisted steps of the proof (exact Sturm counts for m = 2..7, interval constants), plus an
    # independent random test that does not use the proof's reduction (near-extremal shapes included)
    import math
    from scripts.conjecture_i_band import exact_small_m, interval_constants
    for m in range(2, 8):
        _, roots, at1 = exact_small_m(m)
        assert roots == 0 and at1 > 0
    for name, val in interval_constants().items():
        if "= 0" in name:
            assert val.a <= 0 <= val.b
        elif "< 0" in name and ">" not in name:
            assert val.b < 0
        else:
            assert val.a > 0
    c = 2 * (math.e - 2) / math.e
    rng = random.Random(50)
    worst = math.inf
    for trial in range(4000):
        kind = trial % 4
        if kind == 0:                       # free values
            p = [rng.random() ** rng.choice([1, 2, 4]) for _ in range(rng.randint(2, 12))]
        elif kind == 1:                     # one coordinate + many small ones (the tight shape)
            m = rng.randint(5, 400)
            mu = rng.uniform(0.3, 1.7)
            p = [rng.uniform(0, 1)] + [mu / m] * m
        elif kind == 2:                     # two values
            m1, m2 = rng.randint(1, 30), rng.randint(1, 30)
            p = [rng.uniform(0, 1.5 / m1)] * m1 + [rng.uniform(0, 1.5 / m2)] * m2
        else:                               # binomial near q = 1/(m - 1)
            m = rng.randint(2, 300)
            p = [min(1.0, rng.uniform(0.5, 1.5) / max(1, m - 1))] * m
        s1 = sum(p)
        e2 = (s1 * s1 - sum(v * v for v in p)) / 2
        target = c * min(e2, s1 / 2, 1)
        if target > 1e-9:
            worst = min(worst, _p_ge2_indep(p) / target)
    assert worst >= 1 - 1e-9
    # the constant is approached by p_i = 1/n: ratio -> 1 (from above)
    n = 10**5
    p = [1 / n] * n
    assert 1 < _p_ge2_indep(p) / (c * (n - 1) / (2 * n)) < 1 + 1e-4


def test_theorem_k_constant_factor_any_k():
    # claims C52 / k2_structure §23: the small-mass k-set packing law is exactly pairwise independent with
    # P(S >= k) >= e_k/e_{k-2} >= e2(p minus top k-2)/C(k,2), and LP Pbar <= V_k (upper bound)
    from scripts.constant_factor_k import main
    assert main(lp_check=True)
    # V_k / Pbar reaches about C(k,2) for small identical marginals (so V_k's own constant is >= C(k,2))
    lam, m = 0.05, 30
    vals, sizes = [lam / m], [m]
    P3 = group_pbar(vals, sizes, 3)
    e2 = m * (m - 1) / 2 * (lam / m) ** 2
    e2_rest = (m - 1) * (m - 2) / 2 * (lam / m) ** 2
    assert abs(P3 - e2 / 3) < 1e-9 and 2.5 < e2_rest / P3 < 3.0


def test_proposition_p_small_marginals_k2():
    # claims C53 / k2_structure §21: rare independent event + pairs + singles is exactly pairwise independent
    # and gives P(S >= 2) >= U - 3 eta / 2; and the LP value stays within 3 eta of U on a grouped instance
    from scripts.small_marginals_k2 import main, main_k3, main_k4, main_k5
    assert main() and main_k3() and main_k4() and main_k5()
    vals, sizes = [0.08, 0.05], [12, 10]
    p = [v for v, m in zip(vals, sizes) for _ in range(m)]
    s1 = sum(p)
    e2 = (s1 * s1 - sum(v * v for v in p)) / 2
    U = min(e2, s1 / 2, 1)
    P = group_pbar(vals, sizes, 2)
    assert U - 3 * max(p) - 1e-9 <= P <= U + 1e-9


def test_theorem_p_infinity_k6_realisation():
    # claims C57: the slack-constrained BP target for k = 6 (support {2, 3, 6}) is realised by packings, pairs,
    # singles and a rare event with all masses >= 0 and total <= 1 (exact symmetric-function formulas)
    from scripts.small_marginals_allk import main
    assert main()


def test_c49_with_a_unit_marginal():
    # k2_structure §21, Proposition C49_1: with a coordinate equal to 1, BP/Pbar <= R(b, s) and sup R = R*;
    # grid check of the explicit two-variable bound, plus two exact instances (LP) below R*
    R_star = 1.5071411506052477
    b = np.linspace(0, 1, 801)[:, None]
    s = np.linspace(0, 2, 1601)[None, :]
    U = np.minimum(np.minimum(b + s + b * s + s * s / 2, (1 + b + s) / 2), 1.0)
    K = np.minimum(1.0, b + s - b * s)
    R = np.where(K > 0, U / np.where(K > 0, K, 1), 0)
    assert R.max() <= R_star + 1e-9 and R.max() > R_star - 1e-4
    from fractions import Fraction as Fr
    from pwbound.general import bp_value
    for p in ([1.0, 0.3, 0.1, 0.1, 0.1, 0.05], [1.0, 0.5, 0.25, 0.2]):
        P = float_tight(p, 2)[0]
        bp = float(bp_value([Fr(v).limit_denominator(10**6) for v in p], 2))
        assert bp / P <= R_star + 1e-6


def test_theorem_s1_second_certificate_exactness():
    # exactness §4, Theorem S_1: Pbar = B1 = (1 - S1 + S2)/C(k-1,2) iff a k-set packing w with sum B1 and
    # p_i (1 - LOO_i) + (k-2) sum_{A ni i} w_A >= 0 exists; compare with LP values (k = 4, small n)
    import itertools
    import math
    from scipy.optimize import linprog

    def crit(p, k):
        n = len(p)
        S1 = sum(p)
        e2 = (S1 * S1 - sum(v * v for v in p)) / 2
        B1 = (1 - S1 + e2) / math.comb(k - 1, 2)
        sets = list(itertools.combinations(range(n), k))
        A_ub, b_ub = [], []
        for i, j in itertools.combinations(range(n), 2):
            A_ub.append([1.0 if (i in T and j in T) else 0.0 for T in sets])
            b_ub.append(p[i] * p[j])
        for i in range(n):
            A_ub.append([-(k - 2) * (1.0 if i in T else 0.0) for T in sets])
            b_ub.append(p[i] * (1 - (S1 - p[i])))
        r = linprog(np.zeros(len(sets)), A_ub=A_ub, b_ub=b_ub, A_eq=[np.ones(len(sets))], b_eq=[B1],
                    bounds=(0, None), method="highs")
        return B1, r.status == 0

    rng = random.Random(2)
    seen_equal = 0
    for _ in range(25):
        n = rng.randint(6, 7)
        p = [rng.uniform(0.15, 0.5) for _ in range(n)]
        s = sum(p)
        p = [v * rng.uniform(1.6, 2.6) / s for v in p]
        if max(p) >= 1:
            continue
        P = float_tight(p, 4)[0]
        B1, feas = crit(p, 4)
        assert P <= B1 + 1e-7
        assert (abs(P - B1) < 1e-7) == feas
        seen_equal += feas
    assert seen_equal >= 1


def test_merging_construction_small_instance():
    # notes/proofs/merging.md (Theorem M): the float construction gives an exactly pairwise independent law for
    # heterogeneous small marginals (all masses >= 0, total mass 1, moments to 1e-12) with value >= (1-tau) Pbar(p~) - small
    from scripts.merge_construction import run
    pG = [0.04] * 4 + [0.012] * 16
    for mode in ("borrow", "global"):
        r = run([0.55], pG, 2, 0.3, mode=mode)
        assert r["s_min"] >= -1e-12 and r["slack_ok"]
        assert max(r["err"]) < 1e-12
        assert r["value"] >= (1 - 0.3) * r["V_tilde"] - 0.05


def test_e3_partial_results():
    """C63: E3 at n = 5 (Petersen inverse), the rigorous max p <= 1/5 check, and the first-zero block test."""
    from scripts.e3_partial import n5_check, verify_fifth, block_check
    assert n5_check(trials=4000)
    assert verify_fifth()
    assert block_check(trials=150)


def test_c49_proof_quick_checks():
    """Theorem C49: the analytic-region checks inside N and an LP sanity check (the long box run is in the script)."""
    from scripts.c49_proof import n_checks, lp_sanity
    assert n_checks(verbose=False)
    assert lp_sanity(trials=40)


def test_k3_lemma_partial_box_run():
    """Theorem K3 (C64): the interval branch-and-bound on the cheap mu-ranges (the full run is scripts/k3_proof.py)."""
    from scripts.k3_proof import run
    assert run(1.6, 2.4) and run(2.4, 5.6)


def test_k4_lemma_spot_boxes():
    """Theorem K4 (C65): a few previously hard boxes certify quickly (the full run is scripts/k4_proof.py)."""
    import numpy as np
    from scripts.k4_proof import G4_lower, I
    gb = np.linspace(0.17, 0.255, 9); u = np.linspace(0, 1, 4); gr = np.linspace(0, 2, 9)
    for (i, j, k, l, q) in [(6, 0, 2, 0, 1), (0, 0, 0, 0, 0), (7, 0, 0, 0, 2)]:
        box = [(gb[i], gb[i + 1]), (u[j], u[j + 1]), (u[k], u[k + 1]), (gr[l], gr[l + 1]), (u[q], u[q + 1])]
        g = G4_lower(*[I(np.array([a]), np.array([b])) for a, b in box])
        assert g[0] >= 0


def test_e3_two_moment_021():
    """C63(d): the explicit triangle decomposition is valid for max p <= 0.21 S (interval branch-and-bound, ~35 s)."""
    from scripts.e3_two_moment import run
    assert run()


def test_e3_single_j_spot():
    """C63(e) spot check: the rigorous single-J box bound dominates the true first-zero criterion and is < 1 (max p <= 0.23 S)."""
    import numpy as np, mpmath as mp
    from scripts import e3_single_j as E
    rng = np.random.default_rng(3); C = 0.23; checked = 0
    for _ in range(12):
        n = int(rng.integers(5, 10)); k = int(rng.integers(0, 4))
        big = C * (1 - rng.random(k) * 0.05); rest = 1 - big.sum()
        w = rng.dirichlet(np.ones(n - k)) * rest
        if w.max() > C:
            continue
        p = np.concatenate([big, w]); p = p / p.sum()
        D = 1 - 2 * p[:, None] - 2 * p[None, :]; W = p[None, :] / D; np.fill_diagonal(W, 0); h = W.sum(1)
        for i in range(len(p)):
            others = [l for l in range(len(p)) if l != i]; j = max(others, key=lambda l: p[l]); R = [r for r in others if r != j]
            kap = W[i, j] / (1 + h[j]); c = W[i, R] - kap * W[j, R]; val = kap + (np.maximum(c, 0) / (1 + h[R])).sum()
            x, y, Mr, Tr = p[i], p[j], (p[R] ** 2).sum(), (p[R] ** 3).sum(); e = 1e-7
            bd = E.box_bound(*[mp.mpf(v) for v in (max(x - e, 0), x + e, max(y - e, 0), y + e, max(Mr - e, 0), Mr + e, max(Tr - e, 0), Tr + e)])
            assert val <= float(bd) < 1
            checked += 1
    assert checked > 20


def test_k3_sharp_integrality_cut():
    """E = e2(R) >= k m (2 mu - (k+1) m)/2 for every integer k >= 0 when R has entries <= m = max R and sum mu."""
    import numpy as np
    rng = np.random.default_rng(5)
    for _ in range(2000):
        R = rng.random(int(rng.integers(1, 30))) ** rng.choice([1, 3]); m = R.max(); mu = R.sum()
        E = (mu * mu - (R * R).sum()) / 2
        for k in range(0, int(mu / m) + 5):
            assert E >= k * m * (2 * mu - (k + 1) * m) / 2 - 1e-12


def test_k3_sharp_partial_box_run():
    """Theorem K3 (sharp, c3 = 3, threshold 0.24): the two fast mu-ranges of the certified box run, in a subprocess."""
    import os, subprocess, sys
    env = dict(os.environ, K3_C3="3.0", K3_E3="24")
    for a, b in [("1.6", "2.4"), ("2.4", "6.7")]:
        r = subprocess.run([sys.executable, "-m", "scripts.k3_sharp", a, b], env=env, capture_output=True, text=True, timeout=600)
        assert r.returncode == 0 and "certified" in r.stdout, r.stdout[-500:]


def test_k4_p3_bounds_below_lp():
    """The P̄₃(R) lower bounds of scripts/k4_proof.py (three atoms, two large entries, conditioning on the top,
    Theorem S with the top lowered) never exceed the exact LP value on random small R (entries <= 1/2)."""
    import itertools
    from scipy.optimize import linprog
    import scripts.k4_proof as K
    from scripts.c49_proof import I
    from scripts.k3_sharp import thS_reduced
    rng = np.random.default_rng(11)
    Iv = lambda x: I(np.array([x]), np.array([x]))
    e2 = lambda v: (v.sum() ** 2 - (v * v).sum()) / 2
    for _ in range(150):
        n = int(rng.integers(3, 7)); mode = int(rng.integers(3))
        if mode == 0: q = rng.uniform(0, 0.5, n)
        elif mode == 1: q = 0.5 * rng.uniform(0.6, 1, n) * rng.uniform(0.2, 1)
        else: q = np.r_[rng.uniform(0.2, 0.5, 2), rng.dirichlet(np.ones(n - 2)) * rng.uniform(0, 1.0)]
        q = np.sort(np.minimum(q, 0.5))[::-1]
        m, m2, rest = q[0], q[1], q[2:]; r = rest.sum()
        v3, qlo = K.p3_three(Iv(0.5), Iv(m), Iv(m2), Iv(r), Iv(e2(rest)))
        vc = K.p3_cond(Iv(0.5), Iv(m), Iv(m2), Iv(r), Iv(e2(q[1:])), Iv(e2(rest)), qlo)
        vs = thS_reduced(Iv(q[1:].sum()), Iv(e2(q[1:])), Iv(m2), Iv(m))
        atoms = np.array(list(itertools.product([0, 1], repeat=n)))
        A = [np.ones(len(atoms))] + [atoms[:, i] for i in range(n)] + [atoms[:, i] * atoms[:, j] for i, j in itertools.combinations(range(n), 2)]
        bq = [1] + list(q) + [q[i] * q[j] for i, j in itertools.combinations(range(n), 2)]
        lp = -linprog(-(atoms.sum(1) >= 3).astype(float), A_eq=np.array(A), b_eq=bq, bounds=[(0, None)] * len(atoms), method="highs").fun
        assert max(v3[0], vc[0], vs[0]) <= lp + 1e-9


def test_k4_sharp_partial_box_run():
    """Theorem K4 (sharp, c4 = 6, version 8.3): the box run on b in [0.49, 0.5] (next to the analytic b >= 1/2),
    which exercises the exact Poisson-face and conditioning certificates, in a subprocess."""
    import os, subprocess, sys
    env = dict(os.environ, K4_C4="6.0", K4_MAXDEPTH="80")
    r = subprocess.run([sys.executable, "-m", "scripts.k4_proof", "0.49", "0.5"], env=env, capture_output=True, text=True, timeout=1200)
    assert r.returncode == 0 and "certified" in r.stdout, r.stdout[-500:]


def test_k4_p3_pack_and_e4_below_lp():
    """Version 8.5 lower bounds: the triple packing p3_pack <= P̄₃(R) and the 4-set packing value with e4 lower bounds
    <= P̄₄ (exact LP on random small vectors, point boxes)."""
    import itertools
    from scipy.optimize import linprog
    import scripts.k4_proof as K
    from scripts.c49_proof import I
    rng = np.random.default_rng(13)
    Iv = lambda x: I(np.array([x]), np.array([x]))
    e2 = lambda v: (v.sum() ** 2 - (v * v).sum()) / 2
    def lp(q, k):
        n = len(q); atoms = np.array(list(itertools.product([0, 1], repeat=n)))
        A = [np.ones(len(atoms))] + [atoms[:, i] for i in range(n)] + [atoms[:, i] * atoms[:, j] for i, j in itertools.combinations(range(n), 2)]
        bq = [1] + list(q) + [q[i] * q[j] for i, j in itertools.combinations(range(n), 2)]
        return -linprog(-(atoms.sum(1) >= k).astype(float), A_eq=np.array(A), b_eq=bq, bounds=[(0, None)] * len(atoms), method="highs").fun
    checked = 0
    for _ in range(400):
        n = int(rng.integers(3, 7))
        q = np.sort(np.r_[rng.uniform(0.1, 0.45, 2), rng.dirichlet(np.ones(n - 2)) * rng.uniform(0.05, 1.2)])[::-1]
        q = np.minimum(q, 0.45); m, m2, rest = q[0], q[1], q[2:]; r = rest.sum()
        v = K.p3_pack(Iv(m), Iv(m2), Iv(r), Iv(e2(rest)), Iv(e2(q)), Iv(q.sum()))[0]
        if v > 0:
            assert v <= lp(q, 3) + 1e-9; checked += 1
    assert checked > 20
