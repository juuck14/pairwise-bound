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
