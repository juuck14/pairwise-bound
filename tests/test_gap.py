"""Pairwise versus mutual independence (claims C50, C51) as plotted by scripts/plot_gap.py,
and the hand-check example of presentation/checks.md step 1."""
import math
from fractions import Fraction
from itertools import combinations
from math import comb

from pwbound.general import verify_law
from pwbound.rn_bounds import bp_closed_form, identical_closed_form
from scripts.plot_gap import ratio


def test_closed_form_matches_theorem_4_1_for_identical_marginals():
    for n in (5, 7, 12):
        for k in range(1, n + 1):
            for num in range(1, 40):
                p = Fraction(num, 40)
                s2 = Fraction(n * (n - 1), 2) * p * p
                assert bp_closed_form(n, k, n * p, s2) == identical_closed_form(p, n, k)


def test_peaks_at_lambda_one_approach_the_sharp_constants():
    gamma1 = math.e / (math.e - 1)
    gamma2 = math.e / (2 * (math.e - 2))
    r1, r2 = ratio(1, 1), ratio(1, 2)
    assert gamma1 - 3e-3 < r1 <= gamma1
    assert gamma2 - 3e-3 < r2 <= gamma2


def test_k3_ratio_grows_like_one_over_lambda():
    for d in (10, 20, 40):
        assert ratio(Fraction(1, d), 3) > 0.9 * d


def _law_with_counts_0_1_3(n, lam):
    """S takes only 0, 1, 3; given S, the positions are uniform (exchangeable law)."""
    p = Fraction(lam) / n
    e2 = comb(n, 2) * p * p
    mass = {3: e2 / 3, 1: lam - e2}
    mass[0] = 1 - sum(mass.values())
    law = {}
    for s, w in mass.items():
        chosen_sets = list(combinations(range(n), s))
        for chosen in chosen_sets:
            x = tuple(int(i in chosen) for i in range(n))
            law[x] = law.get(x, 0) + w / len(chosen_sets)
    return [p] * n, law


def test_hand_check_example_for_k3():
    cases = ((4, Fraction(1), Fraction(1, 8), Fraction(13, 256)),
             (4, Fraction(1, 2), Fraction(1, 32), Fraction(29, 4096)))
    for n, lam, pairwise_tail, independent_tail in cases:
        p, law = _law_with_counts_0_1_3(n, lam)
        s_law = verify_law(p, law)          # raises unless pairwise independent with marginals p
        assert sum(w for s, w in s_law.items() if s >= 3) == pairwise_tail
        q = p[0]
        assert sum(comb(n, s) * q**s * (1 - q) ** (n - s) for s in range(3, n + 1)) == independent_tail
