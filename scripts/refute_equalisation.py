"""Exact refutation of Conjecture E (claims C45): equalising small marginals can change Pbar at first order.

    python -m scripts.refute_equalisation        # a few seconds

At p~ = (0.08 x6, 0.5827, 0.4812) and p_t = p~ + t (e_1 - e_2), the drop Pbar(p~) - Pbar(p_t) is
certified from both sides with rationals for t = 1/100, 1/1000, 1/10000:
  Pbar(p~) >= L: an exact pairwise independent law (HiGHS support solved exactly, weights >= 0);
  Pbar(p_t) <= U_t: a rational quadratic certificate valid on all 2^8 states (exact_optimal_dual).
The ratio (L - U_t) / sum_i (p_t,i - mean)^2 = (L - U_t) / (2 t^2) grows like 1/t, so no constant C
bounds |Pbar(p~) - Pbar(p)| by C sum (p_i - mean)^2. The drop is about 0.384 t: first order.
main_eprime: the weaker C eta sum |p_i - mean| also fails (ratio ~ (m-2)/2), though the absolute drop
stays below (sum of the small marginals) * t; see Conjecture E''' in notes/k2_structure.md §20.3.
"""
from fractions import Fraction as Fr

from pwbound.general import float_tight, solve_exact_on_support
from scripts.verify_k2_aggregation_counterexamples import exact_optimal_dual

BASE = [Fr(8, 100)] * 6 + [Fr(5827, 10000), Fr(4812, 10000)]


def exact_lower(p):
    val, law = float_tight([float(v) for v in p], 2)
    ex = solve_exact_on_support(p, list(law))
    assert ex is not None and min(ex.values()) >= 0
    return sum(w for x, w in ex.items() if sum(x) >= 2)


def main():
    L = exact_lower(BASE)
    print(f"Pbar(p~) >= L = {L} ~ {float(L):.12f}")
    ok = True
    for t in (Fr(1, 100), Fr(1, 1000), Fr(1, 10000)):
        p = list(BASE); p[0] += t; p[1] -= t
        U, valid, _ = exact_optimal_dual(p)
        ratio = (L - U) / (2 * t * t)
        print(f"  t = {t}: Pbar(p_t) <= U = {float(U):.12f} (valid on all 2^8 states: {valid}); "
              f"drop >= {float(L - U):.4e}, drop/t >= {float((L - U) / t):.4f}, drop/sum sq >= {float(ratio):.1f}")
        ok = ok and valid and U < L
    print(f"  VERDICT: ratio grows like 1/t (Conjecture E false): {ok}")
    return ok


def main_eprime():
    """Conjecture E' (error <= C eta sum|dev|) fails: one transposition direction with m small coordinates
    of sum 3/10 and top (6/10, 4/10) gives an exact ratio about (m - 2)/2 (m = 8, 10, 12)."""
    ok = True
    for m in (8, 10, 12):
        v = Fr(3, 10) / m
        base = [v] * m + [Fr(6, 10), Fr(4, 10)]
        L = exact_lower(base)
        t = v / 1000
        p = list(base); p[0] += t; p[1] -= t
        U, valid, _ = exact_optimal_dual(p)
        r = (L - U) / ((v + t) * 2 * t)
        print(f"  E': m = {m}: drop >= {float(L - U):.4e} (drop/t >= {float((L - U) / t):.4f}); "
              f"ratio drop/(eta sum|dev|) >= {float(r):.2f} (certificate valid: {valid})")
        ok = ok and valid and U < L
    print(f"  VERDICT: E' ratio grows with m (Conjecture E' false): {ok}")
    return ok


if __name__ == "__main__":
    main()
    main_eprime()
