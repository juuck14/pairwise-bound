"""Both polynomial bounds miss Pbar at one point (claims C42), checked with exact rationals.

    python -m scripts.joint_sandwich        # ~2 minutes

p (n = 20): two near-equal groups (0.006 x6, 0.018 x5), a partition-sensitive spread (half of the
small values of claims C37) and the top of C37. Lower bound S3a (pwbound.segment_lp, O(n^7)
columns) and upper bound AGG4 (min over contiguous partitions into <= 4 groups of the aggregated LP,
pwbound.aggregation) are both polynomial. Here
    S3a < Pbar < AGG4   strictly, with Pbar = L = U fixed exactly by
  L: an exact pairwise independent law (S3a columns plus atoms, from pwbound.colgen),
  U: a rational quadratic certificate valid on all 2^20 states.
The S3a side: a rational dual valid on every S3a column. The AGG4 side: for every contiguous
partition, an exact feasible aggregated law whose value exceeds U.
"""
from fractions import Fraction as Fr

import numpy as np

from pwbound.aggregation import contiguous_partitions
from pwbound.colgen import pbar_value, s3a_value
from scripts.certify_s3a import exact_entries, exact_valid, obj_of, rref_solve
from scripts.refute_s3a import exact_s3a_upper_bound
from scripts.verify_k2_aggregation_counterexamples import exact_feasible_value

VALUES = ["0.006"] * 6 + ["0.018"] * 5 + ["0.00405", "0.012", "0.0174", "0.0192", "0.02165", "0.0223"] + \
         ["0.3587", "0.3903", "0.5778"]


def main():
    p = sorted(Fr(v) for v in VALUES)
    pf = [float(v) for v in p]
    n = len(p)
    _, M, _, _ = s3a_value(pf)
    _, M, dual, _ = pbar_value(pf, master=M)
    pairs, pos, m = M.pairs, M.pos, M.m
    b = [Fr(1)] + p + [p[i] * p[j] for i, j in pairs]
    support = [k for k, wt in M.weights.items() if wt > 1e-11]
    ents = [exact_entries(k, pos) for k in support]
    wts, nfree = rref_solve([[e.get(r, Fr(0)) for e in ents] + [b[r]] for r in range(m)], len(support),
                            [M.weights[k] for k in support])
    L = sum(wt * obj_of(k) for wt, k in zip(wts, support))
    y = np.concatenate([[dual[0]], dual[1], [dual[2][i, j] for i, j in pairs]])
    rows = []
    for key, ent in M.cols:
        if abs(obj_of(key) - sum(val * y[r] for r, val in ent.items())) < 1e-9:
            e = exact_entries(key, pos)
            rows.append([e.get(r, Fr(0)) for r in range(m)] + [Fr(obj_of(key))])
    q, _ = rref_solve(rows, m, y)
    U = sum(q[r] * b[r] for r in range(m))
    valid = exact_valid(q, n, pairs) >= 0
    print(f"n = {n}: Pbar >= L = {float(L):.15f} (exact law, weights >= 0: {min(wts) >= 0 and nfree == 0})")
    print(f"        Pbar <= U = {float(U):.15f} (rational certificate valid on all 2^{n} states: {valid}); L == U: {L == U}")
    S, worst, count, _, _ = exact_s3a_upper_bound(p)
    print(f"  S3a  <= {float(S):.15f} (rational dual valid on all {count} S3a columns: {worst >= 0});  Pbar - S3a >= {float(L - S):.3e}")
    low = min((exact_feasible_value(p, part), [len(g) for g in part]) for part in contiguous_partitions(n, 4))
    print(f"  AGG4 >= {float(low[0]):.15f} (exact feasible aggregated law for every contiguous <=4-group partition; "
          f"min at sizes {low[1]});  AGG4 - Pbar >= {float(low[0] - U):.3e}")
    ok = min(wts) >= 0 and valid and worst >= 0 and S < L and low[0] > U
    print(f"  VERDICT: S3a < Pbar < AGG4 exactly: {ok}")
    return ok


if __name__ == "__main__":
    main()
