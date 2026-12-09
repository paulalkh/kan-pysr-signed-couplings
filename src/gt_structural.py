"""Structural GT scoring used for the paper headline numbers.

Positive prediction: arbiter verdict in DIRECT or DIRECT_WEAK.
Structural truth: max |J_ij| on the trajectory > eps.
"""
import numpy as np

from assemble import DIRECT_VERDICTS

EPS = 1e-12


def structural_active(gt_jacobian):
    return np.max(np.abs(gt_jacobian), axis=0) > EPS


def score_verdicts_structural(verdicts, gt_jacobian, n_vars=None):
    if n_vars is None:
        n_vars = int(np.sqrt(len(verdicts))) if verdicts else 0
    A_true = structural_active(gt_jacobian)
    tp = fp = fn = 0
    n_direct = n_direct_weak = 0
    for (i, j), v in verdicts.items():
        pred = v['verdict'] in DIRECT_VERDICTS
        if v['verdict'] == 'DIRECT':
            n_direct += 1
        elif v['verdict'] == 'DIRECT_WEAK':
            n_direct_weak += 1
        tr = A_true[i, j]
        if pred and tr:
            tp += 1
        elif pred and not tr:
            fp += 1
        elif not pred and tr:
            fn += 1
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    return dict(tp=tp, fp=fp, fn=fn, precision=p, recall=r,
                n_direct=n_direct, n_direct_weak=n_direct_weak,
                n_pos=tp + fn)
