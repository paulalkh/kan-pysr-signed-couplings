#!/usr/bin/env python3
"""oCSE parent-set diagnostic (paper: local permutation, k=5, 100 surrogates).

Usage:
    python scripts/run_ocse.py --surrogate local --n-surr 100 --deriv forward
    python scripts/run_ocse.py --systems goodwin --surrogate local --n-surr 100
"""
import argparse
import pickle
import sys
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from arbiter import upgrade_labels  # noqa: E402
from equation_accuracy import BENCHMARK_TRUE_RHS  # noqa: E402
from ocse import ocse_adjacency, pairwise_cmi_table  # noqa: E402
from systems import pickle_path, systems  # noqa: E402


def pysr_adjacency(equations, var_names):
    n = len(var_names)
    symbols = [sp.Symbol(f'x{i}') for i in range(n)]
    adj = np.zeros((n, n), dtype=bool)
    for i, name in enumerate(var_names):
        expr = equations[name]
        expr = sp.sympify(expr) if isinstance(expr, str) else expr
        for j in range(n):
            adj[i, j] = symbols[j] in expr.free_symbols
    return adj


def kan_adjacency(kan_signs, n):
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            adj[i, j] = kan_signs[(i, j)]['sign'] not in ('absent', 'zero')
    return adj


def truth_adjacency(gt_jac):
    return np.max(np.abs(gt_jac), axis=0) > 1e-12


def main():
    names = [name for name in systems() if name in BENCHMARK_TRUE_RHS]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--systems', nargs='+', default=['lv', 'sir', 'goodwin'],
                        choices=names)
    parser.add_argument('--k', type=int, default=5)
    parser.add_argument('--alpha', type=float, default=0.05)
    parser.add_argument('--n-surr', type=int, default=100)
    parser.add_argument('--surrogate', default='local',
                        choices=['aaft', 'shuffle', 'local'])
    parser.add_argument('--deriv', default='forward',
                        choices=['forward', 'central', 'oracle'])
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--verbose', action='store_true')
    args = parser.parse_args()

    summary = []
    for name in args.systems:
        cfg = systems()[name]
        var_names = cfg['vars']
        n = len(var_names)
        t, states = cfg['gen']()
        with pickle_path(name, 0).open('rb') as handle:
            result = upgrade_labels(pickle.load(handle))
        true_adj = truth_adjacency(cfg['gt'](states))
        pysr_adj = pysr_adjacency(result['equations'], var_names)
        kan_adj = kan_adjacency(result['kan_signs'], n)
        print(f'\n=== {name}  (k={args.k}, alpha={args.alpha}, n_surr={args.n_surr}, '
              f'surrogate={args.surrogate}, deriv={args.deriv}) ===')
        ocse_adj, _ = ocse_adjacency(
            t, states, k=args.k, alpha=args.alpha, n_surr=args.n_surr,
            surrogate=args.surrogate, verbose=args.verbose, var_names=var_names,
            deriv=args.deriv, true_rhs=BENCHMARK_TRUE_RHS[name], seed=args.seed,
        )
        cmi = pairwise_cmi_table(t, states, k=args.k, deriv=args.deriv,
                                 true_rhs=BENCHMARK_TRUE_RHS[name])
        print(f"  {'coupling':10s} {'truth':>5s} {'oCSE':>5s} {'PySR':>5s} {'KAN':>5s}  "
              f"{'CMI|rest':>9s}  note")
        print('  ' + '-' * 62)
        tp = fp = fn = 0
        for i in range(n):
            for j in range(n):
                tr, oc, py, ka = true_adj[i, j], ocse_adj[i, j], pysr_adj[i, j], kan_adj[i, j]
                note = ''
                if oc and not tr:
                    note = 'oCSE FP'
                    fp += 1
                elif tr and not oc:
                    note = 'oCSE miss'
                    fn += 1
                elif tr and oc:
                    tp += 1
                if ka and not tr:
                    note += (' | ' if note else '') + 'KAN FP'
                if py and not tr:
                    note += (' | ' if note else '') + 'PySR FP'
                print(f"  {var_names[i]+'←'+var_names[j]:10s} {str(tr):>5s} {str(oc):>5s} "
                      f"{str(py):>5s} {str(ka):>5s}  {cmi[i, j]:9.4f}  {note}")
        prec = tp / (tp + fp) if tp + fp else 0.0
        rec = tp / (tp + fn) if tp + fn else 0.0
        print(f'  oCSE skeleton vs truth: TP={tp} FP={fp} FN={fn}  '
              f'P={prec:.2f} R={rec:.2f}')
        summary.append((name, tp, fp, fn, prec, rec))
        if name == 'goodwin':
            i, j = var_names.index('P'), var_names.index('R')
            print(f'\n  P←R: oCSE parent={ocse_adj[i, j]}  CMI|rest={cmi[i, j]:.4f}')
            i, j = var_names.index('M'), var_names.index('R')
            print(f'  M←R: oCSE parent={ocse_adj[i, j]}  CMI|rest={cmi[i, j]:.4f}')
            i, j = var_names.index('M'), var_names.index('M')
            print(f'  M←M: oCSE parent={ocse_adj[i, j]}  CMI|rest={cmi[i, j]:.4f}')

    print('\n=== summary ===')
    for name, tp, fp, fn, prec, rec in summary:
        print(f'  {name:8s} TP={tp} FP={fp} FN={fn}  P={prec:.2f} R={rec:.2f}')


if __name__ == '__main__':
    main()
