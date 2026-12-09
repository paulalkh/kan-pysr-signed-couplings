#!/usr/bin/env python3
"""Fitted-equation knockouts on frozen seed-0 pickles. Not reported in the paper.

Usage:
    python scripts/run_knockouts.py
"""
import pickle
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from knockout import LYAPUNOV_TIME, run_knockouts  # noqa: E402
from systems import pickle_path, systems  # noqa: E402

HORIZON = {
    'lv': ('full', None),
    'sir': ('full', None),
    'goodwin': ('full', None),
    'lorenz': ('lyapunov', LYAPUNOV_TIME['lorenz']),
    'rossler': ('lyapunov', LYAPUNOV_TIME['rossler']),
}
THRESHOLDS = (0.1, 0.25, 0.5, 1.0)


def load_pkl(name):
    with pickle_path(name, 0).open('rb') as handle:
        result = pickle.load(handle)
    result['equations'] = {
        key: (sp.sympify(val) if isinstance(val, str) else val)
        for key, val in result['equations'].items()
    }
    return result


def main():
    lines = [
        'Knockout = counterfactual on the fitted PySR model, not the true ODE.',
        'Horizon: full trajectory (LV/SIR/Goodwin); 1 Lyapunov time (Lorenz 1.1, Rössler 14.3).',
        'Effect = mean|Δx_i| / std(x_i) on the window. Thresholds 0.1, 0.25, 0.5, 1.0.',
    ]
    for name, cfg in systems().items():
        var_names = cfg['vars']
        t, states = cfg['gen']()
        result = load_pkl(name)
        eqs = result['equations']
        horizon, t_lyap = HORIZON[name]
        lines.append(
            f'\n======== {name}  horizon={horizon} t_lyap={t_lyap}  '
            f't=[{t[0]:.3g},{t[-1]:.3g}] n={len(t)} ========'
        )
        verdicts = {key: dict(val) for key, val in result['verdicts'].items()}
        run_knockouts(eqs, var_names, t, states, verdicts,
                      horizon=horizon, t_lyap=t_lyap, rel_diff_thresh=0.5, norm='std')
        for (i, j), val in verdicts.items():
            if not val.get('knockout'):
                continue
            lab = f'{var_names[i]}←{var_names[j]}'
            eff = val.get('knockout_effect')
            eff_s = f'{eff:.3g}' if eff is not None else '—'
            lines.append(
                f"  {lab:<16} {val['verdict']:<12} {val['knockout']:<14} "
                f"Δ={eff_s}  {val.get('knockout_reason', '')}"
            )
        lines.append('  threshold sweep (label at 0.1 / 0.25 / 0.5 / 1.0):')
        sweeps = []
        for thr in THRESHOLDS:
            vd = {key: dict(val) for key, val in result['verdicts'].items()}
            run_knockouts(eqs, var_names, t, states, vd,
                          horizon=horizon, t_lyap=t_lyap, rel_diff_thresh=thr, norm='std')
            sweeps.append(vd)
        keys = [key for key, val in sweeps[0].items() if val.get('knockout')]
        for (i, j) in keys:
            labs = [sweeps[tix][(i, j)]['knockout'] for tix in range(len(THRESHOLDS))]
            lines.append(
                f"    {var_names[i]}←{var_names[j]:<4} "
                + ' '.join(f'{a:<14}' for a in labs)
            )
    dest = ROOT / 'runs' / 'knockout_fixed.txt'
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'\nWrote {dest}')


if __name__ == '__main__':
    main()
