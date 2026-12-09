#!/usr/bin/env python3
"""Retrain KAN with Heun; reuse frozen PySR equations from seed-0 pickles.

Paper results: Goodwin M←M 1/5 Euler → 5/5 Heun; Lorenz y←y UNRESOLVED 5/5;
Rössler z←x ABSENT 5/5.

Usage:
    python scripts/run_heun.py --systems goodwin --kan-seeds 0 1 2 3 4
"""
import argparse
import csv
import pickle
import sys
from pathlib import Path

import sympy as sp
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

import config  # noqa: E402
from assemble import DIRECT_VERDICTS, assemble  # noqa: E402
from encoder import Encoder  # noqa: E402
from kan_ode import KANODE, train_kan_ode, train_kan_ode_segments  # noqa: E402
from systems import pickle_path, systems  # noqa: E402


def load_equations(name):
    with pickle_path(name, 0).open('rb') as handle:
        result = pickle.load(handle)
    return {
        key: (sp.sympify(val) if isinstance(val, str) else val)
        for key, val in result['equations'].items()
    }, result.get('selection_reports')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--systems', nargs='+', default=['goodwin'],
                        choices=list(systems()))
    parser.add_argument('--kan-seeds', nargs='+', type=int, default=[0, 1, 2, 3, 4])
    parser.add_argument('--epochs', type=int, default=config.TRAIN_EPOCHS)
    parser.add_argument('--out-dir', default=str(ROOT / 'runs' / 'heun'))
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in args.systems:
        cfg = systems()[name]
        t, states = cfg['gen']()
        equations, reports = load_equations(name)
        gt = cfg['gt'](states)
        for seed in args.kan_seeds:
            print(f'\n{name} KAN seed {seed} method=heun')
            t_enc, encoded = Encoder().fit_transform(t, states)
            torch.manual_seed(seed)
            model = KANODE(n_vars=states.shape[1], hidden=cfg['hidden'])
            if cfg.get('segment'):
                train_kan_ode_segments(
                    model, t, encoded,
                    seg_len=cfg.get('seg_len', config.SEGMENT_LEN),
                    stride=cfg.get('stride', config.SEGMENT_STRIDE),
                    n_epochs=args.epochs, lr=config.TRAIN_LR, method='heun',
                    verbose=False,
                )
            else:
                x0 = torch.tensor(encoded[0], dtype=torch.float32).unsqueeze(0)
                t_t = torch.tensor(t_enc, dtype=torch.float32)
                train_kan_ode(
                    model, x0, t_t, encoded,
                    n_epochs=args.epochs, lr=config.TRAIN_LR, method='heun',
                )
            assembled = assemble(
                model, states, encoded, equations, reports or {},
                cfg['vars'], t=t, ground_truth_jacobian=gt,
            )
            verdicts = []
            for i, target in enumerate(cfg['vars']):
                for j, source in enumerate(cfg['vars']):
                    lab = f'{target}<-{source}'
                    verd = assembled['verdicts'][(i, j)]['verdict']
                    verdicts.append(f'{lab}={verd}')
            n_direct = sum(
                1 for v in assembled['verdicts'].values()
                if v['verdict'] in DIRECT_VERDICTS
            )
            print('  ' + ';'.join(verdicts))
            rows.append(dict(
                system=name, kan_seed=seed, method='heun',
                n_direct=n_direct, verdicts=';'.join(verdicts),
            ))
    dest = out_dir / 'kan_seed_heun.csv'
    with dest.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'\nWrote {dest}')


if __name__ == '__main__':
    main()
