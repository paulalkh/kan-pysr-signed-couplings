#!/usr/bin/env python3
"""Refit the frozen protocol on a paper system.

KAN-ODE and PySR cannot share one process. PySR is fitted in a subprocess
and cached. Chaos / Lorenz-96 use Euler segments of length 20, stride 2.

Usage (from repo root; hours per system at 5000 epochs):
    python scripts/run_pipeline.py --systems lv --train-kan --fit-pysr
    python scripts/run_pipeline.py --systems lorenz --train-kan
    python scripts/run_pipeline.py --systems lorenz96 --train-kan

Outputs go to ./runs/ (the deposited pickles are not overwritten).
"""
import argparse
import pickle
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

import config  # noqa: E402
from systems import lorenz96, systems  # noqa: E402


def all_systems():
    cfg = dict(systems())
    cfg['lorenz96'] = lorenz96()
    return cfg


def pysr_cache(out_dir, name, var, seed):
    return Path(out_dir) / f'pysr_{name}_seed{seed}_{var}.pkl'


def fit_pysr_one(name, cfg, out_dir, seed):
    from symbolic_regr import fit_pysr
    t, states = cfg['gen']()
    models = fit_pysr(t, states, cfg['vars'], 'benchmark', seed=seed)
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    for var, model in models.items():
        path = pysr_cache(out_dir, name, var, seed)
        with path.open('wb') as handle:
            pickle.dump(model, handle)
        print(f'  saved {path}')


def train_kan(name, cfg, t, states, out_dir, method):
    import torch
    from encoder import Encoder
    from kan_ode import KANODE, train_kan_ode, train_kan_ode_segments

    t_enc, encoded = Encoder().fit_transform(t, states)
    torch.manual_seed(config.KAN_SEED)
    model = KANODE(n_vars=states.shape[1], hidden=cfg['hidden'])
    if cfg.get('segment'):
        train_kan_ode_segments(
            model, t, encoded,
            seg_len=cfg.get('seg_len', config.SEGMENT_LEN),
            stride=cfg.get('stride', config.SEGMENT_STRIDE),
            n_epochs=config.TRAIN_EPOCHS, lr=config.TRAIN_LR, method=method,
        )
    else:
        x0 = torch.tensor(encoded[0], dtype=torch.float32).unsqueeze(0)
        t_t = torch.tensor(t_enc, dtype=torch.float32)
        train_kan_ode(
            model, x0, t_t, encoded,
            n_epochs=config.TRAIN_EPOCHS, lr=config.TRAIN_LR, method=method,
        )
    path = Path(out_dir) / f'{name}_kan.pt'
    torch.save(model.state_dict(), path)
    print(f'  saved {path}')
    return path


def main():
    names = list(all_systems())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--systems', nargs='+', default=['lv'], choices=names)
    parser.add_argument('--out-dir', default=str(ROOT / 'runs'))
    parser.add_argument('--pysr-seed', type=int, default=config.BENCHMARK_PYSR_SEED)
    parser.add_argument('--method', default='euler', help='KAN integrator (paper freeze: euler)')
    parser.add_argument('--train-kan', action='store_true')
    parser.add_argument('--fit-pysr', action='store_true',
                        help='only fit and cache PySR, then exit')
    parser.add_argument('--internal-fit-pysr', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cfgs = all_systems()

    if args.internal_fit_pysr or args.fit_pysr:
        for name in args.systems:
            fit_pysr_one(name, cfgs[name], out_dir, args.pysr_seed)
        if args.fit_pysr and not args.internal_fit_pysr:
            return
        if args.internal_fit_pysr:
            return

    from pipeline import run_pipeline

    for name in args.systems:
        cfg = cfgs[name]
        print(f'\n{"=" * 70}\n{name.upper()}\n{"=" * 70}')
        t, states = cfg['gen']()
        paths = {var: pysr_cache(out_dir, name, var, args.pysr_seed) for var in cfg['vars']}
        if not all(p.exists() for p in paths.values()):
            print('  fitting PySR in a subprocess...')
            subprocess.run(
                [sys.executable, str(Path(__file__).resolve()),
                 '--internal-fit-pysr', '--systems', name,
                 '--out-dir', str(out_dir), '--pysr-seed', str(args.pysr_seed)],
                check=True,
            )
        kan_path = out_dir / f'{name}_kan.pt'
        if args.train_kan or not kan_path.exists():
            print(f'  training KAN ({args.method}, hidden={cfg["hidden"]})...')
            kan_path = train_kan(name, cfg, t, states, out_dir, args.method)
        gt = cfg['gt'](states)
        result = run_pipeline(
            t, states, cfg['vars'], n_vars=len(cfg['vars']),
            pretrained_model_path=str(kan_path),
            pretrained_pysr_paths={var: str(path) for var, path in paths.items()},
            hidden=cfg['hidden'],
            ground_truth_jacobian=gt,
        )
        save = {key: val for key, val in result.items()
                if key not in ('kan_model', 'pysr_models', 'encoder')}
        dest = out_dir / f'{name}_pipeline_result.pkl'
        with dest.open('wb') as handle:
            pickle.dump(save, handle)
        print(f'  saved {dest}')


if __name__ == '__main__':
    main()
