#!/usr/bin/env python3
"""Reselect cached PySR fronts with the self-dependence prior off.

Needs PySR pickles from scripts/run_pipeline.py --fit-pysr (juliacall cannot
share a process with torch). Compare to data/paper1_segment_euler/prior_off_*.

Usage:
    python scripts/run_pipeline.py --systems lorenz rossler --fit-pysr
    python scripts/run_prior_off.py --systems lorenz rossler
"""
import argparse
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

import config  # noqa: E402
from selection import select_equation  # noqa: E402
from systems import pickle_path, systems  # noqa: E402


def pysr_cache(out_dir, name, var, seed):
    return Path(out_dir) / f'pysr_{name}_seed{seed}_{var}.pkl'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--systems', nargs='+', default=['lorenz', 'rossler'])
    parser.add_argument('--pysr-dir', default=str(ROOT / 'runs'))
    parser.add_argument('--pysr-seed', type=int, default=config.BENCHMARK_PYSR_SEED)
    args = parser.parse_args()
    for name in args.systems:
        cfg = systems()[name]
        print(f'\n{name.upper()}  skip_checks=(has_self,)')
        with pickle_path(name, 0).open('rb') as handle:
            frozen = pickle.load(handle)
        print('  frozen (prior on):')
        for var in cfg['vars']:
            print(f'    {var}: {frozen["equations"][var]}')
        fronts = {}
        for i, var in enumerate(cfg['vars']):
            path = pysr_cache(args.pysr_dir, name, var, args.pysr_seed)
            if not path.exists():
                raise FileNotFoundError(
                    f'{path}\nFit first: python scripts/run_pipeline.py '
                    f'--systems {name} --fit-pysr'
                )
            with path.open('rb') as handle:
                fronts[var] = pickle.load(handle)
        print('  reselected (prior off):')
        for i, var in enumerate(cfg['vars']):
            expr, report = select_equation(
                fronts[var], var, i, cfg['vars'], 'benchmark',
                skip_checks=('has_self',),
            )
            print(f'    {var}: {expr}  [c={report["complexity"]} fail={report["n_fail"]}]')


if __name__ == '__main__':
    main()
