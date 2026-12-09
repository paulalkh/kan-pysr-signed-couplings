#!/usr/bin/env python3
"""Print frozen pipeline output for one paper system. No retraining.

Usage (from repo root):
    python scripts/inspect_system.py lv
    python scripts/inspect_system.py goodwin --seed 2
    python scripts/inspect_system.py lorenz96
"""
import argparse
import csv
import pickle
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from arbiter import upgrade_labels  # noqa: E402
from assemble import print_report  # noqa: E402
from systems import DATA_L96, pickle_path, systems  # noqa: E402


def load_frozen(name, seed):
    path = pickle_path(name, seed)
    if not path.exists():
        raise FileNotFoundError(path)
    with path.open('rb') as handle:
        result = pickle.load(handle)
    result = upgrade_labels(result)
    result['equations'] = {
        key: (sp.sympify(val) if isinstance(val, str) else val)
        for key, val in result['equations'].items()
    }
    return result, path


def inspect_five(name, seed):
    cfg = systems()[name]
    result, path = load_frozen(name, seed)
    print(f'frozen pickle: {path}')
    print(f'protocol: {result.get("protocol", "paper1-segment-euler")}')
    print_report(result, cfg['vars'], title=f'{name.upper()}  KAN seed {seed}')


def inspect_l96():
    results = DATA_L96 / 'results.md'
    edges = DATA_L96 / 'edges_long.csv'
    print(f'Lorenz-96 held-out tables: {DATA_L96}')
    if results.exists():
        print(results.read_text())
    if edges.exists():
        with edges.open() as handle:
            rows = list(csv.DictReader(handle))
        print(f'edges_long.csv rows: {len(rows)}')
        rules = sorted({row.get('rule', '') for row in rows})
        print('rules:', ', '.join(rules))


def main():
    names = list(systems()) + ['lorenz96']
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('system', choices=names)
    parser.add_argument('--seed', type=int, default=0, help='KAN seed 0-4')
    args = parser.parse_args()
    if args.system == 'lorenz96':
        inspect_l96()
        return
    inspect_five(args.system, args.seed)


if __name__ == '__main__':
    main()
