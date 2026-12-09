#!/usr/bin/env python3
"""KAN / PySR / arbiter counts on the five frozen KAN seeds. No training.

Usage:
    python scripts/run_three_way.py
"""
import argparse
import pickle
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from assemble import DIRECT_VERDICTS  # noqa: E402
from gt_structural import structural_active  # noqa: E402
from systems import pickle_path, systems  # noqa: E402


def pysr_has(eq, j):
    expr = eq if not isinstance(eq, str) else sp.sympify(eq)
    return sp.Symbol(f'x{j}') in expr.free_symbols


def load_pkl(name, seed):
    with pickle_path(name, seed).open('rb') as handle:
        result = pickle.load(handle)
    result['equations'] = {
        key: (sp.sympify(val) if isinstance(val, str) else val)
        for key, val in result['equations'].items()
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', default=str(ROOT / 'runs' / 'three_way.txt'))
    args = parser.parse_args()
    lines = [
        '======== KAN-only / PySR-only / arbiter vs structural, 25 models ========',
        'present_kan = global sign != absent; pysr = x_j in selected f_i',
        f"{'system':<8} {'coupling':<12} {'true':>4} "
        f"{'kan5':>4} {'pysr5':>5} {'arb5':>4}  "
        f"{'kanFP':>5} {'pysrFP':>6} {'arbFP':>5}",
    ]
    for name, cfg in systems().items():
        var_names = cfg['vars']
        _, states = cfg['gen']()
        active = structural_active(cfg['gt'](states))
        for i, target in enumerate(var_names):
            for j, source in enumerate(var_names):
                n_kan = n_pysr = n_arb = 0
                for seed in range(5):
                    result = load_pkl(name, seed)
                    verdict = result['verdicts'][(i, j)]
                    if verdict.get('kan_sign') != 'absent':
                        n_kan += 1
                    if pysr_has(result['equations'][target], j):
                        n_pysr += 1
                    if verdict['verdict'] in DIRECT_VERDICTS:
                        n_arb += 1
                true = bool(active[i, j])
                if n_kan or n_pysr or n_arb or true:
                    lines.append(
                        f"{name:<8} {target+'←'+source:<12} {int(true):4d} "
                        f"{n_kan:4d} {n_pysr:5d} {n_arb:4d}  "
                        f"{(0 if true else n_kan):5d} "
                        f"{(0 if true else n_pysr):6d} "
                        f"{(0 if true else n_arb):5d}"
                    )
    text = '\n'.join(lines) + '\n'
    dest = Path(args.out)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(text)
    print(text)
    print(f'Wrote {dest}')


if __name__ == '__main__':
    main()
