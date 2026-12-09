"""
SINDy baseline on all benchmark systems (Phase 3; Paper 1 comparison table).

Same trajectories as the pipeline (same generators, n_points, dt). Polynomial
library + STLSQ (pysindy defaults: central finite differences). Two settings:
  * fixed   : degree 2, threshold 0.1, normalize_columns   (the canonical SINDy setting)
  * aic     : degree ∈ {2,3} × threshold ∈ {0.01,0.02,0.05,0.1,0.2,0.5}, pick by
              AIC on the FD derivatives (Mangan et al. 2017 style) — no truth used.

Reports per system: recovered equations, skeleton TP/FP/FN vs structural truth
(any analytically non-zero Jacobian entry), equation accuracy (1 − nRMSE of the
RHS along the trajectory, same metric as equation_accuracy.py), and the
equation-Jacobian sign presence under the pipeline's own GT rule.

Usage (sysdyn env, from SourceCode/tests):
    python run_sindy_baseline.py                      # all five systems
    python run_sindy_baseline.py --systems goodwin --noise 0.01
"""
import argparse
import csv
import sys
import warnings
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from equation_accuracy import BENCHMARK_TRUE_RHS, nrmse  # noqa: E402
from systems import systems  # noqa: E402

warnings.filterwarnings('ignore')

SYSTEMS = systems()

# Pipeline numbers for side-by-side (frozen baselines + Phase 3 chaos runs).
PIPELINE_EQACC = {'lv': 0.925, 'sir': 0.996, 'goodwin': 0.891,
                  'lorenz': 0.989, 'rossler': 0.907}
# (TP, FP, FN) vs structural truth. EQ = free symbols of the selected PySR
# equations (the like-for-like comparator for a SINDy skeleton); VERDICT =
# arbiter DIRECT/DIRECT_WEAK only (FADES/UNRESOLVED/ABSENT count as misses).
PIPELINE_EQ_SKELETON = {
    'lv': (4, 0, 0), 'sir': (5, 0, 0), 'goodwin': (6, 0, 0),
    'lorenz': (8, 0, 0), 'rossler': (6, 1, 0),
}
PIPELINE_VERDICT_SKELETON = {
    'lv': (4, 0, 0), 'sir': (5, 0, 0), 'goodwin': (4, 0, 2),
    'lorenz': (7, 0, 1), 'rossler': (5, 0, 1),
}

THRESHOLDS = (0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
DEGREES = (2, 3)


def structural_truth(gt_jac):
    return np.max(np.abs(gt_jac), axis=0) > 1e-12


def sindy_to_sympy(model, n_vars):
    """Convert a fitted pysindy model to {i: sympy expr in x0..x_{n-1}}."""
    names = model.get_feature_names()
    coefs = model.coefficients()
    xs = sp.symbols(f'x0:{n_vars}')
    exprs = {}
    for i in range(n_vars):
        e = sp.Integer(0)
        for c, fname in zip(coefs[i], names):
            if abs(c) < 1e-14:
                continue
            term = sp.Integer(1)
            if fname != '1':
                for f in fname.split(' '):
                    if '^' in f:
                        base, p = f.split('^')
                        term *= xs[int(base[1:])] ** int(p)
                    else:
                        term *= xs[int(f[1:])]
            e += sp.Float(c) * term
        exprs[i] = sp.nsimplify(e, rational=False) if e != 0 else e
    return exprs


def skeleton_from_sympy(exprs, n_vars):
    xs = sp.symbols(f'x0:{n_vars}')
    A = np.zeros((n_vars, n_vars), dtype=bool)
    for i in range(n_vars):
        fs = exprs[i].free_symbols
        for j in range(n_vars):
            A[i, j] = xs[j] in fs
    return A


def fit_one(X, dt, degree, threshold, var_names):
    import pysindy as ps
    # pysindy 2.x: feature_names is not a SINDy.__init__ kwarg; library
    # defaults to x0,x1,... which matches our sympy conversion.
    del var_names  # unused; kept in signature for call-site clarity
    model = ps.SINDy(
        feature_library=ps.PolynomialLibrary(degree=degree),
        optimizer=ps.STLSQ(threshold=threshold, alpha=0.05, normalize_columns=True),
    )
    model.fit(X, t=dt)
    return model


def aic_of(model, X, dt):
    """AIC on the FD derivative residuals with k = #nonzero coefficients."""
    dX = model.differentiation_method(X, t=dt)
    pred = model.predict(X)
    n = dX.size
    rss = float(np.sum((pred - dX) ** 2))
    k = int(np.sum(np.abs(model.coefficients()) > 1e-14))
    return n * np.log(max(rss, 1e-300) / n) + 2 * k


def evaluate(model, states, true_rhs, var_names, gt_jac):
    n = len(var_names)
    exprs = sindy_to_sympy(model, n)
    A = skeleton_from_sympy(exprs, n)
    truth = structural_truth(gt_jac)
    tp = int(np.sum(A & truth)); fp = int(np.sum(A & ~truth)); fn = int(np.sum(~A & truth))
    pred = model.predict(states)
    true_mat = true_rhs(states)
    per = [nrmse(pred[:, i], true_mat[:, i]) for i in range(n)]
    acc = [max(0.0, 1 - v) for v in per]
    return dict(exprs=exprs, A=A, truth=truth, tp=tp, fp=fp, fn=fn,
                nrmse=per, acc=acc, mean_acc=float(np.mean(acc)))


def fmt_eq(expr):
    return str(sp.N(expr, 4))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--systems', nargs='+', default=list(SYSTEMS), choices=list(SYSTEMS))
    ap.add_argument('--noise', type=float, default=0.0,
                    help="relative Gaussian noise (fraction of per-variable std)")
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--out', default=str(ROOT / 'runs' / 'sindy_baseline.csv'))
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    rows = []
    for name in args.systems:
        cfg = SYSTEMS[name]
        t, states = cfg['gen']()
        if args.noise > 0:
            states = states + args.noise * states.std(0) * rng.standard_normal(states.shape)
        dt = float(t[1] - t[0])
        gt = cfg['gt'](states if args.noise == 0 else cfg['gen']()[1])
        vn = cfg['vars']
        n = len(vn)
        print(f"\n{'=' * 72}\n{name.upper()}  (N={len(t)}, dt={dt:.4g}, noise={args.noise})\n{'=' * 72}")

        results = {}
        # fixed canonical setting
        m = fit_one(states, dt, 2, 0.1, vn)
        results['fixed'] = (m, 2, 0.1, evaluate(m, states, BENCHMARK_TRUE_RHS[name], vn, gt))
        # AIC-selected over a small grid (no truth used)
        best = None
        for d in DEGREES:
            for th in THRESHOLDS:
                try:
                    mm = fit_one(states, dt, d, th, vn)
                    a = aic_of(mm, states, dt)
                except Exception as e:  # singular fits etc.
                    continue
                if best is None or a < best[0]:
                    best = (a, mm, d, th)
        _, mm, d, th = best
        results['aic'] = (mm, d, th, evaluate(mm, states, BENCHMARK_TRUE_RHS[name], vn, gt))

        for tag, (model, d, th, ev) in results.items():
            print(f"\n[{tag}] degree={d} threshold={th}")
            for i, v in enumerate(vn):
                print(f"   d{v}/dt = {fmt_eq(ev['exprs'][i])}   (acc={ev['acc'][i]:.1%})")
            wrong = [f"{vn[i]}←{vn[j]}" for i in range(n) for j in range(n)
                     if ev['A'][i, j] != ev['truth'][i, j]]
            print(f"   skeleton: TP={ev['tp']} FP={ev['fp']} FN={ev['fn']}  "
                  f"P={ev['tp'] / max(ev['tp'] + ev['fp'], 1):.2f} "
                  f"R={ev['tp'] / max(ev['tp'] + ev['fn'], 1):.2f}"
                  + (f"   errors: {', '.join(wrong)}" if wrong else ""))
            print(f"   eq. accuracy mean={ev['mean_acc']:.1%}   "
                  f"(pipeline: {PIPELINE_EQACC[name]:.1%}; pipeline skeleton "
                  f"EQ={PIPELINE_EQ_SKELETON[name]} VERDICT={PIPELINE_VERDICT_SKELETON[name]})")
            rows.append(dict(system=name, setting=tag, degree=d, threshold=th,
                             noise=args.noise, tp=ev['tp'], fp=ev['fp'], fn=ev['fn'],
                             mean_acc=round(ev['mean_acc'], 4),
                             **{f"acc_{v}": round(a, 4) for v, a in zip(vn, ev['acc'])},
                             pipeline_acc=PIPELINE_EQACC[name],
                             equations=' | '.join(f"d{v}={fmt_eq(ev['exprs'][i])}"
                                                  for i, v in enumerate(vn))))

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k.startswith('acc_'), k))
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"\nsaved {out}")

    print(f"\n{'system':<9s}{'setting':<7s}{'deg':>4s}{'thr':>6s}{'TP':>4s}{'FP':>4s}{'FN':>4s}"
          f"{'SINDy acc':>11s}{'pipeline':>10s}")
    for r in rows:
        print(f"{r['system']:<9s}{r['setting']:<7s}{r['degree']:>4d}{r['threshold']:>6.2f}"
              f"{r['tp']:>4d}{r['fp']:>4d}{r['fn']:>4d}{r['mean_acc']:>11.1%}"
              f"{r['pipeline_acc']:>10.1%}")


if __name__ == '__main__':
    main()
