"""
Logic-guided equation selection from PySR Pareto fronts.

Two presets, matching the thesis runs:

  'benchmark'  structural checks only (has_self, zero_stable, non_negative);
               one Pareto front per variable;
               sort by (n_fail, -score / complexity)
  'world3'     structural + behavioral checks (logic.check_equation_behavior);
               Pareto fronts from several PySR seeds pooled per variable;
               sort by (n_fail, complexity, loss)

Candidates above max_complexity are discarded before sorting. A check that
returns None (undecidable) does not count as a failure.

Needs only sympy and objects exposing PySR's `equations_` / `sympy(index)`,
so it never imports PySR or torch itself.
"""
import sympy as sp

from logic import check_equation_behavior
import config

PRESETS = {
    'benchmark': dict(behavioral=False,
                      sort_key=lambda c: (c['n_fail'], -c['score'] / max(c['complexity'], 1))),
    'world3':    dict(behavioral=True,
                      sort_key=lambda c: (c['n_fail'], c['complexity'], c['loss'])),
}


def check_self_dependence(expr, var_idx, n_vars):
    """Does variable x_i appear in its own equation?"""
    return sp.Symbol(f'x{var_idx}') in expr.free_symbols


def check_zero_stability(expr, var_idx, n_vars):
    """Does f_i = 0 when x_i = 0? (fixed point condition for stocks)"""
    x_symbols = [sp.Symbol(f'x{i}') for i in range(n_vars)]
    test_expr = expr.subs(x_symbols[var_idx], 0)
    if test_expr == 0:
        return True
    if test_expr.is_number and test_expr != 0:
        return False
    return None


def check_non_negativity(expr, var_idx, n_vars):
    """Can the equation drive x_i negative? (checks f_i at x_i=0, others=1)"""
    x_symbols = [sp.Symbol(f'x{i}') for i in range(n_vars)]
    test_expr = expr.subs(x_symbols[var_idx], 0)
    for i, x in enumerate(x_symbols):
        if i != var_idx:
            test_expr = test_expr.subs(x, 1.0)
    try:
        if float(test_expr) < 0:
            return False
    except Exception:
        pass
    return True


def select_equation(fronts, name, var_idx, variable_names, preset,
                    states=None, t=None, data_props=None,
                    max_complexity=config.MAX_COMPLEXITY,
                    skip_checks=()):
    """
    fronts : one PySR model, or {seed: PySR model} to pool several seeds
             (seeds are visited in sorted order, which fixes tie-breaking)
    preset : 'benchmark' or 'world3' (the latter needs states, t, data_props)
    Returns (expr, report); report['origin'] = {'seed', 'idx'} of the pick.
    """
    cfg = PRESETS[preset]
    if not isinstance(fronts, dict):
        fronts = {None: fronts}
    n_vars = len(variable_names)

    candidates = []
    for seed in sorted(fronts, key=lambda s: (s is None, s)):
        model = fronts[seed]
        df = model.equations_
        for idx in range(len(df)):
            c = int(df.iloc[idx]['complexity'])
            if c > max_complexity:
                continue
            expr = model.sympy(index=idx)
            checks = {
                'has_self':     check_self_dependence(expr, var_idx, n_vars),
                'zero_stable':  check_zero_stability(expr, var_idx, n_vars),
                'non_negative': check_non_negativity(expr, var_idx, n_vars),
            }
            if cfg['behavioral']:
                checks.update(check_equation_behavior(
                    expr, var_idx, name, variable_names, states, t, data_props))
            for k in skip_checks:
                checks.pop(k, None)
            n_fail = sum(1 for v in checks.values() if v is False)
            candidates.append({
                'seed': seed, 'idx': idx, 'expr': expr, 'complexity': c,
                'loss': float(df.iloc[idx]['loss']),
                'score': float(df.iloc[idx].get('score', 0)),
                'checks': checks, 'n_fail': n_fail,
            })
    if not candidates:
        raise ValueError(f"{name}: no candidate equation with complexity <= {max_complexity}")

    candidates.sort(key=cfg['sort_key'])
    pick = candidates[0]
    report = {k: pick[k] for k in ('complexity', 'loss', 'score', 'n_fail', 'checks')}
    report.update(
        method=f'logic_guided:{preset}',
        quality='strong' if pick['n_fail'] == 0 else 'weak',
        n_candidates=len(candidates),
        n_strong_options=sum(1 for cc in candidates if cc['n_fail'] == 0),
        origin={'seed': pick['seed'], 'idx': pick['idx']},
    )
    return pick['expr'], report
