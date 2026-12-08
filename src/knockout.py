"""Counterfactual term-knockout on the fitted symbolic model (Phase 2 stretch).

This is not an intervention on the true system. Integrate the selected
equations with x_j zeroed in f_i and compare the x_i trajectory of the
fitted model.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

import config

# One Lyapunov time on the Paper 1 attractor windows
# (Lorenz T=10 ≈ 9 t_L; Rössler T=100 ≈ 7 t_L — changelog).
LYAPUNOV_TIME = {'lorenz': 1.1, 'rossler': 14.3}


def knockout_grid(t, horizon='full', t_lyap=None):
    """Return the time samples used for the counterfactual integration."""
    t = np.asarray(t, dtype=float)
    if horizon == 'full' or t_lyap is None:
        return t
    return t[t <= float(t[0]) + float(t_lyap)]


def test_term_influence(equations, variable_names, i, j, t, initial_conditions,
                        rel_diff_thresh=0.5, osc_sign_changes=4, norm='std',
                        clip_min=None):
    """Knock out x_j in equation i; classify the term as necessary / dispensable.

    Effect size is mean |Δx_i| / std(x_i) on the integration window (not
    mean |x_i|, which blows up when the state is near zero).
    """
    x_symbols = [sp.Symbol(f'x{k}') for k in range(len(variable_names))]
    eq_list = [equations[name] for name in variable_names]
    try:
        f_orig = sp.lambdify(x_symbols, eq_list, 'numpy')
        modified_eq = equations[variable_names[i]].subs(x_symbols[j], 0)
        eq_list_mod = list(eq_list)
        eq_list_mod[i] = modified_eq
        f_mod = sp.lambdify(x_symbols, eq_list_mod, 'numpy')
    except Exception as e:
        return 'inconclusive', f'lambdify failed: {e}', None

    short_t = np.asarray(t, dtype=float)
    if len(short_t) < 5:
        return 'inconclusive', 'trajectory too short', None
    t_span = (float(short_t[0]), float(short_t[-1]))
    y0 = np.asarray(initial_conditions, dtype=float)
    dt = float(np.median(np.diff(short_t))) if len(short_t) > 1 else 0.1
    max_step = max(5.0 * dt, dt)

    def _rhs(fun):
        def f(tt, y):
            if clip_min is not None:
                y = np.maximum(np.asarray(y, dtype=float), clip_min)
            out = fun(*y)
            return np.asarray(out, dtype=float).reshape(-1)
        return f

    sol_orig = solve_ivp(_rhs(f_orig), t_span, y0, t_eval=short_t,
                         method='RK45', max_step=max_step, rtol=1e-6, atol=1e-6)
    sol_mod = solve_ivp(_rhs(f_mod), t_span, y0, t_eval=short_t,
                         method='RK45', max_step=max_step, rtol=1e-6, atol=1e-6)

    if not sol_orig.success or not sol_mod.success:
        which = []
        if not sol_orig.success:
            which.append(f'orig:{sol_orig.message}')
        if not sol_mod.success:
            which.append(f'mod:{sol_mod.message}')
        return 'inconclusive', 'integration did not converge (' + '; '.join(which) + ')', None

    orig_traj = sol_orig.y[i]
    mod_traj = sol_mod.y[i]
    orig_sc = int(np.sum(np.diff(np.sign(np.diff(orig_traj))) != 0))
    mod_sc = int(np.sum(np.diff(np.sign(np.diff(mod_traj))) != 0))
    if norm == 'std':
        denom = float(np.std(orig_traj)) + 1e-10
    else:
        denom = float(np.mean(np.abs(orig_traj))) + 1e-10
    rel_diff = float(np.mean(np.abs(orig_traj - mod_traj)) / denom)

    if (orig_sc > osc_sign_changes) != (mod_sc > osc_sign_changes):
        return ('necessary',
                f'removing x{j} changes oscillation mode ({orig_sc}→{mod_sc} sign changes)',
                rel_diff)
    if rel_diff > rel_diff_thresh:
        return ('necessary',
                f'removing x{j} causes {rel_diff:.0%} trajectory change (norm={norm})',
                rel_diff)
    return ('dispensable',
            f'removing x{j} has minimal effect ({rel_diff:.1%} change, norm={norm})',
            rel_diff)


def run_knockouts(equations, variable_names, t, states, verdicts,
                  only=('DIRECT', 'DIRECT_WEAK', 'UNRESOLVED'),
                  horizon='full', t_lyap=None, rel_diff_thresh=0.5,
                  norm='std', clip_min=None):
    """Attach knockout label, reason, and effect size. Mutates verdicts."""
    y0 = np.asarray(states[0], dtype=float)
    t_use = knockout_grid(t, horizon=horizon, t_lyap=t_lyap)
    for (i, j), v in verdicts.items():
        if v['verdict'] not in only:
            continue
        # Skip absent-hypothesis couplings with no equation term
        if v.get('hypothesis') == 'absent' and v['verdict'] != 'UNRESOLVED':
            continue
        name_i = variable_names[i]
        xj = sp.Symbol(f'x{j}')
        if xj not in equations[name_i].free_symbols and v['verdict'] != 'UNRESOLVED':
            continue
        if xj not in equations[name_i].free_symbols:
            v['knockout'] = 'inconclusive'
            v['knockout_reason'] = 'term absent from equation'
            v['knockout_effect'] = None
            continue
        label, reason, effect = test_term_influence(
            equations, variable_names, i, j, t_use, y0,
            rel_diff_thresh=rel_diff_thresh, norm=norm, clip_min=clip_min)
        v['knockout'] = label
        v['knockout_reason'] = reason
        v['knockout_effect'] = effect
        v['knockout_horizon'] = horizon
        v['knockout_n'] = int(len(t_use))
    return verdicts
