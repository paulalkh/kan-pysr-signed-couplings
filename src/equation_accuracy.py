"""Normalised RMSE between recovered and true right-hand sides along a trajectory.

Scores compare numerical RHS values, not expression trees.

  nRMSE_i = RMSE(f̂_i(x(t)), f_i(x(t))) / (std(f_i(x(t))) + ε)

Per-variable scores and a mean over variables. Equation accuracy is
max(0, 1 − nRMSE).
"""
import numpy as np
import sympy as sp


def eval_sympy_rhs(expr, states, var_names):
    """Evaluate a sympy expression f(x0,...,x_{n-1}) on trajectory states (T,n)."""
    symbols = [sp.Symbol(f'x{i}') for i in range(len(var_names))]
    # Equations in this codebase use x0,x1,... symbols (see sd_diagram / jacobian).
    fn = sp.lambdify(symbols, expr, modules='numpy')
    cols = [states[:, i] for i in range(states.shape[1])]
    out = np.asarray(fn(*cols), dtype=float)
    if out.ndim == 0:
        out = np.full(len(states), float(out))
    return out


def nrmse(y_hat, y_true, eps=1e-12, min_scale=None):
    """Normalised RMSE: RMSE / (std(y_true) + eps).

    If std(y_true) is near zero, fall back to max(|y_true|, min_scale).
    """
    y_hat = np.asarray(y_hat, dtype=float).ravel()
    y_true = np.asarray(y_true, dtype=float).ravel()
    n = min(len(y_hat), len(y_true))
    y_hat, y_true = y_hat[:n], y_true[:n]
    rmse = float(np.sqrt(np.mean((y_hat - y_true) ** 2)))
    scale = float(np.std(y_true))
    if min_scale is None:
        min_scale = max(float(np.max(np.abs(y_true))), eps) * 1e-3
    if scale < min_scale:
        scale = max(float(np.mean(np.abs(y_true))), min_scale)
    return rmse / (scale + eps)


def equation_accuracy(equations, true_rhs, states, var_names, eps=1e-12):
    """
    Parameters
    ----------
    equations : dict name -> sympy expr (recovered)
    true_rhs  : dict name -> array (T,) or callable(states)->(T,n) or (T,n) array
    states    : (T, n) trajectory in the same units as the equations
    var_names : list of variable names matching equation keys / columns

    Returns
    -------
    dict with per-variable nrmse / accuracy, plus mean_nrmse / mean_accuracy.
    accuracy_i = max(0, 1 - nrmse_i)  — convenient for a Table "Eq. Acc. %" column.
    """
    if callable(true_rhs):
        true_mat = np.asarray(true_rhs(states), dtype=float)
        if true_mat.ndim == 1:
            true_mat = true_mat.reshape(-1, 1)
        true_dict = {name: true_mat[:, i] for i, name in enumerate(var_names)}
    elif isinstance(true_rhs, np.ndarray):
        true_dict = {name: true_rhs[:, i] for i, name in enumerate(var_names)}
    else:
        true_dict = true_rhs

    per = {}
    for i, name in enumerate(var_names):
        y_hat = eval_sympy_rhs(equations[name], states, var_names)
        y_true = np.asarray(true_dict[name], dtype=float).ravel()
        score = nrmse(y_hat, y_true, eps=eps)
        per[name] = {
            'nrmse': score,
            'accuracy': max(0.0, 1.0 - score),
        }
    mean_nrmse = float(np.mean([per[n]['nrmse'] for n in var_names]))
    mean_acc = float(np.mean([per[n]['accuracy'] for n in var_names]))
    return {
        'per_variable': per,
        'mean_nrmse': mean_nrmse,
        'mean_accuracy': mean_acc,
    }


# ── Analytic true RHS for the three paper benchmarks ──────────────────

def lv_true_rhs(states, alpha=1.5, beta=1.0, delta=1.0, gamma=3.0):
    x, y = states[:, 0], states[:, 1]
    return np.column_stack([
        alpha * x - beta * x * y,
        delta * x * y - gamma * y,
    ])


def sir_true_rhs(states, beta=0.4, gamma=0.1, N=1000):
    S, I, R = states[:, 0], states[:, 1], states[:, 2]
    return np.column_stack([
        -beta * S * I / N,
        beta * S * I / N - gamma * I,
        gamma * I,
    ])


def goodwin_hill_true_rhs(states, a=1.0, b=0.1, c=0.5, d=0.1,
                          e=0.5, f=0.1, K=1.0, n=10):
    M, P, R = states[:, 0], states[:, 1], states[:, 2]
    return np.column_stack([
        a / (K ** n + R ** n) - b * M,
        c * M - d * P,
        e * P - f * R,
    ])


def lorenz_true_rhs(states, sigma=10.0, rho=28.0, beta=8.0 / 3.0):
    x, y, z = states[:, 0], states[:, 1], states[:, 2]
    return np.column_stack([sigma * (y - x), x * (rho - z) - y, x * y - beta * z])


def rossler_true_rhs(states, a=0.2, b=0.2, c=5.7):
    x, y, z = states[:, 0], states[:, 1], states[:, 2]
    return np.column_stack([-y - z, x + a * y, b + z * (x - c)])


def lorenz96_true_rhs(states, forcing=8.0):
    states = np.asarray(states)
    n_vars = states.shape[1]
    out = np.empty_like(states, dtype=float)
    for i in range(n_vars):
        out[:, i] = (
            (states[:, (i + 1) % n_vars] - states[:, (i - 2) % n_vars])
            * states[:, (i - 1) % n_vars]
            - states[:, i] + forcing
        )
    return out


BENCHMARK_TRUE_RHS = {
    'lv': lv_true_rhs,
    'sir': sir_true_rhs,
    'goodwin': goodwin_hill_true_rhs,
    'lorenz': lorenz_true_rhs,
    'rossler': rossler_true_rhs,
    'lorenz96': lorenz96_true_rhs,
}
