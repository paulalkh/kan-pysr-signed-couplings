"""Jacobian computation.

  - compute_kan_jacobian: KAN Jacobian and per-entry sign summary
  - compute_equation_jacobian_numerical: symbolic Jacobian from selected
    equations, evaluated along the trajectory
  - compute_metrics: sign-agreement metrics between two Jacobian tensors
"""

import numpy as np
import sympy as sp
import torch
import matplotlib.pyplot as plt

import config


# ── Sign classification ──────────────────────────────────────
from phase_transitions import compute_sign_fractions, classify_sign  # noqa: E402


# ── KAN Jacobian ─────────────────────────────────────────────

def compute_kan_jacobian(kan_model, states_enc, n_samples=50):
    """
    Compute the KAN Jacobian at sampled trajectory points and classify each entry's sign.

    Global signs use compute_sign_fractions + classify_sign (same helpers as
    the per-phase path).

    Returns:
        raw_jacobians_3d: shape (n_samples, n_vars, n_vars)
        sign_summary:     {(i, j): {'sign': str, 'pos_frac': float,
                                    'neg_frac': float, 'mean_abs': float}}
    """
    from torch.autograd.functional import jacobian as torch_jacobian

    step = max(1, len(states_enc) // n_samples)
    sample_indices = np.arange(0, len(states_enc), step)
    sampled_states = states_enc[sample_indices]
    n_vars = states_enc.shape[1]

    raw_jacobians_3d = []
    for state_norm in sampled_states:
        state_tensor = torch.tensor(state_norm, dtype=torch.float32, requires_grad=True)

        def kan_forward(x):
            return kan_model.forward(0, x.unsqueeze(0)).squeeze(0)

        jac = torch_jacobian(kan_forward, state_tensor).detach().numpy()
        raw_jacobians_3d.append(jac)

    raw_jacobians_3d = np.array(raw_jacobians_3d)

    sign_summary = {}
    for i in range(n_vars):
        for j in range(n_vars):
            vals = raw_jacobians_3d[:, i, j]
            pos_frac, neg_frac, zero_frac = compute_sign_fractions(
                vals, rel_thresh=config.SIGN_DEAD_ZONE)
            sign_summary[(i, j)] = {
                'sign':      classify_sign(pos_frac, neg_frac, zero_frac),
                'pos_frac':  pos_frac,
                'neg_frac':  neg_frac,
                'zero_frac': zero_frac,
                'mean_abs':  float(np.nanmean(np.abs(vals))),
            }

    return raw_jacobians_3d, sign_summary


# ── Equation Jacobian (numerical) ────────────────────────────

def compute_equation_jacobian_numerical(equations, variable_names, states):
    """Evaluate PySR-equation partial derivatives numerically at each data point."""
    n_vars = len(variable_names)
    n_t = len(states)
    x_symbols = [sp.Symbol(f'x{i}') for i in range(n_vars)]

    partials = {}
    for i, name in enumerate(variable_names):
        for j in range(n_vars):
            if x_symbols[j] in equations[name].free_symbols:
                partials[(i, j)] = sp.lambdify(
                    x_symbols, sp.diff(equations[name], x_symbols[j]), 'numpy')
            else:
                partials[(i, j)] = None

    jac = np.zeros((n_t, n_vars, n_vars))
    for t_idx in range(n_t):
        for i in range(n_vars):
            for j in range(n_vars):
                if partials[(i, j)] is not None:
                    try:
                        jac[t_idx, i, j] = partials[(i, j)](*states[t_idx])
                    except Exception:
                        jac[t_idx, i, j] = np.nan
    return jac


# ── Sign-agreement metrics ───────────────────────────────────

def compute_metrics(gt_jac, kan_jac, threshold=0.05):
    """Sign-agreement metrics between any two Jacobian tensors of equal shape."""
    from phase_transitions import extract_sign_trajectories

    gt_signs  = extract_sign_trajectories(gt_jac, threshold)
    kan_signs = extract_sign_trajectories(kan_jac, threshold)
    n_timesteps = min(gt_signs.shape[0], kan_signs.shape[0])
    n_vars = gt_signs.shape[1]

    true_pos = false_pos = false_neg = sign_error = true_zero = 0
    total = 0
    for t_idx in range(n_timesteps):
        for i in range(n_vars):
            for j in range(n_vars):
                gt  = gt_signs[t_idx, i, j]
                kan = kan_signs[t_idx, i, j]
                total += 1
                if   gt == 0 and kan == 0:  true_zero  += 1
                elif gt == 0 and kan != 0:  false_pos  += 1
                elif gt != 0 and kan == 0:  false_neg  += 1
                elif gt == kan:             true_pos   += 1
                else:                       sign_error += 1

    sign_match = (gt_signs[:n_timesteps] == kan_signs[:n_timesteps])
    per_timestep = sign_match.mean(axis=(1, 2))

    results = {
        'true_pos':          true_pos   / total * 100,
        'true_zero':         true_zero  / total * 100,
        'false_pos':         false_pos  / total * 100,
        'false_neg':         false_neg  / total * 100,
        'sign_error':        sign_error / total * 100,
        'overall_agreement': per_timestep.mean() * 100,
    }
    print(f"Overall sign agreement:            {results['overall_agreement']:.1f}%")
    print(f"True positive (correct sign):      {results['true_pos']:.1f}%")
    print(f"True zero (both zero):             {results['true_zero']:.1f}%")
    print(f"False positive (spurious/indirect):{results['false_pos']:.1f}%")
    print(f"False negative (missed coupling):  {results['false_neg']:.1f}%")
    print(f"Sign error (opposite signs):       {results['sign_error']:.1f}%")
    return results


# ── Plotting ─────────────────────────────────────────────────

def plot_gt_comparison(gt_jac, kan_jac, variable_names, title_prefix=""):
    """Plot KAN vs GT Jacobian trajectories for every (i, j) entry."""
    n_vars = len(variable_names)
    n_timesteps = min(gt_jac.shape[0], kan_jac.shape[0])
    t_plot = np.arange(n_timesteps)

    fig, axes = plt.subplots(n_vars, n_vars, figsize=(4 * n_vars, 4 * n_vars))
    axes = np.array(axes).reshape(n_vars, n_vars)

    for i in range(n_vars):
        for j in range(n_vars):
            ax = axes[i, j]
            gt_traj  = gt_jac[:n_timesteps, i, j]
            kan_traj = kan_jac[:n_timesteps, i, j]

            gt_max  = np.nanmax(np.abs(gt_traj))
            kan_max = np.nanmax(np.abs(kan_traj))
            gt_norm  = gt_traj  / gt_max  if gt_max  > 0 else gt_traj
            kan_norm = kan_traj / kan_max if kan_max > 0 else kan_traj

            ax.plot(t_plot, gt_norm,  label='Ground Truth', alpha=0.8)
            ax.plot(t_plot, kan_norm, label='KAN',          alpha=0.8)
            ax.axhline(0, color='gray', linestyle='--')
            ax.set_title(f"{variable_names[i]} ← {variable_names[j]}")
            ax.legend(fontsize=7)

    plt.suptitle(f"{title_prefix}Ground Truth vs KAN Jacobian (normalized)",
                 fontsize=14)
    plt.tight_layout()
    plt.show()