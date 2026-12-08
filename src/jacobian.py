"""
jacobian.py — Jacobian computation for the 12-variable World3 pipeline.

Three Jacobian sources and an evaluation utility:
  - compute_kan_jacobian:                KAN-side Jacobian + per-entry sign summary
  - compute_equation_jacobian_numerical: symbolic Jacobian from PySR equations,
                                         evaluated numerically along the trajectory
  - compute_ground_truth_jacobian_12:    perturbation-derived ground-truth Jacobian
                                         over all 12 World3 state variables
  - compute_metrics:                     sign-agreement metrics between any two
                                         Jacobian tensors

Ground truth is computed by perturbing each of the 12 true World3 state variables
at each timestep and recomputing all auxiliaries and rates in the same order as
a forward World3 step. This captures the TOTAL derivative through all intermediate
auxiliaries and table functions — the true structural sensitivity of World3.
"""

import numpy as np
import sympy as sp
import torch
import matplotlib.pyplot as plt

import config


# ── Sign classification (re-export shared thesis §3.3 helpers) ──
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


# ── Ground-truth Jacobian (12-variable World3) ───────────────

ANALYSIS_VARS_12 = ['p1', 'p2', 'p3', 'p4', 'ic', 'sc', 'nr',
                    'al', 'pal', 'uil', 'lfert', 'pp']


def _extract_rates_12(model, k):
    """Extract rates of change for all 12 state variables at timestep k."""
    rates = np.zeros(12)
    rates[0]  = model.b[k]   - model.d1[k]  - model.mat1[k]                  # p1
    rates[1]  = model.mat1[k] - model.d2[k] - model.mat2[k]                  # p2
    rates[2]  = model.mat2[k] - model.d3[k] - model.mat3[k]                  # p3
    rates[3]  = model.mat3[k] - model.d4[k]                                  # p4
    rates[4]  = model.icir[k] - model.icdr[k]                                # ic
    rates[5]  = model.scir[k] - model.scdr[k]                                # sc
    rates[6]  = -model.nrur[k]                                               # nr
    rates[7]  = model.ldr[k]  - model.ler[k] - model.lrui[k]                 # al
    rates[8]  = -model.ldr[k]                                                # pal
    rates[9]  = model.lrui[k]                                                # uil
    rates[10] = model.lfr[k]  - model.lfd[k]                                 # lfert
    rates[11] = model.ppar[k] - model.ppasr[k]                               # pp
    return rates


def _apply_perturbation_12(model, k, var_name, eps, saved):
    """Apply a perturbation to one of the 12 state variables (all are true stocks)."""
    getattr(model, var_name)[k] = saved[var_name] + eps


def _get_array_attrs(model):
    """Find all 1-D numpy array attributes on the model (used for save/restore)."""
    attrs = []
    for attr_name in sorted(dir(model)):
        if attr_name.startswith('_'):
            continue
        try:
            val = getattr(model, attr_name)
            if isinstance(val, np.ndarray) and val.ndim == 1 and len(val) == model.n:
                attrs.append(attr_name)
        except Exception:
            pass
    return attrs


def _recompute_auxiliaries(model, k):
    """
    Recompute all auxiliaries and rates at timestep k after the state variables
    have been perturbed. Follows the exact update order from
    _loopk_world3_fast in world3.py, skipping the state-update calls so that
    the perturbed state values are not overwritten.
    """
    kl = k
    j  = k - 1 if k > 0 else 0
    jk = j

    # Population phase 1
    model._update_pop(k)
    model._update_fpu(k)

    # Resource phase 1
    model._update_nrfr(k)
    model._update_fcaor(k)

    # Capital phase 1
    model._update_lufd(k)
    model._update_cuf(k)
    model._update_alic(k)
    model._update_icdr(k, kl)
    model._update_icor(k)
    model._update_io(k)
    model._update_iopc(k)
    model._update_fioac(k)
    model._update_cio(k)
    model._update_ciopc(k)
    model._update_isopc(k)
    model._update_alsc(k)
    model._update_scdr(k, kl)
    model._update_scor(k)
    model._update_so(k)
    model._update_sopc(k)
    model._update_fioas(k)
    model._update_scir(k, kl)

    # Pollution phase 1
    model._update_pcrum(k)
    model._update_ppolx(k)
    model._update_ppgi(k)

    # Agriculture phase 1
    model._update_lfc(k)
    model._update_ifpc(k)
    model._update_dcph(k)
    model._update_pfr(k, j)
    model._update_falm(k)
    model._update_ai(k, j, jk)
    model._update_aiph(k)
    model._update_lymc(k)
    model._update_mlymc(k)
    model._update_lymap(k)
    model._update_lyf2(k)
    model._update_lyf(k)
    model._update_ly(k)
    model._update_alai(k)
    model._update_mpai(k)
    model._update_mpld(k)
    model._update_fiald(k)
    model._update_f(k)
    model._update_fpc(k)
    model._update_fioaa(k)
    model._update_tai(k)
    model._update_ldr(k, kl)
    model._update_cai(k)
    model._update_aic(k)
    model._update_fr(k)
    model._update_cpfr(k)
    model._update_frd(k)
    model._update_ytcm(k)
    model._update_ytcr(k, j)
    model._update_yt(k, j)
    model._update_lfdr(k)
    model._update_lfd(k, kl)
    model._update_llmy(k)
    model._update_all(k)
    model._update_ler(k, kl)
    model._update_uilpc(k)
    model._update_uilr(k)
    model._update_lrui(k, kl)
    model._update_lfrt(k)
    model._update_lfr(k, kl)

    # Population phase 2
    model._update_lmp(k)
    model._update_lmf(k)
    model._update_cmi(k)
    model._update_hsapc(k)
    model._update_ehspc(k)
    model._update_lmhs(k)
    model._update_lmc(k)
    model._update_le(k)
    model._update_m1(k)
    model._update_m2(k)
    model._update_m3(k)
    model._update_m4(k)
    model._update_mat1(k, kl)
    model._update_mat2(k, kl)
    model._update_mat3(k, kl)
    model._update_d1(k, kl)
    model._update_d2(k, kl)
    model._update_d3(k, kl)
    model._update_d4(k, kl)
    model._update_d(k, jk)
    model._update_cdr(k)
    model._update_aiopc(k)
    model._update_diopc(k)
    model._update_fie(k)
    model._update_sfsn(k)
    model._update_frsn(k)
    model._update_dcfs(k)
    model._update_ple(k)
    model._update_cmple(k)
    model._update_dtf(k)
    model._update_fm(k)
    model._update_mtf(k)
    model._update_nfc(k)
    model._update_fsafc(k)
    model._update_fcapc(k)
    model._update_fcfpc(k)
    model._update_fce(k)
    model._update_tf(k)
    model._update_cbr(k, jk)
    model._update_b(k, kl)
    model._update_lei(k)
    model._update_gdpc(k)
    model._update_gdpi(k)
    model._update_ei(k)
    model._update_hwi(k)

    # Resource phase 2
    model._update_nruf2(k)
    model._update_nruf(k)
    model._update_nrur(k, kl)
    model._update_rtc(k)
    model._update_rtcm(k)
    model._update_rtcr(k)
    model._update_rt(k, j)

    # Capital phase 2
    model._update_fioai(k)
    model._update_icir(k, kl)
    model._update_jpicu(k)
    model._update_pjis(k)
    model._update_jpscu(k)
    model._update_pjss(k)
    model._update_jph(k)
    model._update_pjas(k)
    model._update_j(k)
    model._update_lf(k)
    model._update_luf(k)

    # Pollution phase 2
    model._update_ppga(k)
    model._update_ppgf2(k)
    model._update_ppgf(k)
    model._update_ppgr(k)
    model._update_ppar(k)
    model._update_ahlm(k)
    model._update_ahl(k)
    model._update_ppasr(k)
    model._update_pptc(k)
    model._update_pptcm(k)
    model._update_pptcr(k, j)
    model._update_ppt(k, j)
    model._update_pptmi(k)
    model._update_pii(k)
    model._update_fio70(k)
    model._update_ymap1(k)
    model._update_ymap2(k)
    model._update_apfay(k)
    model._update_abl(k)
    model._update_ef(k)


def compute_ground_truth_jacobian_12(model, epsilon_rel=config.GT_PERTURBATION_EPS, verbose=True):
    """
    Compute the perturbation-derived ground-truth Jacobian over all 12
    World3 state variables, at each timestep.

    Parameters
    ----------
    model       : World3 instance that has already been run (all arrays filled).
    epsilon_rel : relative perturbation size.
    verbose     : print progress every 50 timesteps.

    Returns
    -------
    gt_jac : np.ndarray of shape (model.n, 12, 12)
        gt_jac[k, i, j] = d(rate_i)/d(var_j) at timestep k.
    """
    n_vars = 12
    n = model.n
    array_attrs = _get_array_attrs(model)
    gt_jac = np.zeros((n, n_vars, n_vars))

    for k in range(1, n - 1):
        if verbose and k % 50 == 0:
            print(f"  Ground truth Jacobian (12-var): timestep {k}/{n}")

        ref_rates = _extract_rates_12(model, k)

        for j_var in range(n_vars):
            saved = {attr: getattr(model, attr)[k] for attr in array_attrs}

            var_name = ANALYSIS_VARS_12[j_var]
            ref_val = saved.get(var_name, 0.0)
            eps = epsilon_rel * max(abs(ref_val), 1.0)

            _apply_perturbation_12(model, k, var_name, eps, saved)
            _recompute_auxiliaries(model, k)

            pert_rates = _extract_rates_12(model, k)
            gt_jac[k, :, j_var] = (pert_rates - ref_rates) / eps

            for attr in array_attrs:
                if attr in saved:
                    getattr(model, attr)[k] = saved[attr]

    return gt_jac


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