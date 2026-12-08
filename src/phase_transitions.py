import numpy as np
from scipy.ndimage import uniform_filter1d

import config


def compute_sign_fractions(vals, rel_thresh=None, peak=None):
    """Dead-zoned sign fractions — single source of truth for global and phases.

    Thesis §3.3: present if |J| > rel_thresh * peak, else dead zone.
    Pass peak= full-trajectory max when summarizing a phase window so the
    dead zone stays trajectory-global (not window-local).

    Defaults resolve at call time so config overrides (e.g. arbiter sweeps) apply.
    """
    if rel_thresh is None:
        rel_thresh = config.SIGN_DEAD_ZONE
    vals = np.asarray(vals, dtype=float)
    if peak is None:
        peak = np.nanmax(np.abs(vals))
    if not np.isfinite(peak) or peak == 0:
        return 0.0, 0.0, 1.0

    zero_mask = np.abs(vals) <= rel_thresh * peak
    pos_frac = float(np.mean((vals > 0) & ~zero_mask))
    neg_frac = float(np.mean((vals < 0) & ~zero_mask))
    zero_frac = float(np.mean(zero_mask))
    return pos_frac, neg_frac, zero_frac


def classify_sign(pos_frac, neg_frac, zero_frac,
                  definite=None, absent_frac=None):
    """Thesis §3.3: absent if zero_frac > absent_frac; else definite ± or mixed."""
    if definite is None:
        definite = config.GLOBAL_SIGN_DEFINITE
    if absent_frac is None:
        absent_frac = config.ABSENT_FRACTION
    if zero_frac > absent_frac:
        return 'absent'
    if pos_frac >= definite:
        return 'positive'
    if neg_frac >= definite:
        return 'negative'
    return 'mixed'


def detect_phase_boundaries(kan_sign_traj, min_phase_length=None,
                            n_phases=None, peak_frac=None):
    """
    Detect phase boundaries from KAN sign trajectories.

    Cuts at peaks of the smoothed per-timestep sign-change rate that exceed
    peak_frac * max(smoothed), separated by at least min_phase_length.
    Unlike thesis-v1 (always the top n_phases-1 peaks), the number of phases
    is data-dependent; n_phases is only an upper cap on the number of windows.

    Returns:
        dict of {phase_name: (start, end)} windows, change_rate, smoothed
    """
    if min_phase_length is None:
        min_phase_length = config.PHASE_MIN_LENGTH
    if n_phases is None:
        n_phases = config.N_PHASES
    if peak_frac is None:
        peak_frac = config.PHASE_PEAK_FRAC

    n_t, n_vars, _ = kan_sign_traj.shape

    change_rate = np.zeros(n_t)
    for t in range(1, n_t):
        change_rate[t] = np.sum(kan_sign_traj[t] != kan_sign_traj[t - 1])

    smoothed = uniform_filter1d(change_rate, size=min_phase_length)

    margin = min_phase_length
    if n_t <= 2 * margin + 1:
        return {'full': (0, n_t)}, change_rate, smoothed

    interior = smoothed[margin:-margin]
    peak_floor = peak_frac * float(np.max(interior)) if interior.size else 0.0

    # Greedy: repeatedly take the highest remaining peak above the floor.
    search = interior.copy()
    boundaries = []
    max_cuts = max(0, n_phases - 1)
    for _ in range(max_cuts):
        if search.size == 0 or float(np.max(search)) < peak_floor or peak_floor <= 0:
            break
        peak_idx = int(np.argmax(search) + margin)
        boundaries.append(peak_idx)
        lo = max(0, peak_idx - margin - min_phase_length)
        hi = min(len(smoothed), peak_idx + min_phase_length)
        search_lo = max(0, lo - margin)
        search_hi = min(len(search), hi - margin)
        search[search_lo:search_hi] = 0

    boundaries.sort()
    cuts = [0] + boundaries + [n_t]
    windows = {f'phase_{i + 1}': (cuts[i], cuts[i + 1])
               for i in range(len(cuts) - 1)}
    return windows, change_rate, smoothed


def extract_sign_trajectories(jac_raw, relative_threshold=None):
    """
    Per-timestep ±1/0 signs using the same dead zone as compute_sign_fractions
    (peak = full-trajectory max |J_ij| per coupling).
    """
    if relative_threshold is None:
        relative_threshold = config.SIGN_DEAD_ZONE
    n_timesteps, n_vars, _ = jac_raw.shape
    sign_tensor = np.zeros_like(jac_raw, dtype=int)

    for i in range(n_vars):
        for j in range(n_vars):
            traj = jac_raw[:, i, j]
            peak = np.nanmax(np.abs(traj))
            if not np.isfinite(peak) or peak == 0:
                continue
            thr = relative_threshold * peak
            sign_tensor[:, i, j] = np.where(
                traj > thr, 1,
                np.where(traj < -thr, -1, 0),
            )
    return sign_tensor


def window_sign_summary(sign_traj, start, end,
                        absent_frac=None, definite=None):
    """Categorical sign in a window of an already dead-zoned ±1/0 trajectory.

    Fractions are counted on the pre-thresholded signs (dead zone was applied
    with the full-trajectory peak in extract_sign_trajectories); classification
    uses the shared classify_sign rule.
    """
    if absent_frac is None:
        absent_frac = config.ABSENT_FRACTION
    if definite is None:
        definite = config.GLOBAL_SIGN_DEFINITE
    window = sign_traj[start:end]
    n_vars = window.shape[1]
    summary = {}
    for i in range(n_vars):
        for j in range(n_vars):
            s = window[:, i, j]
            # Equivalent to compute_sign_fractions on dead-zoned values:
            # non-zero mass is ±1, zero mass is 0.
            pf = float(np.mean(s > 0))
            nf = float(np.mean(s < 0))
            zf = float(np.mean(s == 0))
            summary[(i, j)] = {
                'sign': classify_sign(pf, nf, zf,
                                      definite=definite,
                                      absent_frac=absent_frac),
                'pos': pf, 'neg': nf, 'zero': zf,
            }
    return summary


def window_sign_summary_raw(jac_raw, start, end,
                            rel_thresh=None, absent_frac=None, definite=None):
    """Like window_sign_summary but from raw Jacobian; peak is full-trajectory."""
    if rel_thresh is None:
        rel_thresh = config.SIGN_DEAD_ZONE
    if absent_frac is None:
        absent_frac = config.ABSENT_FRACTION
    if definite is None:
        definite = config.GLOBAL_SIGN_DEFINITE
    n_vars = jac_raw.shape[1]
    summary = {}
    for i in range(n_vars):
        for j in range(n_vars):
            traj = jac_raw[:, i, j]
            peak = np.nanmax(np.abs(traj))
            pf, nf, zf = compute_sign_fractions(
                traj[start:end], rel_thresh=rel_thresh, peak=peak)
            summary[(i, j)] = {
                'sign': classify_sign(pf, nf, zf,
                                      definite=definite,
                                      absent_frac=absent_frac),
                'pos': pf, 'neg': nf, 'zero': zf,
            }
    return summary


def compare_sign_trajectories(kan_signs_traj, eq_jac, threshold=None):
    """Compare KAN vs equation signs at each timestep."""
    if threshold is None:
        threshold = config.SIGN_DEAD_ZONE
    n_t = min(kan_signs_traj.shape[0], eq_jac.shape[0])
    n_vars = kan_signs_traj.shape[1]
    eq_signs_traj = extract_sign_trajectories(eq_jac, threshold)

    comparison = {}
    for i in range(n_vars):
        for j in range(n_vars):
            a = c = ko = eo = 0
            for t in range(n_t):
                ks, es = kan_signs_traj[t, i, j], eq_signs_traj[t, i, j]
                if ks == es:
                    a += 1
                elif ks != 0 and es == 0:
                    ko += 1
                elif ks == 0 and es != 0:
                    eo += 1
                else:
                    c += 1
            comparison[(i, j)] = {
                'agree': a / n_t, 'kan_only': ko / n_t,
                'eq_only': eo / n_t, 'conflict': c / n_t,
            }
    return comparison
