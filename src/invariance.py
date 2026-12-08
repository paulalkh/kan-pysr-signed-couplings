"""Invariance across initial conditions (Phase 2 step 5).

Retrain (or reload) benchmark KANs on several ICs; a coupling is invariant
if it is non-absent under the shared sign rule in every IC environment.
"""
from pathlib import Path

import numpy as np
import torch

import config
from encoder import Encoder
from kan_ode import KANODE, train_kan_ode, train_kan_ode_segments
from jacobian import compute_kan_jacobian
# Alternate ICs per benchmark (canonical thesis IC is index 0).
IC_SETS = {
    'lv': [
        dict(x0=1.0, y0=1.0),
        dict(x0=1.5, y0=0.8),
        dict(x0=0.7, y0=1.3),
    ],
    'sir': [
        dict(x0=999, y0=1, z0=0),
        dict(x0=990, y0=10, z0=0),
        dict(x0=950, y0=50, z0=0),
    ],
    'goodwin': [
        dict(M0=0.5, P0=0.5, R0=0.5),
        dict(M0=0.8, P0=0.3, R0=0.4),
        dict(M0=0.3, P0=0.7, R0=0.6),
    ],
}


def _generate(name, ic):
    from benchmark import (generate_lv_data, generate_sir_data,
                           generate_goodwin_hill_data)
    if name == 'lv':
        return generate_lv_data(t_end=14, n_points=141, **ic)
    if name == 'sir':
        return generate_sir_data(t_end=50, n_points=200, **ic)
    if name == 'goodwin':
        return generate_goodwin_hill_data(n=10, t_end=100, n_points=200, **ic)
    raise ValueError(name)


def present_matrix(kan_model, states_enc):
    """Boolean (n,n): True if coupling is not classified absent globally."""
    _, signs = compute_kan_jacobian(kan_model, states_enc, len(states_enc))
    n = states_enc.shape[1]
    present = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            present[i, j] = signs[(i, j)]['sign'] != 'absent'
    return present


def train_ic_model(name, ic, hidden, out_path, epochs=None, seed=config.KAN_SEED,
                   lr=None, method='euler', segments=False, seg_len=20, stride=2):
    """Train one KAN on one IC; save state_dict to out_path."""
    epochs = epochs if epochs is not None else config.INVARIANCE_EPOCHS
    lr = config.TRAIN_LR if lr is None else lr
    t, states = _generate(name, ic)
    enc = Encoder()
    t_enc, s_enc = enc.fit_transform(t, states)
    torch.manual_seed(seed)
    model = KANODE(n_vars=states.shape[1], hidden=hidden)
    if segments:
        # Physical t, same as seed-sweep segment protocol (not encoder time).
        model, hist = train_kan_ode_segments(
            model, t, s_enc, seg_len=seg_len, stride=stride,
            n_epochs=epochs, lr=lr, method=method)
    else:
        x0 = torch.tensor(s_enc[0], dtype=torch.float32).unsqueeze(0)
        t_torch = torch.tensor(t_enc, dtype=torch.float32)
        model, hist = train_kan_ode(
            model, x0, t_torch, s_enc, n_epochs=epochs, lr=lr, method=method)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    # Refuse to persist a NaN-ending run (best finite weights already restored).
    final = float(hist[-1]) if hist else None
    finite_best = min((h for h in hist if np.isfinite(h)), default=None)
    if finite_best is None:
        raise RuntimeError(f"{out_path.name}: no finite loss; not saving")
    torch.save(model.state_dict(), out_path)
    return model, s_enc, final, finite_best


def invariance_across_ics(name, hidden, model_dir, epochs=None,
                          force_ics=None, lr=None, method='euler',
                          segments=False, seed=config.KAN_SEED):
    """
    Train/load one KAN per IC; return present stacks and invariant mask.

    invariant[i,j] is True iff the coupling is non-absent in every IC.
    force_ics: iterable of IC indices to retrain even if a .pt exists
               (other ICs are left as controls).
    """
    model_dir = Path(model_dir)
    ics = IC_SETS[name]
    force = set(force_ics or ())
    presents = []
    losses = {}
    for k, ic in enumerate(ics):
        path = model_dir / f"{name}_ic{k}.pt"
        if path.exists() and k not in force:
            print(f"  keep {path.name} (control)", flush=True)
            t, states = _generate(name, ic)
            _, s_enc = Encoder().fit_transform(t, states)
            model = KANODE(n_vars=states.shape[1], hidden=hidden)
            model.load_state_dict(torch.load(path, map_location='cpu'))
            model.eval()
        else:
            if path.exists() and k in force:
                path.unlink()
            print(f"  training {name} ic{k} → {path.name}  "
                  f"(method={method}, lr={lr if lr is not None else config.TRAIN_LR})",
                  flush=True)
            model, s_enc, final, best = train_ic_model(
                name, ic, hidden, path, epochs=epochs, lr=lr, method=method,
                seed=seed, segments=segments)
            losses[k] = {'final': final, 'best': best}
            print(f"  done final_loss={final} best_finite={best}", flush=True)
        presents.append(present_matrix(model, s_enc))
    stack = np.stack(presents, axis=0)  # (n_ic, n, n)
    invariant = np.all(stack, axis=0)
    return {'present_stack': stack, 'invariant': invariant,
            'n_ics': len(ics), 'losses': losses}


def attach_invariance(verdicts, invariant_mask, var_names):
    """Mutate verdicts with invariant bool per coupling."""
    for i in range(len(var_names)):
        for j in range(len(var_names)):
            if (i, j) in verdicts:
                verdicts[(i, j)]['invariant'] = bool(invariant_mask[i, j])
    return verdicts
