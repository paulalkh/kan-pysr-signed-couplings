import torch
import torch.nn as nn
import numpy as np
from torchdiffeq import odeint_adjoint as odeint
from torchdiffeq import odeint as odeint_direct
from efficient_kan import KAN

import config


class KANODE(nn.Module):

    def __init__(self, n_vars, hidden=8, grid=config.KAN_GRID,
                 k=config.KAN_SPLINE_ORDER, hybrid=False):
        super().__init__()
        self.hybrid = hybrid
        if hybrid:
            self.linear = nn.Linear(n_vars, hidden)
            self.kan = KAN([hidden, n_vars], grid_size=grid, spline_order=k)
        else:
            self.kan = KAN([n_vars, hidden, n_vars], grid_size=grid, spline_order=k)

    def forward(self, t, x):
        if self.hybrid:
            h = self.linear(x)
            return self.kan(h)
        return self.kan(x)


def rollout(model, x0, t, method='euler', n_substeps=1):
    """Fixed-step rollout. x0 is (n,) or (B, n); t is (L,). Returns (L, …, n).

    heun is explicit trapezoidal (two field evals / observed step), not midpoint.
    euler with n_substeps=m takes m internal steps of size dt/m per interval.
    """
    if method == 'heun':
        return _heun_rollout(model, x0, t)
    if method == 'euler' and n_substeps > 1:
        return _euler_substep_rollout(model, x0, t, n_substeps)
    return odeint_direct(model, x0, t, method=method)


def _heun_rollout(model, x0, t):
    x = x0
    xs = [x]
    for i in range(t.numel() - 1):
        dt = t[i + 1] - t[i]
        k1 = model(t[i], x)
        k2 = model(t[i + 1], x + dt * k1)
        x = x + 0.5 * dt * (k1 + k2)
        xs.append(x)
    return torch.stack(xs, dim=0)


def _euler_substep_rollout(model, x0, t, m):
    x = x0
    xs = [x]
    for i in range(t.numel() - 1):
        dt = t[i + 1] - t[i]
        h = dt / m
        ti = t[i]
        for k in range(m):
            x = x + h * model(ti + k * h, x)
        xs.append(x)
    return torch.stack(xs, dim=0)


def train_kan_ode(model, x0, t_train, x_observed_train,
                  n_epochs=config.TRAIN_EPOCHS, lr=config.TRAIN_LR,
                  sparsity_weight=config.SPARSITY_WEIGHT,
                  method='euler', max_grad_norm=config.GRAD_CLIP_NORM,
                  n_substeps=1):
    """
    Train KAN-ODE. method: 'euler', 'heun', 'rk4', or other torchdiffeq names.
    n_substeps applies only to euler (internal steps per observed interval).
    Keeps the best finite-loss checkpoint; aborts on NaN without saving NaN weights.
    """
    loss_history = []
    optimizer = torch.optim.Adam(model.parameters(), lr=lr)
    scheduler = torch.optim.lr_scheduler.StepLR(
        optimizer, step_size=config.LR_STEP_SIZE, gamma=config.LR_GAMMA)

    best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
    best_loss = float('inf')
    aborted = False

    for epoch in range(n_epochs):
        optimizer.zero_grad()

        if method == 'heun' or (method == 'euler' and n_substeps > 1):
            x_pred = rollout(model, x0, t_train, method=method,
                             n_substeps=n_substeps).squeeze(1)
        else:
            x_pred = odeint(model, x0, t_train, method=method).squeeze(1)

        x_observed = torch.tensor(x_observed_train, dtype=torch.float32)
        mse_loss = torch.mean((x_pred - x_observed) ** 2)

        if sparsity_weight > 0:
            sparsity_loss = sum(
                layer.spline_weight.abs().mean()
                for layer in model.kan.layers
            )
            loss = mse_loss + sparsity_weight * sparsity_loss
        else:
            loss = mse_loss

        val = float(loss.item())
        loss_history.append(val)

        if not np.isfinite(val):
            print(f"Epoch {epoch}, Loss: {val} — aborting; restore best "
                  f"(loss={best_loss:.6g})", flush=True)
            model.load_state_dict(best_state)
            aborted = True
            break

        loss.backward()
        if max_grad_norm is not None and max_grad_norm > 0:
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=max_grad_norm)
        optimizer.step()
        scheduler.step()

        if val < best_loss:
            best_loss = val
            best_state = {k: v.detach().cpu().clone()
                          for k, v in model.state_dict().items()}

        if epoch % max(1, n_epochs // 10) == 0:
            print(f"Epoch {epoch}, Loss: {val:.6f}")

    if not aborted:
        model.load_state_dict(best_state)
    return model, loss_history


def train_kan_ode_segments(model, t_train, x_observed_train, seg_len=20,
                           stride=1, n_epochs=config.TRAIN_EPOCHS,
                           lr=config.TRAIN_LR, method='rk4',
                           max_grad_norm=config.GRAD_CLIP_NORM, verbose=True,
                           n_substeps=1):
    """
    Short-horizon (multiple-shooting style) training for chaotic systems.

    Whole-trajectory rollout loss is ill-posed past the Lyapunov time, so
    instead every window of `seg_len` steps is integrated from its *observed*
    start state and scored against the observed window. All windows are
    batched through one odeint call (autonomous system: shared relative
    time grid). Same NaN-abort / best-checkpoint behaviour as train_kan_ode.
    Phase 3 addition; does not change the frozen whole-trajectory trainer.
    """
    t_np = np.asarray(t_train, dtype=float)
    x_np = np.asarray(x_observed_train, dtype=float)
    n_t = len(t_np)
    if seg_len < 2 or seg_len > n_t:
        raise ValueError("seg_len must be in [2, len(t)]")
    starts = np.arange(0, n_t - seg_len + 1, stride)
    x0 = torch.tensor(x_np[starts], dtype=torch.float32)               # (B, n)
    targets = torch.tensor(np.stack([x_np[s:s + seg_len] for s in starts], axis=1),
                           dtype=torch.float32)                         # (L, B, n)
    t_seg = torch.tensor(t_np[:seg_len] - t_np[0], dtype=torch.float32)

    optimizer = torch.optim.Adam(model.parameters(), lr=lr)
    scheduler = torch.optim.lr_scheduler.StepLR(
        optimizer, step_size=config.LR_STEP_SIZE, gamma=config.LR_GAMMA)
    best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
    best_loss = float('inf')
    loss_history = []
    aborted = False

    for epoch in range(n_epochs):
        optimizer.zero_grad()
        x_pred = rollout(model, x0, t_seg, method=method,
                         n_substeps=n_substeps)                          # (L, B, n)
        loss = torch.mean((x_pred - targets) ** 2)
        val = float(loss.item())
        loss_history.append(val)
        if not np.isfinite(val):
            print(f"Epoch {epoch}, Loss: {val} — aborting; restore best "
                  f"(loss={best_loss:.6g})", flush=True)
            model.load_state_dict(best_state)
            aborted = True
            break
        loss.backward()
        if max_grad_norm is not None and max_grad_norm > 0:
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=max_grad_norm)
        optimizer.step()
        scheduler.step()
        if val < best_loss:
            best_loss = val
            best_state = {k: v.detach().cpu().clone()
                          for k, v in model.state_dict().items()}
        if verbose and epoch % max(1, n_epochs // 10) == 0:
            print(f"Epoch {epoch}, Loss: {val:.6e}", flush=True)

    if not aborted:
        model.load_state_dict(best_state)
    return model, loss_history
