"""
PySR fitting on raw finite differences.

Presets (iterations in config.PYSR_ITERATIONS):
  'benchmark'  200 iterations (thesis: results/pysr_{lv,sir,gw}_std_*.pkl, unseeded)
  'world3'     500 iterations (thesis: results/pysr_multiseed_seed*_*.pkl)

With a seed the fit is deterministic and single-threaded
(config.PYSR_DETERMINISTIC), so it can be reproduced exactly.

PySR (juliacall) must not share a process with torch: import this module
only in processes that do not import kan_ode / assemble / pipeline.
"""
import numpy as np

import config


def finite_differences(t, states):
    """Inputs X = states[:-1] and targets dX/dt by forward differences."""
    dt = np.diff(t, axis=0)
    return states[:-1], np.diff(states, axis=0) / dt[:, None]


def fit_pysr(t, states, variable_names, preset, seed=None, **overrides):
    """Fit one PySRRegressor per variable. Returns {name: model}."""
    X, dX = finite_differences(t, states)
    return fit_pysr_from_arrays(X, dX, variable_names, preset, seed=seed, **overrides)


def fit_pysr_from_arrays(X, dX, variable_names, preset, seed=None, **overrides):
    """Fit PySR when X and dX/dt are already aligned (e.g. KAN derivatives)."""
    from pysr import PySRRegressor

    params = {**config.PYSR_COMMON, 'niterations': config.PYSR_ITERATIONS[preset]}
    if seed is not None:
        params.update(config.PYSR_DETERMINISTIC, random_state=seed)
    params.update(overrides)

    models = {}
    for i, name in enumerate(variable_names):
        print(f"  PySR [{i+1}/{len(variable_names)}] {name} "
              f"(preset={preset}, seed={seed})...")
        sr = PySRRegressor(**params)
        sr.fit(X, dX[:, i])
        models[name] = sr
    return models
