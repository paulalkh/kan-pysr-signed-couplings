import sympy as sp
from sympy import Poly
import networkx as nx
import numpy as np
from dataclasses import dataclass, field
from typing import List, Optional, Dict, Tuple

import config

def _loop_polarity(sd_graph, cycle):
    """Product of edge polarities around a cycle (+1 reinforcing, -1 balancing)."""
    pol = 1
    for k in range(len(cycle)):
        u, v = cycle[k], cycle[(k + 1) % len(cycle)]
        if not sd_graph.has_edge(u, v):
            return 0
        if sd_graph[u][v].get('polarity', '+') == '-':
            pol *= -1
    return pol


def check_behavioral_consistency(sd_graph, data_properties, variable_names):
    """
    Check whether the SD graph structure is consistent with observed behavior.
    Oscillating variables must sit on a negative (balancing) feedback loop.
    """
    findings = []
    oscillating = [n for n, p in data_properties.items() if p.get('oscillates')]
    has_neg_loop = {n: False for n in oscillating}

    # Only enumerate cycles when someone oscillates. World3 graphs are nearly
    # complete digraphs; listing every simple cycle is exponential and useless
    # when the oscillator list is empty (the BAU 72-minute stall).
    if oscillating:
        still_need = set(oscillating)
        for cycle in nx.simple_cycles(sd_graph):
            if len(cycle) < 2 or not still_need.intersection(cycle):
                continue
            if _loop_polarity(sd_graph, cycle) < 0:
                for n in list(still_need):
                    if n in cycle:
                        has_neg_loop[n] = True
                        still_need.discard(n)
                if not still_need:
                    break

    for name, props in data_properties.items():
        if props.get('oscillates', False):
            findings.append({
                'variable': name,
                'behavior': 'oscillates',
                'has_required_loop': has_neg_loop[name],
                'consistent': has_neg_loop[name],
            })
        if props.get('monotonic_decrease', False):
            findings.append({
                'variable': name,
                'behavior': 'monotonic_decrease',
                'consistent': True,  # Any structure can produce decay
            })

    return findings

def check_equation_behavior(eq, var_idx, var_name, variable_names, states, t, data_props,
                            sign_threshold=config.BEHAVIOR_SIGN_AGREEMENT,
                            range_factor=config.BEHAVIOR_RANGE_FACTOR):
    """Per-equation behavioral checks for PySR selection.

    Compares predicted derivatives (lambdified eq on data) against observed
    derivatives (finite differences). Returns dict of bool/None — None means
    "not applicable" (e.g. monotonicity check on a non-monotonic variable)
    and is NOT counted as a failure.
    """
    none_result = dict.fromkeys(
        ('sign_agreement', 'monotonicity_match', 'oscillation_match', 'range_plausibility'),
        None,
    )
    syms = [sp.Symbol(f'x{k}') for k in range(len(variable_names))]
    try:
        f = sp.lambdify(syms, eq, 'numpy')
    except Exception:
        return none_result

    dt = np.diff(t)
    obs = np.diff(states[:, var_idx]) / dt
    mid = (states[:-1] + states[1:]) / 2

    with np.errstate(all='ignore'):
        try:
            pred = f(*[mid[:, k] for k in range(len(variable_names))])
            if np.ndim(pred) == 0:           # constant equation
                pred = np.full_like(obs, float(pred))
        except Exception:
            return none_result

    mask = np.isfinite(pred) & np.isfinite(obs)
    if mask.sum() < 5:
        return none_result
    p, o = pred[mask], obs[mask]
    eps = 1e-12
    props = data_props.get(var_name, {})

    # 1. Sign agreement (only over timesteps with clear observed sign)
    nz = np.abs(o) > eps
    sign_agreement = (
        bool(np.mean(np.sign(p[nz]) == np.sign(o[nz])) >= sign_threshold)
        if nz.sum() >= 5 else None
    )

    # 2. Monotonicity match
    if props.get('monotonic_decrease'):
        monotonicity_match = bool(np.mean(p <= eps) >= sign_threshold)
    elif props.get('monotonic_increase'):
        monotonicity_match = bool(np.mean(p >= -eps) >= sign_threshold)
    else:
        monotonicity_match = None

    # 3. Oscillation match
    if props.get('oscillates'):
        clean = p[np.abs(p) > eps]
        sign_changes = int(np.sum(np.diff(np.sign(clean)) != 0)) if len(clean) > 1 else 0
        oscillation_match = bool(sign_changes >= 2)
    else:
        oscillation_match = None

    # 4. Range plausibility
    obs_max = np.max(np.abs(o)) + eps
    range_plausibility = bool(np.max(np.abs(p)) <= range_factor * obs_max)

    return {
        'sign_agreement': sign_agreement,
        'monotonicity_match': monotonicity_match,
        'oscillation_match': oscillation_match,
        'range_plausibility': range_plausibility,
    }
