"""Paper systems: generators, variable names, freeze protocol."""
from pathlib import Path

import config
from benchmark import (
    generate_goodwin_hill_data,
    generate_lorenz_data,
    generate_lorenz96_data,
    generate_lv_data,
    generate_rossler_data,
    generate_sir_data,
    goodwin_hill_ground_truth_jacobian,
    lorenz_ground_truth_jacobian,
    lorenz96_ground_truth_jacobian,
    lv_ground_truth_jacobian,
    rossler_ground_truth_jacobian,
    sir_ground_truth_jacobian,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_EULER = ROOT / 'data' / 'paper1_segment_euler'
DATA_L96 = ROOT / 'data' / 'overnight' / 'lorenz96'
DATA_JOBB = ROOT / 'data' / 'overnight' / 'jobB'


def _five():
    return {
        'lv': dict(
            vars=['prey', 'predator'],
            gen=lambda: generate_lv_data(t_end=14, n_points=141),
            gt=lv_ground_truth_jacobian,
            hidden=config.KAN_HIDDEN,
            segment=False,
        ),
        'sir': dict(
            vars=['S', 'I', 'R'],
            gen=lambda: generate_sir_data(t_end=50, n_points=200),
            gt=sir_ground_truth_jacobian,
            hidden=config.KAN_HIDDEN,
            segment=False,
        ),
        'goodwin': dict(
            vars=['M', 'P', 'R'],
            gen=lambda: generate_goodwin_hill_data(n=10, t_end=100, n_points=200),
            gt=goodwin_hill_ground_truth_jacobian,
            hidden=config.KAN_HIDDEN,
            segment=False,
        ),
        'lorenz': dict(
            vars=['x', 'y', 'z'],
            gen=lambda: generate_lorenz_data(t_end=10.0, n_points=1000),
            gt=lorenz_ground_truth_jacobian,
            hidden=config.KAN_HIDDEN,
            segment=True,
            seg_len=config.SEGMENT_LEN,
            stride=config.SEGMENT_STRIDE,
        ),
        'rossler': dict(
            vars=['x', 'y', 'z'],
            gen=lambda: generate_rossler_data(t_end=100.0, n_points=1000),
            gt=rossler_ground_truth_jacobian,
            hidden=config.KAN_HIDDEN,
            segment=True,
            seg_len=config.SEGMENT_LEN,
            stride=config.SEGMENT_STRIDE,
        ),
    }


FIVE = None  # filled on first call so importing systems does not import torch


def systems():
    global FIVE
    if FIVE is None:
        FIVE = _five()
    return FIVE


def lorenz96():
    return dict(
        vars=[f'x{i}' for i in range(8)],
        gen=lambda: generate_lorenz96_data(n_vars=8),
        gt=lorenz96_ground_truth_jacobian,
        hidden=config.KAN_HIDDEN,
        segment=True,
        seg_len=config.SEGMENT_LEN,
        stride=config.SEGMENT_STRIDE,
    )


def pickle_path(name, seed=0):
    return DATA_EULER / f'{name}_ks{seed}.pkl'
