# KAN–PySR signed couplings

Frozen pipeline and results for *Signed Structural Inference in Nonlinear Dynamical Systems Using Kolmogorov–Arnold Networks and Symbolic Regression*.

Protocol: Euler segments of length 20 / stride 2 on chaotic systems, hidden width 20, 5000 epochs, learning rate 0.01, PySR seed 1000, KAN seeds 0–4. Recovered means arbiter `DIRECT` or `DIRECT_WEAK` only.

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

PySR needs Julia. Do not import `symbolic_regr` in the same process as `kan_ode` or `pipeline`.

## Inspect frozen output

No retraining. Each five-system pickle is `{system}_ks{seed}.pkl` under `data/paper1_segment_euler/`.

```bash
python scripts/inspect_system.py lv
python scripts/inspect_system.py sir --seed 3
python scripts/inspect_system.py goodwin
python scripts/inspect_system.py lorenz
python scripts/inspect_system.py rossler
python scripts/inspect_system.py lorenz96
```

Deposited tables (not overwritten by the rerun scripts):

| What | Where |
| --- | --- |
| Frozen pickles, three-way, sign trajectories | `data/paper1_segment_euler/` |
| oCSE logs (local, k=5, 100 surrogates) | `data/paper1_segment_euler/ocse/` |
| Heun KAN seeds | `data/paper1_segment_euler/heun/` |
| Job B derivative estimators | `data/overnight/jobB/results.md` |
| Lorenz-96 held-out | `data/overnight/lorenz96/` |
| Headline 25-fit grid | `data/stage3d/edges_long.csv` |
| Publication figures | `figures/` |

Rebuild the pooled P/R tables from those CSVs:

```bash
python data/paper_tables/rebuild_paper_tables.py
```

## Rerun diagnostics (no KAN/PySR fit)

Writes to `./runs/`. The files in `data/` stay as the paper record.

```bash
python scripts/run_three_way.py
python scripts/run_sign_trajectory_gt.py
python scripts/run_knockouts.py
python scripts/run_ocse.py --surrogate local --n-surr 100 --deriv forward
python scripts/run_sindy.py          # needs pysindy
```

Paper oCSE headline: Goodwin `P←R` absent, `M←R` present, local permutation, k=5, 100 surrogates, forward differences.

## Refit the pipeline

Hours per system at 5000 epochs. Outputs go to `./runs/`.

```bash
python scripts/run_pipeline.py --systems lv --train-kan
python scripts/run_pipeline.py --systems lorenz --train-kan
python scripts/run_pipeline.py --systems lorenz96 --train-kan
python scripts/run_heun.py --systems goodwin --kan-seeds 0 1 2 3 4
python scripts/run_pipeline.py --systems lorenz rossler --fit-pysr
python scripts/run_prior_off.py --systems lorenz rossler
```

Job B (forward / central / exact RHS, 25 fits) is summarised in `data/overnight/jobB/results.md`. The raw fits are not deposited. A full rerun is the same freeze with `--method euler` and a changed derivative target in `src/symbolic_regr.py` (`finite_differences`).

## Source

| Module | Role |
| --- | --- |
| `pipeline`, `assemble`, `arbiter` | fit load, Jacobians, verdicts |
| `kan_ode` | KAN-ODE, Euler and Heun |
| `symbolic_regr`, `selection` | PySR fit and stock-selection priors |
| `benchmark`, `systems` | LV, SIR, Goodwin, Lorenz, Rössler, Lorenz-96 |
| `ocse` | KSG oCSE diagnostic |
| `knockout` | fitted-equation knockouts (run, not reported) |
| `config` | freeze constants |

This repository does not include the manuscript.
