"""
Neurosymbolic structural inference pipeline.

Chain A: Data → Encode → KAN-ODE → Temporal Jacobian → Sign trajectories
Chain B: Data → PySR → Logic-guided selection → Equation graph/Jacobian

Combined: coupling classification + phase analysis + behavioral check → verdicts
(steps 3 and 6-13 live in assemble.py, shared with the World3 pipeline).
Paper-facing graphs use equation-primary signed interactions (see v1_1/),
not the historical static stock-flow diagram as the principal product.

KAN Jacobian is in normalized space; equation Jacobian in original units.
Only signs are compared (scale-invariant).
"""
import torch
import pickle

from encoder import Encoder
from kan_ode import KANODE, train_kan_ode
from selection import select_equation
from assemble import load_kan, assemble, print_report
import config


def run_pipeline(t, states, variable_names, n_vars,
                 pretrained_model_path=None, pretrained_pysr_paths=None,
                 hidden=10, hybrid=False,
                 n_epochs=config.TRAIN_EPOCHS, lr=config.TRAIN_LR,
                 kan_seed=config.KAN_SEED,
                 windows=None, max_complexity=config.MAX_COMPLEXITY,
                 ground_truth_jacobian=None):
    results = {}

    # 1. Encode
    print("Step 1: Encoding data...")
    enc = Encoder()
    t_enc, s_enc = enc.fit_transform(t, states)
    results.update(encoder=enc, t_enc=t_enc, states_enc=s_enc)

    # 2. KAN
    if pretrained_model_path:
        print(f"Step 2: Loading KAN from {pretrained_model_path}")
        model = load_kan(pretrained_model_path, n_vars, hidden, hybrid)
    else:
        print(f"Step 2: Training KAN-ODE (seed={kan_seed})...")
        torch.manual_seed(kan_seed)
        model = KANODE(n_vars=n_vars, hidden=hidden, hybrid=hybrid)
        x0 = torch.tensor(s_enc[0], dtype=torch.float32).unsqueeze(0)
        t_t = torch.tensor(t_enc, dtype=torch.float32)
        model, _ = train_kan_ode(model, x0, t_t, s_enc, n_epochs=n_epochs, lr=lr)
    results['kan_model'] = model

    # 4. PySR
    if not pretrained_pysr_paths:
        raise ValueError("pretrained_pysr_paths is required: fit PySR models "
                         "first and pass {varname: path}.")
    print("Step 4: Loading PySR models...")
    pysr_models = {}
    for name in variable_names:
        with open(pretrained_pysr_paths[name], 'rb') as f:
            pysr_models[name] = pickle.load(f)
    results['pysr_models'] = pysr_models

    # 5. Equation selection
    print("Step 5: Logic-guided equation selection (benchmark preset)...")
    equations, sel_reports = {}, {}
    for i, name in enumerate(variable_names):
        eq, report = select_equation(pysr_models[name], name, i, variable_names,
                                     'benchmark', max_complexity=max_complexity)
        equations[name] = eq
        sel_reports[name] = report
        checks = ' '.join(f"{'✓' if v else '✗'}{k}"
                          for k, v in report['checks'].items() if v is not None)
        print(f"  {name}: {eq}  [c={report['complexity']}, q={report['quality']}] {checks}")
    results.update(equations=equations, selection_reports=sel_reports)

    # 3, 6-13. Jacobians, classification, phases, verdicts, ground truth
    results.update(assemble(model, states, s_enc, equations, sel_reports,
                            variable_names, windows=windows, t=t,
                            ground_truth_jacobian=ground_truth_jacobian))

    print_report(results, variable_names)
    return results
