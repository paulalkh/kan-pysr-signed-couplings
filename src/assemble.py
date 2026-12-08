"""
Shared downstream pipeline: everything after equation selection.

Given a trained KAN and the selected equations, compute both Jacobians,
compare signs, classify couplings (globally and per phase), build the
dynamic SD graphs, run the behavioral check, and assign verdicts.
Optionally score the verdicts against a ground-truth Jacobian.

Used by run_pipeline (benchmarks), run_pipeline_w3 and runners/run_world3.py.
Imports torch but never PySR (juliacall conflicts with torch in one process).

KAN Jacobian is in normalized space; equation Jacobian in original units.
Only signs are compared (scale-invariant).
"""
from collections import Counter

import numpy as np
import torch

from encoder import compute_data_properties
from kan_ode import KANODE
from sd_diagram import (build_sd_graph, classify_couplings, print_sd_graph,
                        compare_sd_graphs, build_dynamic_sd_graph)
from jacobian import compute_kan_jacobian, compute_equation_jacobian_numerical
from phase_transitions import (extract_sign_trajectories, compare_sign_trajectories,
                               window_sign_summary, detect_phase_boundaries)
from logic import check_behavioral_consistency
from arbiter import VERDICTS, compute_verdicts
from knockout import run_knockouts
import config

DIRECT_VERDICTS = ('DIRECT', 'DIRECT_WEAK')


def load_kan(path, n_vars, hidden, hybrid=False):
    model = KANODE(n_vars=n_vars, hidden=hidden, hybrid=hybrid)
    model.load_state_dict(torch.load(str(path), map_location='cpu'))
    model.eval()
    return model


def assemble(kan_model, states, states_enc, equations, selection_reports,
             variable_names, windows=None, ground_truth_jacobian=None, t=None,
             run_knockout=True, knockout_horizon='full', knockout_t_lyap=None):
    """
    states      : raw trajectories (T, n), used for the equation Jacobian
    states_enc  : the same trajectories after Encoder.fit_transform
    windows     : {name: (start, end)}; auto-detected from KAN sign flips if None
    t           : time grid for knockout integration (defaults to 0..T-1)
    run_knockout: if True, attach counterfactual term-knockout labels
    Returns a results dict (keys match the saved pipeline pickles).
    """
    results = {}
    if t is None:
        t = np.arange(len(states), dtype=float)

    # 3. KAN Jacobian
    print("Step 3: KAN Jacobian...")
    kan_jac, kan_signs = compute_kan_jacobian(kan_model, states_enc, len(states_enc))
    kan_sign_traj = extract_sign_trajectories(kan_jac)
    results.update(kan_jac=kan_jac, kan_signs=kan_signs, kan_sign_traj=kan_sign_traj)

    # 6. SD graph
    print("Step 6: SD graph...")
    results['sd_graph'] = build_sd_graph(variable_names, equations)

    # 7. Equation Jacobian
    print("Step 7: Equation Jacobian (numerical)...")
    eq_jac = compute_equation_jacobian_numerical(equations, variable_names, states)
    results['eq_jac'] = eq_jac

    # 8. Sign comparison
    print("Step 8: Sign comparison (KAN vs equation)...")
    sign_comp = compare_sign_trajectories(kan_sign_traj, eq_jac)
    results['sign_comparison'] = sign_comp

    # 9. Classification
    print("Step 9: Coupling classification...")
    cl = classify_couplings(kan_signs, equations, variable_names)
    results['classifications'] = cl

    # 10. Phase analysis
    print("Step 10: Phase analysis...")
    windows, w_cl, w_counts, phase_extras = _phase_analysis(
        kan_sign_traj, equations, variable_names, windows)
    results.update(phase_extras)
    results.update(windows=windows, window_cl=w_cl, window_counts=w_counts)
    w_order = list(windows)

    # 10b. Dynamic SD graphs
    print("Step 10b: Dynamic SD graphs...")
    kan_sd_full = build_dynamic_sd_graph(kan_sign_traj, variable_names)
    results['kan_sd_full'] = kan_sd_full
    results['kan_sd_per_phase'] = {
        wn: build_dynamic_sd_graph(kan_sign_traj, variable_names, window=(s, e))
        for wn, (s, e) in windows.items()
    }

    # 11. Behavioral consistency
    print("Step 11: Behavioral consistency...")
    data_props = compute_data_properties(states, variable_names)
    results['data_properties'] = data_props
    results['behavioral_check'] = check_behavioral_consistency(
        kan_sd_full, data_props, variable_names)

    # 12. Verdicts
    print("Step 12: Verdicts...")
    verdicts = compute_verdicts(cl, w_cl, selection_reports, variable_names,
                                w_order, sign_comp,
                                states=states, windows=windows)
    results['verdicts'] = verdicts

    # 12b. Counterfactual knockout (stretch; stronger than collinearity flag)
    if run_knockout:
        print("Step 12b: Counterfactual knockout...")
        run_knockouts(equations, variable_names, t, states, verdicts,
                      horizon=knockout_horizon, t_lyap=knockout_t_lyap)

    # 13. Ground truth
    if ground_truth_jacobian is not None:
        print("Step 13: Ground truth comparison...")
        results.update(evaluate_ground_truth(verdicts, ground_truth_jacobian))

    return results


def _phase_analysis(kan_sign_traj, equations, variable_names, windows):
    extras = {}
    if windows is None:
        windows, change_rate, smoothed_rate = detect_phase_boundaries(kan_sign_traj)
        extras.update(change_rate=change_rate, smoothed_rate=smoothed_rate)
        print(f"  Auto-detected phases: {windows}")

    w_cl, w_counts = {}, {}
    for wn, (s, e) in windows.items():
        wc = classify_couplings(window_sign_summary(kan_sign_traj, s, e),
                                equations, variable_names)
        w_cl[wn] = wc
        w_counts[wn] = Counter(v['category'] for v in wc.values())

    def _sig(wc):
        return tuple(sorted((k, v['category']) for k, v in wc.items()))

    # Merge consecutive windows that share the same structural signature
    # (otherwise a high peak cap yields many cuts that are not real regime changes).
    ordered = list(windows.items())
    merged_w, merged_cl, merged_counts = {}, {}, {}
    phase_i = 1
    cur_name, (cur_s, cur_e) = ordered[0]
    cur_sig = _sig(w_cl[cur_name])
    for wn, (s, e) in ordered[1:]:
        sig = _sig(w_cl[wn])
        if sig == cur_sig:
            cur_e = e
        else:
            key = f'phase_{phase_i}'
            merged_w[key] = (cur_s, cur_e)
            merged_cl[key] = w_cl[cur_name]
            merged_counts[key] = w_counts[cur_name]
            phase_i += 1
            cur_name, cur_s, cur_e, cur_sig = wn, s, e, sig
    key = f'phase_{phase_i}'
    merged_w[key] = (cur_s, cur_e)
    merged_cl[key] = w_cl[cur_name]
    merged_counts[key] = w_counts[cur_name]
    windows, w_cl, w_counts = merged_w, merged_cl, merged_counts

    signatures = {_sig(wc) for wc in w_cl.values()}
    if len(signatures) == 1:
        first = next(iter(windows))
        windows = {'full': (0, kan_sign_traj.shape[0])}
        w_cl, w_counts = {'full': w_cl[first]}, {'full': w_counts[first]}
        print("  Structurally stationary — phases collapsed.")
    else:
        print(f"  {len(windows)} structural phases after merging identical neighbours "
              f"({len(signatures)} distinct signatures).")
    return windows, w_cl, w_counts, extras


def evaluate_ground_truth(verdicts, gt_jacobian):
    """
    Mark each verdict with gt_real (GT sign nonzero in more than
    config.GT_REAL_FRACTION of timesteps) and score
    DIRECT/DIRECT_WEAK as positive predictions. Mutates verdicts in place.
    """
    gt_signs = extract_sign_trajectories(gt_jacobian)
    for (i, j), v in verdicts.items():
        v['gt_real'] = float(np.mean(gt_signs[:, i, j] != 0)) > config.GT_REAL_FRACTION

    direct = [v for v in verdicts.values() if v['verdict'] in DIRECT_VERDICTS]
    tp = sum(1 for v in direct if v['gt_real'])
    fp = len(direct) - tp
    fn = sum(1 for v in verdicts.values()
             if v['gt_real'] and v['verdict'] not in DIRECT_VERDICTS)
    gt_eval = {'tp': tp, 'fp': fp, 'fn': fn,
               'precision': tp / (tp + fp) if tp + fp else 0,
               'recall': tp / (tp + fn) if tp + fn else 0}

    verdict_stats = {}
    for v in verdicts.values():
        s = verdict_stats.setdefault(v['verdict'], {'count': 0, 'real': 0})
        s['count'] += 1
        s['real'] += int(v['gt_real'])
    return {'gt_eval': gt_eval, 'verdict_stats': verdict_stats}


def print_report(r, vn, title="STRUCTURAL AUDIT"):
    n = len(vn)
    w_order = list(r['windows'])
    print("\n" + "=" * 95)
    print(title)
    print("=" * 95)

    print("\nEQUATIONS:")
    for name in vn:
        sr = r['selection_reports'][name]
        print(f"  d_{name}/dt = {r['equations'][name]}")
        if 'best_origin' in r:
            o = r['best_origin'][name]
            print(f"    [seed={o['seed']} idx={o['idx']} c={sr['complexity']} "
                  f"loss={sr['loss']:.2e} quality={sr['quality']}]")
        else:
            print(f"    [c={sr['complexity']}, score={sr['score']:.3f}, "
                  f"loss={sr['loss']:.2e}, quality={sr['quality']}]")

    print("\nDATA:")
    for name, p in r['data_properties'].items():
        beh = ('monotonic↓' if p['monotonic_decrease'] else
               'monotonic↑' if p['monotonic_increase'] else
               'oscillates' if p['oscillates'] else 'non-monotonic')
        print(f"  {name}: {beh}, [{p['min']:.2e}, {p['max']:.2e}]")

    print("\nBEHAVIORAL CONSISTENCY:")
    for f in r['behavioral_check']:
        status = '✓' if f['consistent'] else '✗'
        print(f"  {status} {f['variable']}: {f['behavior']}"
              + (f" (negative loop: {'found' if f.get('has_required_loop') else 'MISSING'})"
                 if f['behavior'] == 'oscillates' else ''))

    print("\nPHASE ANALYSIS:")
    print(f"  {'Window':<15s} {'Direct':>7s} {'Indirect':>7s} {'Unresolved':>7s} {'Absent':>7s}")
    for w in w_order:
        c = r['window_counts'][w]
        print(f"  {w:<15s} {c['direct']:>7d} {c['indirect']:>7d} "
              f"{c['unresolved']:>7d} {c['absent']:>7d}")

    print_sd_graph(r['kan_sd_full'], "DYNAMIC SD GRAPH (full trajectory)")
    compare_sd_graphs([r['kan_sd_per_phase'][w] for w in w_order], w_order)

    print("\nVERDICTS:")
    print("  (graded evidence: Agr%=KAN–eq sign agreement; Id?=not_identifiable; "
          "KO=knockout label + effect size — no combined score)")
    header = (f"  {'Coupling':<18s} {'Verdict':<14s} {'KAN':<8s} {'EQ':<8s} "
              f"{'Agr%':>5s} {'Id?':>4s} {'KO':<12s} {'Δtraj':>6s} ")
    for w in w_order:
        header += f"{w:<12s} "
    header += "Path"
    print(header)
    print("  " + "-" * (80 + 13 * len(w_order)))
    for i in range(n):
        for j in range(n):
            v = r['verdicts'][(i, j)]
            label = f"{vn[i]}←{vn[j]}"
            agr = f"{v.get('sign_agreement', 0)*100:.0f}%" if 'sign_agreement' in v else "—"
            eid = 'Y' if v.get('not_identifiable_any') else ('—' if 'not_identifiable_any' not in v else 'n')
            ko = v.get('knockout') or '—'
            ke = v.get('knockout_effect')
            dtraj = f"{ke:.0%}" if isinstance(ke, (int, float)) else "—"
            ej = r['eq_jac'][:, i, j]
            ep, en = np.sum(ej > 0), np.sum(ej < 0)
            tot = len(ej)
            maj = config.SIGN_FRACTION
            es = ('pos' if ep / tot > maj else 'neg' if en / tot > maj else
                  'zero' if np.sum(np.abs(ej) < 1e-10) / tot > maj else 'cond')
            phases = ' '.join(f"{v['phases'][w]:<12s}" for w in w_order)
            path = v['path_str'] or '—'
            gt = ''
            if 'gt_real' in v:
                gt = ' [REAL]' if v['gt_real'] else ' [zero]'
            print(f"  {label:<18s} {v['verdict']:<14s} {v['kan_sign']:<8s} "
                  f"{es:<8s} {agr:>5s} {eid:>4s} {ko:<12s} {dtraj:>6s} "
                  f"{phases}{path}{gt}")

    vc = Counter(v['verdict'] for v in r['verdicts'].values())
    print("\nSUMMARY: ", end='')
    for vt in VERDICTS:
        if vc[vt]:
            print(f"{vt}={vc[vt]} ", end='')
    print()

    if 'verdict_stats' in r:
        print("\nPER-VERDICT GROUND-TRUTH REAL FRACTION:")
        for vt, s in sorted(r['verdict_stats'].items()):
            frac = s['real'] / s['count'] if s['count'] else 0
            print(f"  {vt:<14s} {s['real']}/{s['count']} real ({frac:.0%})")

    if 'gt_eval' in r:
        g = r['gt_eval']
        print(f"\nGROUND TRUTH: Precision={g['precision']:.0%} Recall={g['recall']:.0%} "
              f"(TP={g['tp']} FP={g['fp']} FN={g['fn']})")

    dis = [(k, v) for k, v in r['verdicts'].items()
           if v['verdict'] in ('UNRESOLVED', 'INDIRECT', 'EMERGES')]
    if dis:
        print("\nDISAGREEMENTS:")
        for (i, j), v in dis:
            label = f"{vn[i]}←{vn[j]}"
            if v['verdict'] == 'UNRESOLVED':
                print(f"  {label:<18s} UNEXPLAINED")
            elif v['verdict'] == 'INDIRECT':
                print(f"  {label:<18s} via {v['path_str']}")
            elif v['verdict'] == 'EMERGES':
                print(f"  {label:<18s} PHASE-DEPENDENT")

    print("\nNote: KAN Jacobian in normalized space; equations in original units. "
          "Signs are scale-invariant.")
