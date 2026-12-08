# arbiter.py
import numpy as np

import config

VERDICTS = ('DIRECT', 'DIRECT_WEAK', 'INDIRECT', 'UNRESOLVED',
            'EMERGES', 'FADES', 'ABSENT')

# Pickles written before the cleanup (including the locked thesis results)
# use the old name for Unresolved.
_RENAMED = {'SPURIOUS': 'UNRESOLVED', 'spurious': 'unresolved'}


def identifiability_flags(states, windows, var_names, collinear_r=None):
    """Per (i,j) and phase: True if source x_j is nearly collinear with another stock.

    Cheap necessary-condition check for correlational couplings (e.g. nr/pp):
    if x_j has |corr| > collinear_r with some other x_k in the phase window,
    the coupling is flagged not identifiable from this trajectory segment.
    """
    if collinear_r is None:
        collinear_r = config.COLLINEAR_R
    n = len(var_names)
    flags = {}
    for (i, j) in ((a, b) for a in range(n) for b in range(n)):
        flags[(i, j)] = {}
        for wname, (s, e) in windows.items():
            seg = np.asarray(states[s:e], dtype=float)
            if seg.shape[0] < 3:
                flags[(i, j)][wname] = False
                continue
            src = seg[:, j]
            if np.nanstd(src) < 1e-12:
                flags[(i, j)][wname] = True  # no variation → not identifiable
                continue
            bad = False
            for k in range(n):
                if k == j:
                    continue
                other = seg[:, k]
                if np.nanstd(other) < 1e-12:
                    continue
                r = np.corrcoef(src, other)[0, 1]
                if np.isfinite(r) and abs(r) >= collinear_r:
                    bad = True
                    break
            flags[(i, j)][wname] = bad
    return flags


def compute_verdicts(cl, w_cl, sel_reports, var_names, w_order, sign_comp=None,
                     states=None, windows=None,
                     sign_agree_min=None, sign_conflict_max=None):
    """Combine classification + phase analysis + sign comparison into verdicts.

    Phase 2: KAN–equation sign disagreement downgrades DIRECT/DIRECT_WEAK to
    UNRESOLVED. Collinearity of the source variable marks not_identifiable
    (cheap necessary condition for confounding; see knockout for a stronger test).
    """
    if sign_agree_min is None:
        sign_agree_min = config.SIGN_AGREE_MIN
    if sign_conflict_max is None:
        sign_conflict_max = config.SIGN_CONFLICT_MAX
    id_flags = None
    if states is not None and windows is not None:
        id_flags = identifiability_flags(states, windows, var_names)

    verdicts = {}
    for i in range(len(var_names)):
        for j in range(len(var_names)):
            hyp = cl[(i, j)]['category']
            phases = [w_cl[w][(i, j)]['category'] for w in w_order]

            if all(p == 'absent' for p in phases):
                v = 'ABSENT'
            elif phases[0] == 'absent' and phases[-1] != 'absent':
                v = 'EMERGES'
            elif phases[0] != 'absent' and phases[-1] == 'absent':
                v = 'FADES'
            elif hyp == 'direct' and sel_reports[var_names[i]]['quality'] == 'weak':
                v = 'DIRECT_WEAK'
            else:
                v = hyp.upper()

            sc = sign_comp.get((i, j)) if sign_comp else None
            sign_disagree = False
            if sc is not None and v in ('DIRECT', 'DIRECT_WEAK'):
                if (sc['agree'] < sign_agree_min
                        or sc.get('conflict', 0) > sign_conflict_max):
                    sign_disagree = True
                    v = 'UNRESOLVED'

            entry = {
                'verdict': v, 'hypothesis': hyp,
                'kan_sign': cl[(i, j)]['kan_sign'],
                'path_str': cl[(i, j)]['path_str'],
                'phases': dict(zip(w_order, phases)),
                'sign_disagree': sign_disagree,
            }
            if sc is not None:
                entry['sign_agreement'] = sc['agree']
                entry['sign_conflict'] = sc.get('conflict', 0.0)
            if id_flags is not None:
                per = id_flags[(i, j)]
                # Raw collinearity of source x_j (always recorded as diagnostic).
                # Paper-facing not_identifiable applies only when hyp=='direct':
                # PySR put x_j in f_i, so collinear regressors can fake a coefficient
                # (nr←pp). INDIRECT has no such term in f_i (mediated path only);
                # EMERGES/FADES/ABSENT are not trusted symbolic fits. Gating on
                # hyp (not verdict) keeps the flag on DIRECT downgraded to
                # UNRESOLVED by sign disagreement.
                entry['source_collinear'] = {
                    w: per.get(w, False) for w in w_order
                }
                entry['source_collinear_any'] = any(entry['source_collinear'].values())
                if hyp == 'direct':
                    entry['not_identifiable'] = dict(entry['source_collinear'])
                    entry['not_identifiable_any'] = entry['source_collinear_any']
                else:
                    entry['not_identifiable'] = {w: False for w in w_order}
                    entry['not_identifiable_any'] = False
            verdicts[(i, j)] = entry
    return verdicts


def upgrade_labels(results):
    """Rename old verdict/category labels in a loaded pipeline pickle, in place."""
    def r(x):
        return _RENAMED.get(x, x)

    for v in results.get('verdicts', {}).values():
        v['verdict'], v['hypothesis'] = r(v['verdict']), r(v['hypothesis'])
        v['phases'] = {w: r(p) for w, p in v['phases'].items()}
    for c in results.get('classifications', {}).values():
        c['category'] = r(c['category'])
    for wc in results.get('window_cl', {}).values():
        for c in wc.values():
            c['category'] = r(c['category'])
    for w, counts in results.get('window_counts', {}).items():
        results['window_counts'][w] = type(counts)({r(k): n for k, n in counts.items()})
    if 'verdict_stats' in results:
        results['verdict_stats'] = {r(k): s for k, s in results['verdict_stats'].items()}
    return results
