"""
Optimal causation entropy (oCSE; Sun, Taylor & Bollt 2015) applied to the
derivative target of an ODE pipeline.

Instead of lagged x_i(t+1), the target is the finite-difference derivative
dx_i/dt(t) (same target PySR fits), and candidate drivers are x_j(t) at the
same time. The oCSE parent set of dx_i/dt is then the set of variables f_i
depends on — i.e. the DIRECT hypothesis, estimated model-free.

Estimator: KSG / Frenzel-Pompe kNN conditional mutual information.
Significance: surrogate test on the candidate driver. iid shuffling is wrong
for smooth deterministic trajectories (it destroys autocorrelation); default
is AAFT (amplitude-adjusted Fourier transform) which preserves the amplitude
distribution and the linear autocorrelation of x_j.

Reported diagnostic only — does not alter arbiter verdicts.
"""
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import digamma


# ── kNN (C)MI ──────────────────────────────────────────────────────────

def _standardize(a):
    a = np.asarray(a, dtype=float)
    if a.ndim == 1:
        a = a[:, None]
    mu = a.mean(0)
    sd = a.std(0)
    sd[sd < 1e-12] = 1.0
    return (a - mu) / sd


def _count_within(tree, pts, r):
    """Number of points strictly within Chebyshev radius r (excluding self)."""
    # query_ball_point with p=inf is inclusive; subtract eps for strictness
    counts = tree.query_ball_point(pts, r=r - 1e-12, p=np.inf, return_length=True)
    return np.asarray(counts) - 1


def cmi_ksg(x, y, z=None, k=5, rng=None):
    """
    I(X;Y|Z) via Frenzel–Pompe (KSG-1 style), Chebyshev metric.
    x, y: (N,) or (N,d); z: (N,dz) or None → plain KSG MI.
    Tiny jitter breaks ties on smooth data.
    """
    rng = np.random.default_rng(0) if rng is None else rng
    X = _standardize(x)
    Y = _standardize(y)
    N = X.shape[0]
    jit = 1e-10
    X = X + jit * rng.standard_normal(X.shape)
    Y = Y + jit * rng.standard_normal(Y.shape)

    if z is None or (hasattr(z, 'shape') and z.shape[1] == 0):
        XY = np.hstack([X, Y])
        tree_xy = cKDTree(XY)
        # k-th neighbour distance in joint space (exclude self → k+1)
        d, _ = tree_xy.query(XY, k=k + 1, p=np.inf)
        eps = d[:, -1]
        nx = _count_within(cKDTree(X), X, eps)
        ny = _count_within(cKDTree(Y), Y, eps)
        return float(digamma(k) + digamma(N)
                     - np.mean(digamma(nx + 1) + digamma(ny + 1)))

    Z = _standardize(z) + jit * rng.standard_normal((N, np.atleast_2d(z).shape[-1]
                                                       if np.asarray(z).ndim > 1 else 1))
    XYZ = np.hstack([X, Y, Z])
    XZ = np.hstack([X, Z])
    YZ = np.hstack([Y, Z])
    d, _ = cKDTree(XYZ).query(XYZ, k=k + 1, p=np.inf)
    eps = d[:, -1]
    nxz = _count_within(cKDTree(XZ), XZ, eps)
    nyz = _count_within(cKDTree(YZ), YZ, eps)
    nz = _count_within(cKDTree(Z), Z, eps)
    val = digamma(k) - np.mean(digamma(nxz + 1) + digamma(nyz + 1) - digamma(nz + 1))
    return float(val)


# ── Surrogates ─────────────────────────────────────────────────────────

def aaft_surrogate(x, rng):
    """Amplitude-adjusted Fourier-transform surrogate of a 1-D series."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    # 1. gaussianize by rank
    g = rng.standard_normal(n)
    g_sorted = np.sort(g)
    ranks = np.argsort(np.argsort(x))
    y = g_sorted[ranks]
    # 2. phase-randomize y
    Y = np.fft.rfft(y)
    phases = rng.uniform(0, 2 * np.pi, len(Y))
    phases[0] = 0.0
    if n % 2 == 0:
        phases[-1] = 0.0
    Ys = np.abs(Y) * np.exp(1j * phases)
    ys = np.fft.irfft(Ys, n=n)
    # 3. rescale back to original amplitude distribution
    x_sorted = np.sort(x)
    ranks_s = np.argsort(np.argsort(ys))
    return x_sorted[ranks_s]


def shuffle_surrogate(x, rng):
    return rng.permutation(np.asarray(x, dtype=float))


def local_permutation_surrogate(x, rng, cond=None, k_perm=5):
    """
    Conditional surrogate (Runge 2018 style): permute x_j only among samples
    whose conditioning vectors Z are nearest neighbours, so the x_j–Z
    dependence is preserved and only the x_j–target link (given Z) is broken.
    Falls back to AAFT when there is no conditioning set.
    """
    x = np.asarray(x, dtype=float)
    if cond is None:
        return aaft_surrogate(x, rng)
    Z = _standardize(cond)
    n = len(x)
    tree = cKDTree(Z)
    _, nbrs = tree.query(Z, k=min(k_perm + 1, n), p=np.inf)
    out = x.copy()
    used = np.zeros(n, dtype=bool)
    order = rng.permutation(n)
    for i in order:
        cands = [m for m in nbrs[i] if not used[m]]
        if not cands:
            cands = list(nbrs[i])
        j = rng.choice(cands)
        out[i] = x[j]
        used[j] = True
    return out


SURROGATES = {'aaft': aaft_surrogate, 'shuffle': shuffle_surrogate,
              'local': local_permutation_surrogate}


def surrogate_pvalue(target, cand, cond, k, n_surr, rng, surrogate='aaft'):
    """p = P(CMI_surr >= CMI_obs) under surrogates of the *candidate* driver."""
    obs = cmi_ksg(target, cand, cond, k=k, rng=rng)
    surr = np.empty(n_surr)
    for s in range(n_surr):
        if surrogate == 'local':
            xs = local_permutation_surrogate(cand, rng, cond)
        else:
            xs = SURROGATES[surrogate](cand, rng)
        surr[s] = cmi_ksg(target, xs, cond, k=k, rng=rng)
    p = float((np.sum(surr >= obs) + 1) / (n_surr + 1))
    return obs, p, surr


# ── oCSE on derivative target ─────────────────────────────────────────

def finite_differences(t, states):
    """Same convention as symbolic_regr.finite_differences (no PySR import)."""
    dt = np.diff(t, axis=0)
    return states[:-1], np.diff(states, axis=0) / dt[:, None]


def derivative_target(t, states, deriv='forward', true_rhs=None):
    """
    (X, dX) pairs for the oCSE target.
      forward : PySR convention (X = states[:-1]); O(dt) truncation error that
                carries second-order dynamics (e.g. P̈ depends on Ṁ → R).
      central : np.gradient, O(dt²); X = states.
      oracle  : analytic RHS evaluated on states (control: no FD error at all).
    """
    if deriv == 'forward':
        return finite_differences(t, states)
    if deriv == 'central':
        dX = np.gradient(states, t, axis=0)
        return states, dX
    if deriv == 'oracle':
        if true_rhs is None:
            raise ValueError("oracle target needs true_rhs(states)")
        return states, np.asarray(true_rhs(states), dtype=float)
    raise ValueError(deriv)


def ocse_parents(X, y, k=5, alpha=0.05, n_surr=200, surrogate='aaft',
                 include=None, seed=0, verbose=False, label=''):
    """
    Greedy forward (aggregative) + backward (progressive) oCSE for one target.

    X: (N, n) candidate drivers at time t; y: (N,) target dx_i/dt at t.
    Returns dict(parents=sorted list, cmi={j: val}, pval={j: p}, trace=[...]).
    """
    rng = np.random.default_rng(seed)
    n = X.shape[1]
    cands = list(range(n)) if include is None else list(include)
    S = []
    trace = []
    cmi_rec, p_rec = {}, {}

    # forward
    while cands:
        best_j, best_val = None, -np.inf
        for j in cands:
            cond = X[:, S] if S else None
            v = cmi_ksg(y, X[:, j], cond, k=k, rng=rng)
            if v > best_val:
                best_j, best_val = j, v
        cond = X[:, S] if S else None
        obs, p, _ = surrogate_pvalue(y, X[:, best_j], cond, k, n_surr, rng, surrogate)
        trace.append(('fwd', best_j, obs, p, list(S)))
        if verbose:
            print(f"    {label} fwd j={best_j} cmi={obs:.4f} p={p:.3f} S={S}")
        if p <= alpha:
            S.append(best_j)
            cands.remove(best_j)
        else:
            break

    # backward
    changed = True
    while changed and S:
        changed = False
        for j in list(S):
            rest = [s for s in S if s != j]
            cond = X[:, rest] if rest else None
            obs, p, _ = surrogate_pvalue(y, X[:, j], cond, k, n_surr, rng, surrogate)
            trace.append(('bwd', j, obs, p, rest))
            cmi_rec[j], p_rec[j] = obs, p
            if verbose:
                print(f"    {label} bwd j={j} cmi={obs:.4f} p={p:.3f} cond={rest}")
            if p > alpha:
                S.remove(j)
                changed = True
                break

    return {'parents': sorted(S), 'cmi': cmi_rec, 'pval': p_rec, 'trace': trace}


def ocse_adjacency(t, states, k=5, alpha=0.05, n_surr=200, surrogate='aaft',
                   seed=0, verbose=False, var_names=None,
                   deriv='forward', true_rhs=None):
    """
    Full oCSE skeleton on derivative targets.
    Returns A (n,n) bool with A[i,j] = x_j is an oCSE parent of dx_i/dt,
    plus per-target details.
    """
    X, dX = derivative_target(t, states, deriv, true_rhs)
    n = states.shape[1]
    A = np.zeros((n, n), dtype=bool)
    details = {}
    for i in range(n):
        lab = var_names[i] if var_names else f'x{i}'
        r = ocse_parents(X, dX[:, i], k=k, alpha=alpha, n_surr=n_surr,
                         surrogate=surrogate, seed=seed + i,
                         verbose=verbose, label=lab)
        for j in r['parents']:
            A[i, j] = True
        details[i] = r
    return A, details


def pairwise_cmi_table(t, states, k=5, seed=0, deriv='forward', true_rhs=None):
    """
    Diagnostic: for every (i,j), CMI(dx_i/dt ; x_j | all other x) — fully
    conditioned, no greedy selection. Useful to show e.g. P←R ≈ 0.
    """
    X, dX = derivative_target(t, states, deriv, true_rhs)
    n = states.shape[1]
    rng = np.random.default_rng(seed)
    C = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            others = [m for m in range(n) if m != j]
            C[i, j] = cmi_ksg(dX[:, i], X[:, j], X[:, others], k=k, rng=rng)
    return C
