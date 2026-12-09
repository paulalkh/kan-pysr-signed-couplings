import numpy as np
from scipy.integrate import solve_ivp

#########################################################################################################
'''All benchmark generators '''
#########################################################################################################

def lotka_volterra(t, y, alpha, beta, delta, gamma):
    x, y_pred = y
    dxdt = alpha * x - beta * x * y_pred
    dydt = delta * x * y_pred - gamma * y_pred
    return [dxdt, dydt]


def generate_lv_data(alpha=1.5, beta=1.0, delta=1.0, gamma=3.0,
                     x0=1.0, y0=1.0, t_start=0, t_end=14,
                     n_points=141, noise_std=0.0):

    t_span = (t_start, t_end)
    t_eval = np.linspace(t_start, t_end, n_points)
    y0_vec = [x0, y0]
    
    data = solve_ivp(lotka_volterra, t_span, y0_vec,
                    args=(alpha, beta, delta, gamma),
                    t_eval=t_eval, method='RK45',
                    rtol=1e-8, atol=1e-8)
    
    states = data.y.T  # shape (n_points, 2)
    
    if noise_std > 0:
        states = states + np.random.normal(0, noise_std, states.shape)
        states = np.clip(states, 0, None)  # populations can't go negative
    
    return data.t, states


#########################################################################################################

def sir(t, y, beta, gamma, N = 1000):
    S, I, R = y
    dSdt = -beta * S * I / N
    dIdt = beta * S * I / N - gamma * I
    dRdt = gamma * I
    return [dSdt, dIdt, dRdt]

# population
# susceptible, infected, recovered
# beta = contact rate
# gamma = mean recovery rate

def generate_sir_data(N=1000, beta = 0.4, gamma = 0.1, x0=999, y0=1, z0=0, t_start=0, t_end=50, n_points=200, noise_std=0.0):
    
    t_span = (t_start, t_end)
    t_eval = np.linspace(t_start, t_end, n_points)
    y0_vec = [x0,y0,z0]

    data = solve_ivp(sir, t_span, y0_vec,
                    args=(beta, gamma, N),
                    t_eval=t_eval, method='RK45',
                    rtol=1e-8, atol=1e-8)

    states = data.y.T  # shape (n_points, 2)
    
    if noise_std > 0:
        states = states + np.random.normal(0, noise_std, states.shape)
        states = np.clip(states, 0, None)  # populations can't go negative
    
    return data.t, states

def goodwin_hill(t, y, a, b, c, d, e, f, K, n):
    M, P, R = y
    dMdt = a / (K**n + R**n) - b * M
    dPdt = c * M - d * P
    dRdt = e * P - f * R
    return [dMdt, dPdt, dRdt]

def generate_goodwin_hill_data(a=1.0, b=0.1, c=0.5, d=0.1, e=0.5, f=0.1,
                                K=1.0, n=10, M0=0.5, P0=0.5, R0=0.5,
                                t_start=0, t_end=100, n_points=200,
                                noise_std=0.0):
    data = solve_ivp(goodwin_hill, (t_start, t_end), [M0, P0, R0],
                     args=(a, b, c, d, e, f, K, n),
                     t_eval=np.linspace(t_start, t_end, n_points),
                     method='RK45', rtol=1e-10, atol=1e-10)
    states = data.y.T
    if noise_std > 0:
        states = states + np.random.normal(0, noise_std, states.shape)
        states = np.clip(states, 0, None)
    return data.t, states

#########################################################################################################
# Chaotic benchmarks. Integrated through a burn-in so the kept window
# lies on the attractor.

def lorenz(t, y, sigma, rho, beta):
    x, yy, z = y
    return [sigma * (yy - x), x * (rho - z) - yy, x * yy - beta * z]


def generate_lorenz_data(sigma=10.0, rho=28.0, beta=8.0 / 3.0,
                         x0=-8.0, y0=7.0, z0=27.0,
                         t_burn=5.0, t_end=10.0, n_points=1000, noise_std=0.0):
    """Lorenz-63 on the attractor: t in [0, t_end] after a t_burn transient."""
    t_eval = np.linspace(0.0, t_end, n_points)
    data = solve_ivp(lorenz, (0.0, t_burn + t_end), [x0, y0, z0],
                     args=(sigma, rho, beta), t_eval=t_eval + t_burn,
                     method='DOP853', rtol=1e-10, atol=1e-10)
    states = data.y.T
    if noise_std > 0:
        states = states + np.random.normal(0, noise_std, states.shape)
    return t_eval, states


def rossler(t, y, a, b, c):
    x, yy, z = y
    return [-yy - z, x + a * yy, b + z * (x - c)]


def generate_rossler_data(a=0.2, b=0.2, c=5.7, x0=1.0, y0=1.0, z0=1.0,
                          t_burn=100.0, t_end=100.0, n_points=1000, noise_std=0.0):
    """Rössler on the attractor: t in [0, t_end] after a t_burn transient."""
    t_eval = np.linspace(0.0, t_end, n_points)
    data = solve_ivp(rossler, (0.0, t_burn + t_end), [x0, y0, z0],
                     args=(a, b, c), t_eval=t_eval + t_burn,
                     method='DOP853', rtol=1e-10, atol=1e-10)
    states = data.y.T
    if noise_std > 0:
        states = states + np.random.normal(0, noise_std, states.shape)
    return t_eval, states


def lorenz_ground_truth_jacobian(states_raw, sigma=10.0, rho=28.0, beta=8.0 / 3.0):
    n = len(states_raw)
    gt_jac = np.zeros((n, 3, 3))
    for k in range(n):
        x, y, z = states_raw[k]
        gt_jac[k] = [
            [-sigma,   sigma,  0.0],
            [rho - z,  -1.0,   -x],
            [y,        x,      -beta],
        ]
    return gt_jac


def rossler_ground_truth_jacobian(states_raw, a=0.2, b=0.2, c=5.7):
    n = len(states_raw)
    gt_jac = np.zeros((n, 3, 3))
    for k in range(n):
        x, y, z = states_raw[k]
        gt_jac[k] = [
            [0.0, -1.0, -1.0],
            [1.0,  a,    0.0],
            [z,    0.0,  x - c],
        ]
    return gt_jac


#########################################################################################################


def lv_ground_truth_jacobian(states_raw, alpha=1.5, beta=1.0, delta=1.0, gamma=3.0):
    n = len(states_raw)
    gt_jac = np.zeros((n, 2, 2))
    for t_idx in range(n):
        x, z = states_raw[t_idx]
        gt_jac[t_idx] = [
            [alpha - beta*z,  -beta*x],
            [delta*z,          delta*x - gamma]
        ]
    return gt_jac

def sir_ground_truth_jacobian(states_raw, beta=0.4, gamma=0.1, N=1000):
    n = len(states_raw)
    gt_jac = np.zeros((n, 3, 3))
    for t_idx in range(n):
        S, I, R = states_raw[t_idx]
        gt_jac[t_idx] = [
            [-beta*I/N,   -beta*S/N,  0],
            [ beta*I/N,    beta*S/N - gamma,  0],
            [0,            gamma,      0]
        ]
    return gt_jac

def goodwin_hill_ground_truth_jacobian(states_raw, a=1.0, b=0.1, c=0.5, d=0.1,
                                        e=0.5, f=0.1, K=1.0, n=10):
    n_pts = len(states_raw)
    gt_jac = np.zeros((n_pts, 3, 3))
    for t_idx in range(n_pts):
        M, P, R = states_raw[t_idx]
        denom = (K**n + R**n)
        hill_deriv = -n * K**n * R**(n-1) / denom**2
        gt_jac[t_idx] = [
            [-b,   0,    a*hill_deriv],
            [c,   -d,    0],
            [0,    e,   -f]
        ]
    return gt_jac


def lorenz96_rhs(t, state, forcing=8.0):
    del t
    state = np.asarray(state)
    n_vars = state.size
    return np.array([
        (state[(i + 1) % n_vars] - state[(i - 2) % n_vars]) * state[(i - 1) % n_vars]
        - state[i] + forcing
        for i in range(n_vars)
    ])


def generate_lorenz96_data(n_vars=8, forcing=8.0, burn_in=20.0, duration=10.0,
                           n_points=1000):
    """Held-out Lorenz-96 (paper spec: n_vars=8, F=8, burn-in 20, duration 10)."""
    initial = np.full(n_vars, forcing, dtype=float)
    initial[0] += 0.01
    retained_t = np.linspace(0.0, duration, n_points)
    result = solve_ivp(
        lorenz96_rhs,
        (0.0, burn_in + duration),
        initial,
        args=(forcing,),
        t_eval=retained_t + burn_in,
        method='DOP853',
        rtol=1e-10,
        atol=1e-10,
    )
    if not result.success:
        raise RuntimeError(result.message)
    return retained_t, result.y.T


def lorenz96_ground_truth_jacobian(states):
    states = np.asarray(states)
    n_steps, n_vars = states.shape
    jacobian = np.zeros((n_steps, n_vars, n_vars), dtype=float)
    for i in range(n_vars):
        jacobian[:, i, i] = -1.0
        jacobian[:, i, (i + 1) % n_vars] = states[:, (i - 1) % n_vars]
        jacobian[:, i, (i - 2) % n_vars] = -states[:, (i - 1) % n_vars]
        jacobian[:, i, (i - 1) % n_vars] = (
            states[:, (i + 1) % n_vars] - states[:, (i - 2) % n_vars]
        )
    return jacobian