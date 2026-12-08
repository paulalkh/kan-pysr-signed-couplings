# Lorenz-96 held-out spec (frozen before any L96 compute)

timestamp_utc: 2026-12-03T22:12:00Z
git_commit: 074cfb6babba322e53e7d2b65926d64062d2e280
status: post-hoc diagnostic; held-out; report separately from the five-system pool

This is not the V3 policy-holdout (that used n_vars=5). This spec is frozen
for the paper1-segment-euler pipeline as a scalability / discrimination test.
No threshold adjustment. No architecture change. No operator-library change.

## Dynamics
n_vars: 8
forcing F: 8.0
RHS: dx_i/dt = (x_{i+1} - x_{i-2}) x_{i-1} - x_i + F  (indices mod 8)
true structural skeleton: 4n = 32 couplings (self, i+1, i-1, i-2 per node)
integrator: SciPy solve_ivp DOP853, rtol=1e-10, atol=1e-10
burn_in: 20.0
duration: 10.0
n_points: 1000
IC: x_i = F, x_0 += 0.01
variable names: x0..x7
generator: v3.benchmarks.generate_lorenz96_data / lorenz96_ground_truth_jacobian

## Noise
5% additive: frac * states.std(0) * N(0,1), obs_seed 0
clean: obs_seed unused

## Pipeline (frozen paper1-segment-euler; no retune)
PySR seed: 1000
KAN seed: 0
hidden: 20
grid 5, spline order 3
Euler, segments len 20 stride 2, 5000 epochs, lr 0.01
operators: + - * / exp log
complexity cutoff 15
selection: benchmark priors ON (has_self, zero_stable, non_negative)
dead zone 5%, SIGN_AGREE_MIN=0.5, SIGN_CONFLICT_MAX=0.3, ABSENT_FRACTION=0.5
scoring: structural max|J|>1e-12; DIRECT or DIRECT_WEAK
rules: A, B@0.5, D, F, G
derivative estimator: forward finite differences (frozen)

## What is not allowed after seeing results
- changing n_vars, F, duration, n_points, noise recipe
- changing arbiter thresholds or KAN architecture
- adding operators to accommodate the quadratic advection term
If the frozen pipeline cannot handle L96, that is the result.
