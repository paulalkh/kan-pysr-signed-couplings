# Paper tables (rebuilt from frozen CSVs)

status: post-hoc diagnostic. no new fits.
headline basis: clean, forward differences, unique-edge, majority >=13/25,
SIR excluded, 24 true couplings. labels: target←source.
sources: stage3d/edges_long.csv (headline clean/5%), overnight/jobB (estimators),
prior_off/edges_long.csv, overnight/jobA (obs 1-4, one PySR seed), lorenz96.

## Integrators (copied from SourceCode/src/benchmark.py, not memory)
LV: solve_ivp RK45 rtol=1e-8 atol=1e-8  (generate_lv_data)
SIR: solve_ivp RK45 rtol=1e-8 atol=1e-8  (generate_sir_data, n_points=200 in runners)
Goodwin-Hill: solve_ivp RK45 rtol=1e-10 atol=1e-10  (generate_goodwin_hill_data)
Lorenz-63: solve_ivp DOP853 rtol=1e-10 atol=1e-10  (generate_lorenz_data)
Rössler: solve_ivp DOP853 rtol=1e-10 atol=1e-10  (generate_rossler_data)
Lorenz-96 held-out: v3/benchmarks.py DOP853 rtol=1e-10 atol=1e-10 n_vars=8 F=8

## Chaos Focus Issue deadline (checked 2026-12-05)
In Memory of Professor Erik Bollt: Submission Deadline January 31, 2027
https://pubs.aip.org/cfp/pages/ebolt2026
https://publishing.aip.org/publications/journals/special-topics/chaos/
Chaos Fast Track abstract limit 250 words (AIP author instructions); this paper is a regular/focus article, still check the abstract against 250.

## Headline: clean, forward, 25 fits (stage3d)
headline_clean_forward PySR-only  P=0.9600 R=1.0000  majority_FP=1 FN=0  n_true=24
  majority FP: rossler:x←x(25/25)
  majority FN: (none)
headline_clean_forward persistence filter (post-hoc)  P=1.0000 R=0.9167  majority_FP=0 FN=2  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←R(0/25); rossler:z←x(0/25)
headline_clean_forward arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(8/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)

## 5% noise, forward, 25 fits, obs_seed 0 (stage3d)
n0050_forward PySR-only  P=0.9231 R=1.0000  majority_FP=2 FN=0  n_true=24
  majority FP: goodwin:M←P(20/25); rossler:x←x(25/25)
  majority FN: (none)
n0050_forward persistence filter (post-hoc)  P=0.9545 R=0.8750  majority_FP=1 FN=3  n_true=24
  majority FP: rossler:x←x(25/25)
  majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25)
n0050_forward arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25); goodwin:R←R(10/25); rossler:z←x(0/25)

## Derivative estimators, clean, 25 fits (jobB). Always say clean.
### forward_clean
forward_clean PySR-only  P=0.9600 R=1.0000  majority_FP=1 FN=0  n_true=24
  majority FP: rossler:x←x(25/25)
  majority FN: (none)
forward_clean persistence filter (post-hoc)  P=1.0000 R=0.9167  majority_FP=0 FN=2  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←R(0/25); rossler:z←x(0/25)
forward_clean arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(8/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)

### central_clean
central_clean PySR-only  P=0.9600 R=1.0000  majority_FP=1 FN=0  n_true=24
  majority FP: goodwin:M←P(15/25)
  majority FN: (none)
central_clean persistence filter (post-hoc)  P=1.0000 R=0.9167  majority_FP=0 FN=2  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←R(0/25); rossler:z←x(0/25)
central_clean arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(10/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)

### analytic_clean
analytic_clean PySR-only  P=1.0000 R=1.0000  majority_FP=0 FN=0  n_true=24
  majority FP: (none)
  majority FN: (none)
analytic_clean persistence filter (post-hoc)  P=1.0000 R=0.8750  majority_FP=0 FN=3  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(10/25); goodwin:M←R(0/25); rossler:z←x(0/25)
analytic_clean arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)

## Derivative estimators, 5% obs0 (jobB)
### forward_n0050
forward_n0050 PySR-only  P=0.9231 R=1.0000  majority_FP=2 FN=0  n_true=24
  majority FP: goodwin:M←P(20/25); rossler:x←x(25/25)
  majority FN: (none)
forward_n0050 persistence filter (post-hoc)  P=0.9545 R=0.8750  majority_FP=1 FN=3  n_true=24
  majority FP: rossler:x←x(25/25)
  majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25)
forward_n0050 arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25); goodwin:R←R(10/25); rossler:z←x(0/25)

### central_n0050
central_n0050 PySR-only  P=0.9583 R=0.9583  majority_FP=1 FN=1  n_true=24
  majority FP: goodwin:M←P(20/25)
  majority FN: rossler:x←z(5/25)
central_n0050 persistence filter (post-hoc)  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25); rossler:x←z(5/25)
central_n0050 arbiter  P=1.0000 R=0.7917  majority_FP=0 FN=5  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(0/25); goodwin:M←R(0/25); goodwin:R←R(10/25); rossler:z←x(0/25); rossler:x←z(5/25)

## Oracle row (analytic clean, PySR-only majority)
analytic_clean PySR-only majority P=1.00 R=1.00; any-FP still has Rössler x←x 5/25 (not majority).

## Prior-off (has_self skipped; same Pareto fronts)
### noise=0.0
prior_off_n0.0 PySR-only  P=1.0000 R=0.9167  majority_FP=0 FN=2  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(5/25); lorenz:y←y(0/25)
prior_off_n0.0 persistence filter (post-hoc)  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
prior_off_n0.0 arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(1/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)

### noise=0.05
prior_off_n0.05 PySR-only  P=0.9412 R=0.6667  majority_FP=1 FN=8  n_true=24
  majority FP: goodwin:R←M(25/25)
  majority FN: goodwin:M←M(0/25); goodwin:P←P(0/25); goodwin:R←P(0/25); goodwin:R←R(0/25); lorenz:y←y(0/25); lorenz:z←z(0/25); rossler:y←y(10/25); rossler:x←z(0/25)
prior_off_n0.05 persistence filter (post-hoc)  P=0.9333 R=0.5833  majority_FP=1 FN=10  n_true=24
  majority FP: goodwin:R←M(25/25)
  majority FN: goodwin:M←M(0/25); goodwin:P←P(0/25); goodwin:R←P(0/25); goodwin:M←R(0/25); goodwin:R←R(0/25); lorenz:y←y(0/25); lorenz:z←z(0/25); rossler:z←x(0/25); rossler:y←y(10/25); rossler:x←z(0/25)
prior_off_n0.05 arbiter  P=1.0000 R=0.5833  majority_FP=0 FN=10  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(0/25); goodwin:P←P(0/25); goodwin:R←P(0/25); goodwin:M←R(0/25); goodwin:R←R(0/25); lorenz:y←y(0/25); lorenz:z←z(0/25); rossler:z←x(0/25); rossler:y←y(8/25); rossler:x←z(0/25)

## Job A confirmatory: 5% obs 1-4, KAN 0-2, PySR 1000 only, majority >=7/12
Not the headline 25-fit table. One PySR seed.
### prior_on
jobA_prior_on PySR-only  P=0.9600 R=1.0000  majority_FP=1 FN=0  n_true=24
  majority FP: rossler:x←x(12/12)
  majority FN: (none)
jobA_prior_on persistence filter (post-hoc)  P=0.9545 R=0.8750  majority_FP=1 FN=3  n_true=24
  majority FP: rossler:x←x(12/12)
  majority FN: goodwin:M←M(6/12); goodwin:M←R(0/12); rossler:z←x(0/12)
jobA_prior_on arbiter  P=1.0000 R=0.8333  majority_FP=0 FN=4  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(6/12); goodwin:M←R(0/12); goodwin:R←R(4/12); rossler:z←x(0/12)

### prior_off
jobA_prior_off PySR-only  P=0.9412 R=0.6667  majority_FP=1 FN=8  n_true=24
  majority FP: goodwin:R←M(12/12)
  majority FN: goodwin:M←M(0/12); goodwin:P←P(6/12); goodwin:R←P(0/12); goodwin:R←R(0/12); lorenz:y←y(0/12); lorenz:z←z(0/12); rossler:y←y(3/12); rossler:x←z(0/12)
jobA_prior_off persistence filter (post-hoc)  P=0.9333 R=0.5833  majority_FP=1 FN=10  n_true=24
  majority FP: goodwin:R←M(12/12)
  majority FN: goodwin:M←M(0/12); goodwin:P←P(6/12); goodwin:R←P(0/12); goodwin:M←R(0/12); goodwin:R←R(0/12); lorenz:y←y(0/12); lorenz:z←z(0/12); rossler:z←x(0/12); rossler:y←y(3/12); rossler:x←z(0/12)
jobA_prior_off arbiter  P=1.0000 R=0.5833  majority_FP=0 FN=10  n_true=24
  majority FP: (none)
  majority FN: goodwin:M←M(0/12); goodwin:P←P(6/12); goodwin:R←P(0/12); goodwin:M←R(0/12); goodwin:R←R(0/12); lorenz:y←y(0/12); lorenz:z←z(0/12); rossler:z←x(0/12); rossler:y←y(3/12); rossler:x←z(0/12)

## Lorenz-96 held-out (single fit; not pooled)
### noise=0.0
L96 PySR-only TP=32 FP=0 FN=0 P=1.0000 R=1.0000
  FP: (none)
  FN: (none)
L96 persistence filter (post-hoc) TP=32 FP=0 FN=0 P=1.0000 R=1.0000
  FP: (none)
  FN: (none)
L96 arbiter TP=30 FP=0 FN=2 P=1.0000 R=0.9375
  FP: (none)
  FN: x2←x2; x5←x5
no false candidates under PySR-only or persistence; does not test discrimination.

### noise=0.05
L96 PySR-only TP=32 FP=0 FN=0 P=1.0000 R=1.0000
  FP: (none)
  FN: (none)
L96 persistence filter (post-hoc) TP=32 FP=0 FN=0 P=1.0000 R=1.0000
  FP: (none)
  FN: (none)
L96 arbiter TP=30 FP=0 FN=2 P=1.0000 R=0.9375
  FP: (none)
  FN: x4←x2; x6←x4
no false candidates under PySR-only or persistence; does not test discrimination.

## Lotka-Volterra coefficients vs truth 1.5, 3
forward_clean n=5 alpha mean=1.41734 gamma mean=3.15029
central_clean n=5 alpha mean=1.50001 gamma mean=3.00005
analytic_clean n=5 alpha mean=1.5 gamma mean=3
forward_n0050 n=5 alpha mean=1.42181 gamma mean=3.1803
central_n0050 n=5 alpha mean=1.51018 gamma mean=3.01611
H11 coefficients: central_clean moves toward 1.5 and 3. Edge set is not unchanged (see central_clean vs forward_clean A).

## Numbers to put next to each other in the paper (clean, forward, 24 couplings)
PySR-only 0.96/1.00; persistence 1.00/0.92; arbiter 1.00/0.83; oracle PySR-only 1.00/1.00.
Do not use 0.87/0.97 (those are the 29-coupling SIR-included figures).
Say clean. 5% central is a different table (arbiter R=0.79; PySR loses x←z).

