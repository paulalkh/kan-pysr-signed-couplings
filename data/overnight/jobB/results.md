# Job B results

status: post-hoc diagnostic
timestamp_utc: 2026-12-04T03:19:46Z
git_commit: 074cfb6babba322e53e7d2b65926d64062d2e280
PySR seeds 1000-1004; KAN Jacobians reused seeds 0-4; prior ON.
headline: majority >= 13/25. sensitivity: at-least-one.
labels: target←source. SIR separate, not pooled.
A majority FN is the recall ceiling.

## estimator=forward_clean
A_pysr_only majority_FP=1 majority_FN=0 P=0.9600 R=1.0000
  majority FP: rossler:x←x(25/25)
  majority FN: (none)
  any FP=1 FN=0 P=0.9600 R=1.0000
  any FP: rossler:x←x(25/25)
  any FN: (none)
  SIR majority_FP=0 majority_FN=0 any_FP=2 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
B_persistence majority_FP=0 majority_FN=2 P=1.0000 R=0.9167
  majority FP: (none)
  majority FN: goodwin:M←R(0/25); rossler:z←x(0/25)
  any FP=0 FN=4 P=1.0000 R=0.9167
  any FP: (none)
  any FN: goodwin:P←M(20/25); goodwin:P←P(20/25); goodwin:M←R(0/25); rossler:z←x(0/25)
  SIR majority_FP=0 majority_FN=0 any_FP=2 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
D_arbiter_default majority_FP=0 majority_FN=4 P=1.0000 R=0.8333
  majority FP: (none)
  majority FN: goodwin:M←M(8/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
  any FP=0 FN=6 P=1.0000 R=0.8750
  any FP: (none)
  any FN: goodwin:M←M(8/25); goodwin:P←M(20/25); goodwin:P←P(20/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
  SIR majority_FP=0 majority_FN=0 any_FP=2 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
per-system:
  system=lv
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=sir
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=2 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=2 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=2 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=goodwin
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=3
      majority FP: (none)
      majority FN: goodwin:M←R(0/25)
    D_arbiter_default majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=4
      majority FP: (none)
      majority FN: goodwin:M←M(8/25); goodwin:M←R(0/25)
  system=lorenz
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8750 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: lorenz:y←y(0/25)
  system=rossler
    A_pysr_only majority_FP=1 majority_FN=0 P=0.8571 R=1.0000 any_FP=1 any_FN=0
      majority FP: rossler:x←x(25/25)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: rossler:z←x(0/25)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: rossler:z←x(0/25)

## estimator=central_clean
A_pysr_only majority_FP=1 majority_FN=0 P=0.9600 R=1.0000
  majority FP: goodwin:M←P(15/25)
  majority FN: (none)
  any FP=2 FN=0 P=0.9231 R=1.0000
  any FP: goodwin:M←P(15/25); rossler:x←x(5/25)
  any FN: (none)
  SIR majority_FP=2 majority_FN=0 any_FP=2 any_FN=0
  SIR majority FP: sir:R←R(25/25); sir:R←S(25/25)
  SIR majority FN: (none)
B_persistence majority_FP=0 majority_FN=2 P=1.0000 R=0.9167
  majority FP: (none)
  majority FN: goodwin:M←R(0/25); rossler:z←x(0/25)
  any FP=0 FN=2 P=1.0000 R=0.9167
  any FP: (none)
  any FN: goodwin:M←R(0/25); rossler:z←x(0/25)
  SIR majority_FP=2 majority_FN=0 any_FP=2 any_FN=1
  SIR majority FP: sir:R←R(20/25); sir:R←S(25/25)
  SIR majority FN: (none)
D_arbiter_default majority_FP=0 majority_FN=4 P=1.0000 R=0.8333
  majority FP: (none)
  majority FN: goodwin:M←M(10/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
  any FP=0 FN=4 P=1.0000 R=0.8750
  any FP: (none)
  any FN: goodwin:M←M(10/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
  SIR majority_FP=1 majority_FN=0 any_FP=2 any_FN=1
  SIR majority FP: sir:R←S(14/25)
  SIR majority FN: (none)
per-system:
  system=lv
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=sir
    A_pysr_only majority_FP=2 majority_FN=0 P=0.7143 R=1.0000 any_FP=2 any_FN=0
      majority FP: sir:R←R(25/25); sir:R←S(25/25)
      majority FN: (none)
    B_persistence majority_FP=2 majority_FN=0 P=0.7143 R=1.0000 any_FP=2 any_FN=1
      majority FP: sir:R←R(20/25); sir:R←S(25/25)
      majority FN: (none)
    D_arbiter_default majority_FP=1 majority_FN=0 P=0.8333 R=1.0000 any_FP=2 any_FN=1
      majority FP: sir:R←S(14/25)
      majority FN: (none)
  system=goodwin
    A_pysr_only majority_FP=1 majority_FN=0 P=0.8571 R=1.0000 any_FP=1 any_FN=0
      majority FP: goodwin:M←P(15/25)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: goodwin:M←R(0/25)
    D_arbiter_default majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=2
      majority FP: (none)
      majority FN: goodwin:M←M(10/25); goodwin:M←R(0/25)
  system=lorenz
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8750 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: lorenz:y←y(0/25)
  system=rossler
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=1 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: rossler:z←x(0/25)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: rossler:z←x(0/25)

## estimator=analytic_clean
A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000
  majority FP: (none)
  majority FN: (none)
  any FP=1 FN=0 P=0.9600 R=1.0000
  any FP: rossler:x←x(5/25)
  any FN: (none)
  SIR majority_FP=0 majority_FN=0 any_FP=2 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
B_persistence majority_FP=0 majority_FN=3 P=1.0000 R=0.8750
  majority FP: (none)
  majority FN: goodwin:M←M(10/25); goodwin:M←R(0/25); rossler:z←x(0/25)
  any FP=0 FN=3 P=1.0000 R=0.9167
  any FP: (none)
  any FN: goodwin:M←M(10/25); goodwin:M←R(0/25); rossler:z←x(0/25)
  SIR majority_FP=0 majority_FN=0 any_FP=0 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
D_arbiter_default majority_FP=0 majority_FN=4 P=1.0000 R=0.8333
  majority FP: (none)
  majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
  any FP=0 FN=4 P=1.0000 R=0.8750
  any FP: (none)
  any FN: goodwin:M←M(3/25); goodwin:M←R(0/25); lorenz:y←y(0/25); rossler:z←x(0/25)
  SIR majority_FP=0 majority_FN=0 any_FP=0 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
per-system:
  system=lv
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=sir
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=2 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=goodwin
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=2
      majority FP: (none)
      majority FN: goodwin:M←M(10/25); goodwin:M←R(0/25)
    D_arbiter_default majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=2
      majority FP: (none)
      majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25)
  system=lorenz
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8750 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: lorenz:y←y(0/25)
  system=rossler
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=1 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: rossler:z←x(0/25)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: rossler:z←x(0/25)

## estimator=forward_n0050
A_pysr_only majority_FP=2 majority_FN=0 P=0.9231 R=1.0000
  majority FP: goodwin:M←P(20/25); rossler:x←x(25/25)
  majority FN: (none)
  any FP=2 FN=0 P=0.9231 R=1.0000
  any FP: goodwin:M←P(20/25); rossler:x←x(25/25)
  any FN: (none)
  SIR majority_FP=3 majority_FN=0 any_FP=3 any_FN=1
  SIR majority FP: sir:R←R(25/25); sir:S←R(15/25); sir:R←S(25/25)
  SIR majority FN: (none)
B_persistence majority_FP=1 majority_FN=3 P=0.9545 R=0.8750
  majority FP: rossler:x←x(25/25)
  majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25)
  any FP=1 FN=3 P=0.9565 R=0.9167
  any FP: rossler:x←x(25/25)
  any FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25)
  SIR majority_FP=3 majority_FN=0 any_FP=3 any_FN=2
  SIR majority FP: sir:R←R(20/25); sir:S←R(15/25); sir:R←S(20/25)
  SIR majority FN: (none)
D_arbiter_default majority_FP=0 majority_FN=4 P=1.0000 R=0.8333
  majority FP: (none)
  majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25); goodwin:R←R(10/25); rossler:z←x(0/25)
  any FP=0 FN=6 P=1.0000 R=0.9167
  any FP: (none)
  any FN: goodwin:M←M(3/25); goodwin:M←R(0/25); goodwin:R←R(10/25); lv:prey←predator(20/25); rossler:z←x(0/25); rossler:y←y(20/25)
  SIR majority_FP=2 majority_FN=4 any_FP=3 any_FN=4
  SIR majority FP: sir:R←R(20/25); sir:S←R(15/25)
  SIR majority FN: sir:I←I(0/25); sir:R←I(4/25); sir:S←I(12/25); sir:I←S(0/25)
per-system:
  system=lv
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: (none)
  system=sir
    A_pysr_only majority_FP=3 majority_FN=0 P=0.6250 R=1.0000 any_FP=3 any_FN=1
      majority FP: sir:R←R(25/25); sir:S←R(15/25); sir:R←S(25/25)
      majority FN: (none)
    B_persistence majority_FP=3 majority_FN=0 P=0.6250 R=1.0000 any_FP=3 any_FN=2
      majority FP: sir:R←R(20/25); sir:S←R(15/25); sir:R←S(20/25)
      majority FN: (none)
    D_arbiter_default majority_FP=2 majority_FN=4 P=0.3333 R=0.2000 any_FP=3 any_FN=4
      majority FP: sir:R←R(20/25); sir:S←R(15/25)
      majority FN: sir:I←I(0/25); sir:R←I(4/25); sir:S←I(12/25); sir:I←S(0/25)
  system=goodwin
    A_pysr_only majority_FP=1 majority_FN=0 P=0.8571 R=1.0000 any_FP=1 any_FN=0
      majority FP: goodwin:M←P(20/25)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=2
      majority FP: (none)
      majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25)
    D_arbiter_default majority_FP=0 majority_FN=3 P=1.0000 R=0.5000 any_FP=0 any_FN=3
      majority FP: (none)
      majority FN: goodwin:M←M(3/25); goodwin:M←R(0/25); goodwin:R←R(10/25)
  system=lorenz
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=rossler
    A_pysr_only majority_FP=1 majority_FN=0 P=0.8571 R=1.0000 any_FP=1 any_FN=0
      majority FP: rossler:x←x(25/25)
      majority FN: (none)
    B_persistence majority_FP=1 majority_FN=1 P=0.8333 R=0.8333 any_FP=1 any_FN=1
      majority FP: rossler:x←x(25/25)
      majority FN: rossler:z←x(0/25)
    D_arbiter_default majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=0 any_FN=2
      majority FP: (none)
      majority FN: rossler:z←x(0/25)

## estimator=central_n0050
A_pysr_only majority_FP=1 majority_FN=1 P=0.9583 R=0.9583
  majority FP: goodwin:M←P(20/25)
  majority FN: rossler:x←z(5/25)
  any FP=2 FN=2 P=0.9231 R=1.0000
  any FP: goodwin:M←P(20/25); rossler:x←x(5/25)
  any FN: goodwin:M←R(20/25); rossler:x←z(5/25)
  SIR majority_FP=1 majority_FN=0 any_FP=2 any_FN=0
  SIR majority FP: sir:R←R(25/25)
  SIR majority FN: (none)
B_persistence majority_FP=0 majority_FN=4 P=1.0000 R=0.8333
  majority FP: (none)
  majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25); rossler:x←z(5/25)
  any FP=0 FN=5 P=1.0000 R=0.9167
  any FP: (none)
  any FN: goodwin:M←M(5/25); goodwin:M←R(0/25); rossler:z←x(0/25); rossler:x←y(20/25); rossler:x←z(5/25)
  SIR majority_FP=0 majority_FN=0 any_FP=0 any_FN=0
  SIR majority FP: (none)
  SIR majority FN: (none)
D_arbiter_default majority_FP=0 majority_FN=5 P=1.0000 R=0.7917
  majority FP: (none)
  majority FN: goodwin:M←M(0/25); goodwin:M←R(0/25); goodwin:R←R(10/25); rossler:z←x(0/25); rossler:x←z(5/25)
  any FP=0 FN=8 P=1.0000 R=0.8750
  any FP: (none)
  any FN: goodwin:M←M(0/25); goodwin:M←R(0/25); goodwin:R←R(10/25); lv:prey←predator(20/25); rossler:z←x(0/25); rossler:x←y(20/25); rossler:y←y(20/25); rossler:x←z(5/25)
  SIR majority_FP=0 majority_FN=3 any_FP=0 any_FN=4
  SIR majority FP: (none)
  SIR majority FN: sir:I←I(0/25); sir:R←I(0/25); sir:I←S(0/25)
per-system:
  system=lv
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=1
      majority FP: (none)
      majority FN: (none)
  system=sir
    A_pysr_only majority_FP=1 majority_FN=0 P=0.8333 R=1.0000 any_FP=2 any_FN=0
      majority FP: sir:R←R(25/25)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=3 P=1.0000 R=0.4000 any_FP=0 any_FN=4
      majority FP: (none)
      majority FN: sir:I←I(0/25); sir:R←I(0/25); sir:I←S(0/25)
  system=goodwin
    A_pysr_only majority_FP=1 majority_FN=0 P=0.8571 R=1.0000 any_FP=1 any_FN=1
      majority FP: goodwin:M←P(20/25)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=2
      majority FP: (none)
      majority FN: goodwin:M←M(5/25); goodwin:M←R(0/25)
    D_arbiter_default majority_FP=0 majority_FN=3 P=1.0000 R=0.5000 any_FP=0 any_FN=3
      majority FP: (none)
      majority FN: goodwin:M←M(0/25); goodwin:M←R(0/25); goodwin:R←R(10/25)
  system=lorenz
    A_pysr_only majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    B_persistence majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
    D_arbiter_default majority_FP=0 majority_FN=0 P=1.0000 R=1.0000 any_FP=0 any_FN=0
      majority FP: (none)
      majority FN: (none)
  system=rossler
    A_pysr_only majority_FP=0 majority_FN=1 P=1.0000 R=0.8333 any_FP=1 any_FN=1
      majority FP: (none)
      majority FN: rossler:x←z(5/25)
    B_persistence majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=3
      majority FP: (none)
      majority FN: rossler:z←x(0/25); rossler:x←z(5/25)
    D_arbiter_default majority_FP=0 majority_FN=2 P=1.0000 R=0.6667 any_FP=0 any_FN=4
      majority FP: (none)
      majority FN: rossler:z←x(0/25); rossler:x←z(5/25)

## edges that differ from forward-difference majority keep set
central_clean vs forward_clean A_pysr_only added=goodwin:M←P removed=rossler:x←x
central_clean vs forward_clean B_persistence added=(none) removed=(none)
central_clean vs forward_clean D_arbiter_default added=(none) removed=(none)
analytic_clean vs forward_clean A_pysr_only added=(none) removed=rossler:x←x
analytic_clean vs forward_clean B_persistence added=(none) removed=goodwin:M←M
analytic_clean vs forward_clean D_arbiter_default added=(none) removed=(none)
central_n0050 vs forward_n0050 A_pysr_only added=(none) removed=rossler:x←x; rossler:x←z
central_n0050 vs forward_n0050 B_persistence added=(none) removed=rossler:x←x; rossler:x←z
central_n0050 vs forward_n0050 D_arbiter_default added=(none) removed=rossler:x←z

## Lotka-Volterra coefficients (alpha truth=1.5, gamma truth=3)
central_clean n=5 alpha mean=1.50001 min=1.5 max=1.50002 gamma mean=3.00005 min=3.00005 max=3.00005
  s1000 alpha=1.50002 gamma=3.00005 prey=x0*(1.5000161 - x1) predator=x1*(x0 - 1*3.0000489)
  s1001 alpha=1.50002 gamma=3.00005 prey=x0*(1.5000161 - x1) predator=x1*(x0 - 3.000049)
  s1002 alpha=1.50002 gamma=3.00005 prey=x0*(1.5000161 - x1) predator=x1*(x0 - 3.000049)
  s1003 alpha=1.50002 gamma=3.00005 prey=x0*(1.5000161 - x1) predator=x1*(x0 - 3.0000489)
  s1004 alpha=1.5 gamma=3.00005 prey=x0*(1.5000032 - x1) predator=x1*(x0 - 3.0000541)
central_n0050 n=5 alpha mean=1.51018 min=1.51017 max=1.51021 gamma mean=3.01611 min=3.01611 max=3.01611
  s1000 alpha=1.51021 gamma=3.01611 prey=x0*(1.5102124 - x1) predator=x1*(x0 - 3.0161126)
  s1001 alpha=1.51017 gamma=3.01611 prey=x0*(1.5101699 - x1) predator=x1*(x0 - 3.0161126)
  s1002 alpha=1.51018 gamma=3.01611 prey=x0*(1.5101813 - x1) predator=x1*(x0 - 3.0161123)
  s1003 alpha=1.51017 gamma=3.01611 prey=x0*(1.5101699 - x1) predator=x1*(x0 - 3.0161123)
  s1004 alpha=1.51017 gamma=3.01611 prey=x0*(1.5101699 - x1) predator=x1*(x0 - 3.0161126)
analytic_clean n=5 alpha mean=1.5 min=1.5 max=1.5 gamma mean=3 min=3 max=3
  s1000 alpha=1.5 gamma=3 prey=x0*(1.5 - x1) predator=x1*(x0 - 3.0)
  s1001 alpha=1.5 gamma=3 prey=x0*(1.5 - x1) predator=x1*(x0 - 3.0)
  s1002 alpha=1.5 gamma=3 prey=x0*(1.5 - x1) predator=x1*(x0 - 3.0)
  s1003 alpha=1.5 gamma=3 prey=x0*(1.5 - x1) predator=x1*(x0 - 3.0)
  s1004 alpha=1.5 gamma=3 prey=x0*(1.5 - x1) predator=x1*(x0 - 3.0)
forward_clean n=5 alpha mean=1.41734 min=1.41734 max=1.41734 gamma mean=3.15029 min=3.15028 max=3.15031
  s1000 alpha=1.41734 gamma=3.15029 prey=x0*(1.4173387 - x1) predator=x1*(x0 - 1*3.1502867)
  s1001 alpha=1.41734 gamma=3.15031 prey=x0*(1.4173387 - x1) predator=x1*(x0 - 3.150311)
  s1002 alpha=1.41734 gamma=3.15031 prey=x0*(1.4173387 - x1) predator=x1*(x0 - 1*3.1503108)
  s1003 alpha=1.41734 gamma=3.15029 prey=x0*(1.4173383 - x1) predator=x1*(x0 - 3.1502867)
  s1004 alpha=1.41734 gamma=3.15028 prey=x0*(1.4173363 - x1) predator=x1*(x0 - 1*3.1502752)
forward_n0050 n=5 alpha mean=1.42181 min=1.42179 max=1.42183 gamma mean=3.1803 min=3.18029 max=3.18031
  s1000 alpha=1.42183 gamma=3.18031 prey=x0*(1.4218272 - x1) predator=x1*(x0 - 3.1803088)
  s1001 alpha=1.42179 gamma=3.18029 prey=x0*(1.4217924 - x1) predator=x1*(x0 - 3.1802945)
  s1002 alpha=1.42179 gamma=3.18029 prey=x0*(1.4217924 - x1) predator=x1*(x0 - 1*3.1802902)
  s1003 alpha=1.42183 gamma=3.18031 prey=x0*(1.4218267 - x1) predator=x1*(x0 - 1*3.1803098)
  s1004 alpha=1.42179 gamma=3.18031 prey=x0*(1.4217924 - x1) predator=x1*(x0 - 3.1803098)

