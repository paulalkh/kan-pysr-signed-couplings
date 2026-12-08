# Lorenz-96 held-out results

status: post-hoc diagnostic; held-out; not pooled with the five systems
timestamp_utc: 2026-12-04T03:42:35Z
git_commit: 074cfb6babba322e53e7d2b65926d64062d2e280
spec: lorenz96_spec.md frozen before this run. n_vars=8 F=8 n_points=1000.
no threshold / architecture / operator change after seeing these numbers.
single fit: PySR 1000, KAN 0. majority is the single run.
labels: target←source. priors ON (has_self, zero_stable, non_negative).

## noise=0.0
A_pysr_only TP=32 FP=0 FN=0 P=1.0000 R=1.0000 (n_true=32)
  FP: (none)
  FN: (none)
B_persistence TP=32 FP=0 FN=0 P=1.0000 R=1.0000 (n_true=32)
  FP: (none)
  FN: (none)
D_arbiter_default TP=30 FP=0 FN=2 P=1.0000 R=0.9375 (n_true=32)
  FP: (none)
  FN: x2←x2; x5←x5
F_activity_only TP=32 FP=0 FN=0 P=1.0000 R=1.0000 (n_true=32)
  FP: (none)
  FN: (none)
G_sign_only TP=30 FP=0 FN=2 P=1.0000 R=0.9375 (n_true=32)
  FP: (none)
  FN: x2←x2; x5←x5
selected equations:
  x0 quality=strong n_fail=0 complexity=9 -x0 + x7*(x1 - x6) + 8.020606
  x1 quality=strong n_fail=0 complexity=9 x0*(x2 - x7) - x1 + 8.012364
  x2 quality=strong n_fail=0 complexity=9 x1*(-x0 + x3) - (x2 - 7.976567)
  x3 quality=strong n_fail=0 complexity=9 x2*(-x1 + x4) - x3 + 8.011237
  x4 quality=strong n_fail=0 complexity=9 x3*(-x2 + x5) - x4 + 7.9951086
  x5 quality=strong n_fail=0 complexity=9 x4*(-x3 + x6) - x5 + 7.9955416
  x6 quality=strong n_fail=0 complexity=9 x5*(-x4 + x7) - x6 + 7.961729
  x7 quality=strong n_fail=0 complexity=9 -x6*(-x0 + x5) - x7 + 7.996733

## noise=0.05
A_pysr_only TP=32 FP=0 FN=0 P=1.0000 R=1.0000 (n_true=32)
  FP: (none)
  FN: (none)
B_persistence TP=32 FP=0 FN=0 P=1.0000 R=1.0000 (n_true=32)
  FP: (none)
  FN: (none)
D_arbiter_default TP=30 FP=0 FN=2 P=1.0000 R=0.9375 (n_true=32)
  FP: (none)
  FN: x4←x2; x6←x4
F_activity_only TP=32 FP=0 FN=0 P=1.0000 R=1.0000 (n_true=32)
  FP: (none)
  FN: (none)
G_sign_only TP=30 FP=0 FN=2 P=1.0000 R=0.9375 (n_true=32)
  FP: (none)
  FN: x4←x2; x6←x4
selected equations:
  x0 quality=strong n_fail=0 complexity=9 -x0 + x7*(x1 - x6) + 8.094404
  x1 quality=strong n_fail=0 complexity=9 x0*(x2 - x7) - x1 + 8.001119
  x2 quality=strong n_fail=0 complexity=9 -x1*(x0 - x3) - x2 + 7.6689262
  x3 quality=strong n_fail=0 complexity=9 x2*(-x1 + x4) - x3 + 8.027273
  x4 quality=strong n_fail=0 complexity=9 x3*(-x2 + x5) - x4 + 7.906049
  x5 quality=strong n_fail=0 complexity=9 x4*(-x3 + x6) - x5 + 8.048059
  x6 quality=strong n_fail=0 complexity=9 x5*(-x4 + x7) - x6 + 7.9660563
  x7 quality=strong n_fail=0 complexity=9 x6*(x0 - x5) - x7 + 7.9430814

