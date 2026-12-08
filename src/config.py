"""Pipeline constants used as defaults. Callers may override per argument."""

KAN_SEED = 0
BENCHMARK_PYSR_SEED = 1000
WORLD3_PYSR_SEEDS = (1000, 1001, 1002, 1003, 1004)

# ── KAN-ODE ─────────────────────────────────────────────────
KAN_GRID = 5                    # spline grid size
KAN_SPLINE_ORDER = 3
TRAIN_EPOCHS = 5000
TRAIN_LR = 0.01
LR_STEP_SIZE = 1000             # StepLR: halve the learning rate every 1000 epochs
LR_GAMMA = 0.5
GRAD_CLIP_NORM = 1.0
SPARSITY_WEIGHT = 0.0

# ── PySR (raw finite differences) ───────────────────────────
PYSR_COMMON = dict(binary_operators=["+", "-", "*", "/"],
                   unary_operators=["exp", "log"],
                   populations=20,
                   verbosity=0)
PYSR_ITERATIONS = {'benchmark': 200, 'world3': 500}
# Seeded fits also run deterministic and single-threaded (PySR requirement).
PYSR_DETERMINISTIC = dict(deterministic=True, procs=0, multithreading=False)

# ── Equation selection ──────────────────────────────────────
MAX_COMPLEXITY = 15
BEHAVIOR_SIGN_AGREEMENT = 0.7   # min fraction of timesteps where predicted and
                                # observed derivative signs agree
BEHAVIOR_RANGE_FACTOR = 100.0   # max |predicted| / max |observed| derivative
OSCILLATION_MIN_SIGN_CHANGES = 5  # data 'oscillates' if derivative changes sign >= 5 times

SIGN_DEAD_ZONE = 0.05           # |J| <= 5% of coupling peak → dead zone
ABSENT_FRACTION = 0.5           # absent if zero_frac > this (strict)
GLOBAL_SIGN_DEFINITE = 0.9      # positive/negative if that share of the window
SIGN_FRACTION = ABSENT_FRACTION
WINDOW_MAJORITY = ABSENT_FRACTION
GLOBAL_SIGN_ZERO = 0.1          # unused; superseded by SIGN_DEAD_ZONE and ABSENT_FRACTION

# ── Phase detection ─────────────────────────────────────────
PHASE_MIN_LENGTH = 10           # also the smoothing window and edge margin
# Keep local peaks in the smoothed sign-change rate that exceed this
# fraction of the trajectory maximum (and are separated by PHASE_MIN_LENGTH).
# Number of phases is data-dependent; N_PHASES is only an upper cap.
PHASE_PEAK_FRAC = 0.5           # peak must reach ≥ 50% of max smoothed change rate
N_PHASES = 4                    # maximum windows before signature merge

# ── Ground truth ────────────────────────────────────────────
GT_REAL_FRACTION = 0.5          # a coupling is real if GT sign != 0 in > 50% of timesteps
GT_PERTURBATION_EPS = 0.01      # relative perturbation for the World3 GT Jacobian

# ── Arbiter evidence flags ───────────────────────────────────
SIGN_AGREE_MIN = 0.5            # below this, DIRECT→UNRESOLVED (KAN vs eq conflict)
SIGN_CONFLICT_MAX = 0.3         # above this conflict fraction, same downgrade
COLLINEAR_R = 0.95              # |corr(x_j, x_k)| above this → not identifiable
INVARIANCE_EPOCHS = 2000        # shorter multi-IC retrain (full TRAIN_EPOCHS optional)
