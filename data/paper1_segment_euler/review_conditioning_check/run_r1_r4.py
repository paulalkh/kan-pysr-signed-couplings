"""No-retrain diagnostics for preregistered R1, R2, R3-metric, R4.

Does not train Heun (R3 ablation), pendulum/L96 (R5), or SIR drop-R (R6).
"""
import csv
import pickle
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[4]
SRC = ROOT / "src"
OUT = Path(__file__).resolve().parent
PKL = ROOT / "runs" / "phase3" / "paper1_segment_euler"
sys.path.insert(0, str(SRC))

from benchmark import (
    generate_lv_data,
    generate_sir_data,
    generate_goodwin_hill_data,
    generate_lorenz_data,
    generate_rossler_data,
    lv_ground_truth_jacobian,
    sir_ground_truth_jacobian,
    goodwin_hill_ground_truth_jacobian,
    lorenz_ground_truth_jacobian,
    rossler_ground_truth_jacobian,
)
from encoder import Encoder
from equation_accuracy import (
    lv_true_rhs,
    sir_true_rhs,
    goodwin_hill_true_rhs,
    lorenz_true_rhs,
    rossler_true_rhs,
)
from phase_transitions import extract_sign_trajectories

SYSTEMS = {
    "lv": dict(
        gen=lambda: generate_lv_data(t_end=14, n_points=141),
        vars=["prey", "predator"],
        gt=lv_ground_truth_jacobian,
        rhs=lv_true_rhs,
    ),
    "sir": dict(
        gen=lambda: generate_sir_data(t_end=50, n_points=200),
        vars=["S", "I", "R"],
        gt=sir_ground_truth_jacobian,
        rhs=sir_true_rhs,
    ),
    "goodwin": dict(
        gen=lambda: generate_goodwin_hill_data(n=10, t_end=100, n_points=200),
        vars=["M", "P", "R"],
        gt=goodwin_hill_ground_truth_jacobian,
        rhs=goodwin_hill_true_rhs,
    ),
    "lorenz": dict(
        gen=lambda: generate_lorenz_data(t_end=10.0, n_points=1000),
        vars=["x", "y", "z"],
        gt=lorenz_ground_truth_jacobian,
        rhs=lorenz_true_rhs,
    ),
    "rossler": dict(
        gen=lambda: generate_rossler_data(t_end=100.0, n_points=1000),
        vars=["x", "y", "z"],
        gt=rossler_ground_truth_jacobian,
        rhs=rossler_true_rhs,
    ),
}

POSITIVE = {"DIRECT", "DIRECT_WEAK"}
RNG = np.random.default_rng(0)


def load_pkl(name, seed):
    with open(PKL / f"{name}_ks{seed}.pkl", "rb") as f:
        return pickle.load(f)


def recovered(verdict):
    return int(verdict in POSITIVE)


def signs_abs_thr(vals, thr):
    vals = np.asarray(vals, dtype=float)
    return np.where(vals > thr, 1, np.where(vals < -thr, -1, 0)).astype(int)


def coverage_polarity(gt_s, pred_s):
    active = gt_s != 0
    n_act = int(active.sum())
    if n_act == 0:
        return dict(
            n_gt_active=0,
            coverage=np.nan,
            cond_polarity=np.nan,
            accuracy=np.nan,
            n_pred_nz=0,
            n_match=0,
        )
    ga, pa = gt_s[active], pred_s[active]
    nz = pa != 0
    n_nz = int(nz.sum())
    acc = float(np.mean(ga == pa))
    cov = float(np.mean(nz))
    cond = float(np.mean(ga[nz] == pa[nz])) if n_nz else np.nan
    return dict(
        n_gt_active=n_act,
        coverage=cov,
        cond_polarity=cond,
        accuracy=acc,
        n_pred_nz=n_nz,
        n_match=int(np.sum(ga == pa)),
    )


def cond_agree(ks, es):
    mask = (ks != 0) | (es != 0)
    n = int(mask.sum())
    if n == 0:
        return np.nan
    return float(np.mean(ks[mask] == es[mask]))


def phys_jac(j_enc, scale):
    s = np.asarray(scale, dtype=float)
    return j_enc * s[None, :, None] / s[None, None, :]


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def main():
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    # ── R1 ──────────────────────────────────────────────────────────
    r1_rows = []
    log("R1. Coverage and conditional polarity (frozen V1, own-peak 5% dead zone)")
    log(f"{'sys':<8} {'pair':<16} {'seed':>4} {'n_act':>6} {'cov':>7} {'cond':>7} "
        f"{'acc':>7} {'rec':>3} {'verdict'}")
    for name, cfg in SYSTEMS.items():
        t, states = cfg["gen"]()
        gt = cfg["gt"](states)
        gt_s = extract_sign_trajectories(gt)
        vn = cfg["vars"]
        for seed in range(5):
            r = load_pkl(name, seed)
            kan_s = np.asarray(r["kan_sign_traj"])
            n = min(len(gt_s), len(kan_s))
            for i, tgt in enumerate(vn):
                for j, src in enumerate(vn):
                    if np.nanmax(np.abs(gt[:, i, j])) <= 1e-12:
                        continue
                    stats = coverage_polarity(gt_s[:n, i, j], kan_s[:n, i, j])
                    v = r["verdicts"][(i, j)]["verdict"]
                    row = dict(
                        system=name,
                        coupling=f"{tgt}←{src}",
                        seed=seed,
                        verdict=v,
                        recovered=recovered(v),
                        **stats,
                    )
                    r1_rows.append(row)
                    if seed == 0:
                        cond = stats["cond_polarity"]
                        cond_s = f"{cond:.3f}" if np.isfinite(cond) else "nan"
                        log(f"{name:<8} {tgt+'←'+src:<16} {seed:4d} {stats['n_gt_active']:6d} "
                            f"{stats['coverage']:7.3f} {cond_s:>7} {stats['accuracy']:7.3f} "
                            f"{row['recovered']:3d} {v}")

    write_csv(
        OUT / "r1_coverage_polarity.csv",
        r1_rows,
        [
            "system", "coupling", "seed", "verdict", "recovered",
            "n_gt_active", "n_pred_nz", "n_match", "coverage",
            "cond_polarity", "accuracy",
        ],
    )

    def pred_check(tag, ok, detail):
        log(f"  {tag}: {'HOLD' if ok else 'FAIL'}  {detail}")
        return ok

    log("\nR1 predictions (seed 0):")
    def seed0(sys, pair):
        return next(r for r in r1_rows
                    if r["system"] == sys and r["coupling"] == pair and r["seed"] == 0)

    mm = seed0("goodwin", "M←M")
    yy = seed0("lorenz", "y←y")
    mr = seed0("goodwin", "M←R")
    zx = seed0("rossler", "z←x")
    p1a = pred_check("P1a M←M coverage ≤ 0.2", mm["coverage"] <= 0.2,
                     f"coverage={mm['coverage']:.3f}")
    p1b = pred_check(
        "P1b y←y coverage ≥ 0.9 and cond ≤ 0.6",
        yy["coverage"] >= 0.9 and yy["cond_polarity"] <= 0.6,
        f"coverage={yy['coverage']:.3f} cond={yy['cond_polarity']:.3f}",
    )
    p1c_mr = mr["coverage"] >= 0.8 and mr["cond_polarity"] >= 0.85
    p1c_zx = zx["coverage"] >= 0.8 and zx["cond_polarity"] >= 0.85
    p1c = pred_check(
        "P1c M←R and z←x coverage ≥ 0.8 and cond ≥ 0.85",
        p1c_mr and p1c_zx,
        f"M←R cov={mr['coverage']:.3f} cond={mr['cond_polarity']:.3f}; "
        f"z←x cov={zx['coverage']:.3f} cond={zx['cond_polarity']:.3f}",
    )
    log(f"R1 overall: {'HOLD' if (p1a and p1b and p1c) else 'FALSIFIED'}")

    # ── R2 ──────────────────────────────────────────────────────────
    log("\nR2. M←M KAN signs with dead zone = 5% of true |J| peak, physical units")
    t, states = SYSTEMS["goodwin"]["gen"]()
    enc = Encoder()
    _, s_enc = enc.fit_transform(t, states)
    scale = enc.scaler.data_max_ - enc.scaler.data_min_
    gt = SYSTEMS["goodwin"]["gt"](states)
    gt_s = extract_sign_trajectories(gt)
    true_peak = float(np.nanmax(np.abs(gt[:, 0, 0])))
    thr = 0.05 * true_peak
    log(f"  true |J_MM| peak={true_peak:.6g}  5% thr={thr:.6g}")
    log(f"  encoder ranges M,P,R={scale}")

    r2_rows = []
    for seed in range(5):
        r = load_pkl("goodwin", seed)
        j_phys = phys_jac(np.asarray(r["kan_jac"], dtype=float), scale)
        kan_own = extract_sign_trajectories(j_phys)[:, 0, 0]
        kan_truepeak = signs_abs_thr(j_phys[:, 0, 0], thr)
        n = min(len(gt_s), len(kan_truepeak))
        own = coverage_polarity(gt_s[:n, 0, 0], kan_own[:n])
        alt = coverage_polarity(gt_s[:n, 0, 0], kan_truepeak[:n])
        kan_peak = float(np.nanmax(np.abs(j_phys[:, 0, 0])))
        row = dict(
            seed=seed,
            true_peak=true_peak,
            kan_phys_peak=kan_peak,
            own_dead_zone=0.05 * kan_peak,
            true_dead_zone=thr,
            own_accuracy=own["accuracy"],
            own_coverage=own["coverage"],
            own_cond_polarity=own["cond_polarity"],
            alt_accuracy=alt["accuracy"],
            alt_coverage=alt["coverage"],
            alt_cond_polarity=alt["cond_polarity"],
            kan_phys_median_abs=float(np.median(np.abs(j_phys[:, 0, 0]))),
            kan_phys_mean_abs=float(np.mean(np.abs(j_phys[:, 0, 0]))),
        )
        r2_rows.append(row)
        log(f"  seed {seed}: KAN peak={kan_peak:.4g} own_dz={0.05*kan_peak:.4g} "
            f"own acc={own['accuracy']:.3f} cov={own['coverage']:.3f} | "
            f"true-peak dz acc={alt['accuracy']:.3f} cov={alt['coverage']:.3f} "
            f"cond={alt['cond_polarity'] if np.isfinite(alt['cond_polarity']) else float('nan'):.3f}")

    write_csv(
        OUT / "r2_MM_true_peak_deadzone.csv",
        r2_rows,
        list(r2_rows[0].keys()),
    )
    alt0 = r2_rows[0]["alt_accuracy"]
    p2_hold = alt0 >= 0.8
    p2_falsified = alt0 < 0.5
    log(f"  P2 seed 0 acc≥0.8: {'HOLD' if p2_hold else 'not held'}  acc={alt0:.3f}")
    log(f"  P2 falsified (acc<0.5): {'YES' if p2_falsified else 'no'}")

    # ── R3 metric ───────────────────────────────────────────────────
    log("\nR3 metric. (Δt/2)·|Jf|/|f| along trajectory (no Heun training)")
    r3_rows = []
    for name, pair, i, j in (("lorenz", "y←y", 1, 1), ("rossler", "z←x", 2, 0)):
        cfg = SYSTEMS[name]
        t, states = cfg["gen"]()
        dt = float(np.diff(t).mean())
        J = cfg["gt"](states)
        f = cfg["rhs"](states)
        Jf = np.einsum("tij,tj->ti", J, f)
        abs_f = np.linalg.norm(f, axis=1)
        abs_Jf = np.linalg.norm(Jf, axis=1)
        rel = (dt / 2.0) * abs_Jf / (abs_f + 1e-12)
        fi = np.abs(f[:, i])
        contrib = (dt / 2.0) * np.abs(J[:, i, j] * f[:, j]) / (fi + 1e-12)
        row_bias = (dt / 2.0) * np.abs(Jf[:, i]) / (fi + 1e-12)
        jsq = (dt / 2.0) * (np.nanmax(np.abs(J)) ** 2)
        # pulse / large |J_ij| steps
        gt_s = extract_sign_trajectories(J)
        active = gt_s[:, i, j] != 0
        log(f"\n  {name} {pair}  dt={dt:.6g}  Δt·max|J|={dt * np.nanmax(np.abs(J)):.3f}  "
            f"(Δt/2)·(max|J|)²={jsq:.3f}")
        log(f"    vector (Δt/2)|Jf|/|f|: median={np.median(rel):.4f}  "
            f"p90={np.quantile(rel, 0.9):.4f}  max={np.max(rel):.4f}")
        log(f"    coupling (Δt/2)|J_ij f_j|/|f_i|: median={np.median(contrib):.4f}  "
            f"on GT-active median={np.median(contrib[active]) if active.any() else np.nan:.4f}  "
            f"max={np.max(contrib):.4f}")
        log(f"    row i (Δt/2)| (Jf)_i |/|f_i|: median={np.median(row_bias):.4f}  "
            f"max={np.max(row_bias):.4f}")

        r = load_pkl(name, 0)
        enc = Encoder()
        _, _s = enc.fit_transform(t, states)
        scale = enc.scaler.data_max_ - enc.scaler.data_min_
        j_kan = phys_jac(np.asarray(r["kan_jac"], dtype=float), scale)
        Jf_k = np.einsum("tij,tj->ti", j_kan, f)
        rel_k = (dt / 2.0) * np.linalg.norm(Jf_k, axis=1) / (abs_f + 1e-12)
        contrib_k = (dt / 2.0) * np.abs(j_kan[:, i, j] * f[:, j]) / (fi + 1e-12)
        log(f"    KAN-phys seed0 vector median={np.median(rel_k):.4f} max={np.max(rel_k):.4f}")
        log(f"    KAN-phys seed0 coupling median={np.median(contrib_k):.4f} max={np.max(contrib_k):.4f}")

        r3_rows.append(dict(
            system=name, coupling=pair, dt=dt,
            dt_maxabsJ=dt * float(np.nanmax(np.abs(J))),
            dt_half_maxJ_sq=jsq,
            vec_rel_median=float(np.median(rel)),
            vec_rel_p90=float(np.quantile(rel, 0.9)),
            vec_rel_max=float(np.max(rel)),
            coup_rel_median=float(np.median(contrib)),
            coup_rel_active_median=float(np.median(contrib[active])) if active.any() else np.nan,
            coup_rel_max=float(np.max(contrib)),
            row_rel_median=float(np.median(row_bias)),
            row_rel_max=float(np.max(row_bias)),
            kan0_vec_rel_median=float(np.median(rel_k)),
            kan0_vec_rel_max=float(np.max(rel_k)),
            kan0_coup_rel_median=float(np.median(contrib_k)),
            kan0_coup_rel_max=float(np.max(contrib_k)),
            n_gt_active=int(active.sum()),
        ))
    write_csv(OUT / "r3_euler_rel_bias.csv", r3_rows, list(r3_rows[0].keys()))
    log("  Heun ablation (P3a/P3b) not run.")

    # ── R4 ──────────────────────────────────────────────────────────
    log("\nR4. ROC AUC of conditional KAN–eq agreement vs structural truth")
    r4_rows = []
    aucs = {}
    for name in ("sir", "goodwin", "rossler"):
        cfg = SYSTEMS[name]
        t, states = cfg["gen"]()
        gt = cfg["gt"](states)
        vn = cfg["vars"]
        r = load_pkl(name, 0)
        kan_s = np.asarray(r["kan_sign_traj"])
        eq_s = extract_sign_trajectories(np.asarray(r["eq_jac"]))
        n = min(len(kan_s), len(eq_s), len(gt))
        labels, scores, pairs = [], [], []
        for i, tgt in enumerate(vn):
            for j, src in enumerate(vn):
                lab = int(np.nanmax(np.abs(gt[:, i, j])) > 1e-12)
                sc = cond_agree(kan_s[:n, i, j], eq_s[:n, i, j])
                labels.append(lab)
                scores.append(sc)
                pairs.append(f"{tgt}←{src}")
                log(f"  {name} {tgt}←{src}: label={lab} score={sc:.4f}")
        labels = np.asarray(labels)
        scores = np.asarray(scores, dtype=float)
        auc = float(roc_auc_score(labels, scores))
        # bootstrap over couplings
        boot = []
        n_c = len(labels)
        for _ in range(2000):
            idx = RNG.integers(0, n_c, n_c)
            yb, sb = labels[idx], scores[idx]
            if yb.min() == yb.max():
                continue
            boot.append(roc_auc_score(yb, sb))
        boot = np.asarray(boot)
        lo, hi = np.quantile(boot, [0.025, 0.975])
        aucs[name] = auc
        log(f"  {name} AUC={auc:.3f}  bootstrap 95% [{lo:.3f}, {hi:.3f}]  "
            f"(n={n_c} couplings, {len(boot)} valid resamples)")
        r4_rows.append(dict(
            system=name, n_couplings=n_c, n_true=int(labels.sum()),
            n_inactive=int((1 - labels).sum()), auc=auc,
            boot_lo=float(lo), boot_hi=float(hi), n_boot=len(boot),
            scores=";".join(f"{p}={s:.4f}" for p, s in zip(pairs, scores)),
        ))
    write_csv(OUT / "r4_roc_auc.csv", r4_rows, list(r4_rows[0].keys()))
    order = sorted(aucs, key=aucs.get)
    p4 = order[0] == "sir"
    log(f"  P4 SIR lowest AUC: {'HOLD' if p4 else 'FAIL'}  order={[(k, round(aucs[k],3)) for k in order]}")

    log("\nNot run: R3 Heun ablation, R5 pendulum/Lorenz-96, R6 SIR drop-R.")
    (OUT / "r1_r4_results.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
