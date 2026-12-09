"""Compare cached KAN and selected-equation sign trajectories with analytic truth.

No fitting or retraining. The Paper 1 cached Jacobians are thresholded with the
same 5% per-coupling, full-trajectory dead zone as the pipeline. Evaluation is
restricted to structurally true couplings (max_t |J_true| > 1e-12) and reports:

  accuracy             correct sign / ground-truth-active steps
  coverage             predicted-nonzero / ground-truth-active steps
  conditional accuracy correct sign / predicted-nonzero active steps
  missed               predicted zero / ground-truth-active steps
  opposite             predicted nonzero with the opposite sign

This separation prevents a model from receiving polarity credit for predicting
zero. Structurally inactive pairs are reported separately as nonzero activity.
"""
import csv
import pickle
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from phase_transitions import extract_sign_trajectories  # noqa: E402
from systems import DATA_EULER, systems  # noqa: E402

SYSTEMS = {
    name: dict(gen=cfg["gen"], variables=cfg["vars"], gt=cfg["gt"])
    for name, cfg in systems().items()
}
PICKLES = DATA_EULER
OUT = ROOT / "runs"

EPS = 1e-12
DEAD_ZONE = 0.05
SEEDS = range(5)


def safe_div(num, den):
    return float(num / den) if den else float("nan")


def load_cached(system, seed):
    path = PICKLES / f"{system}_ks{seed}.pkl"
    with path.open("rb") as handle:
        return pickle.load(handle)


def sign_mode(gt_signs):
    active_values = set(np.unique(gt_signs[gt_signs != 0]).tolist())
    return "switching" if active_values == {-1, 1} else "fixed"


def score_pair(pred, truth):
    active = truth != 0
    n_active = int(active.sum())
    pred_active = pred[active]
    truth_active = truth[active]
    correct = int(np.sum(pred_active == truth_active))
    missed = int(np.sum(pred_active == 0))
    opposite = int(np.sum((pred_active != 0) & (pred_active != truth_active)))
    nonzero = correct + opposite
    return dict(
        active_steps=n_active,
        correct_steps=correct,
        missed_steps=missed,
        opposite_steps=opposite,
        accuracy=safe_div(correct, n_active),
        coverage=safe_div(nonzero, n_active),
        conditional_accuracy=safe_div(correct, nonzero),
    )


def aggregate(rows):
    totals = defaultdict(int)
    for row in rows:
        for key in ("active_steps", "correct_steps", "missed_steps", "opposite_steps"):
            totals[key] += int(row[key])
    active = totals["active_steps"]
    nonzero = totals["correct_steps"] + totals["opposite_steps"]
    return {
        **totals,
        "accuracy": safe_div(totals["correct_steps"], active),
        "coverage": safe_div(nonzero, active),
        "conditional_accuracy": safe_div(totals["correct_steps"], nonzero),
        "missed_rate": safe_div(totals["missed_steps"], active),
        "opposite_rate": safe_div(totals["opposite_steps"], active),
    }


def fmt(value):
    return "—" if not np.isfinite(value) else f"{value:.1%}"


def main():
    per_pair = []
    summaries = []
    equation_signs = defaultdict(list)
    inactive_stats = []

    for system, cfg in SYSTEMS.items():
        _, states = cfg["gen"]()
        variables = cfg["variables"]
        gt_jac = cfg["gt"](states)
        gt_signs = extract_sign_trajectories(gt_jac, DEAD_ZONE)
        structural = np.max(np.abs(gt_jac), axis=0) > EPS

        for seed in SEEDS:
            cached = load_cached(system, seed)
            predictions = {
                "kan": np.asarray(cached["kan_sign_traj"], dtype=int),
                "equation": extract_sign_trajectories(
                    np.asarray(cached["eq_jac"], dtype=float), DEAD_ZONE
                ),
            }
            equation_signs[system].append(predictions["equation"])

            for representation, pred_signs in predictions.items():
                if pred_signs.shape != gt_signs.shape:
                    raise ValueError(
                        f"{system} seed {seed} {representation}: "
                        f"{pred_signs.shape} != ground truth {gt_signs.shape}"
                    )
                true_rows = []
                by_mode = defaultdict(list)
                inactive_nonzero = inactive_total = 0
                inactive_pairs_any = 0
                inactive_pairs = 0

                for i, target in enumerate(variables):
                    for j, source in enumerate(variables):
                        truth = gt_signs[:, i, j]
                        pred = pred_signs[:, i, j]
                        coupling = f"{target}←{source}"
                        if structural[i, j]:
                            mode = sign_mode(truth)
                            row = {
                                "system": system,
                                "seed": seed,
                                "representation": representation,
                                "coupling": coupling,
                                "sign_mode": mode,
                                **score_pair(pred, truth),
                            }
                            per_pair.append(row)
                            true_rows.append(row)
                            by_mode[mode].append(row)
                        else:
                            inactive_pairs += 1
                            n_nonzero = int(np.sum(pred != 0))
                            inactive_nonzero += n_nonzero
                            inactive_total += len(pred)
                            inactive_pairs_any += int(n_nonzero > 0)

                for group, group_rows in [("all_true", true_rows), *by_mode.items()]:
                    summaries.append(
                        {
                            "system": system,
                            "seed": seed,
                            "representation": representation,
                            "group": group,
                            "n_couplings": len(group_rows),
                            **aggregate(group_rows),
                        }
                    )
                inactive_stats.append(
                    {
                        "system": system,
                        "seed": seed,
                        "representation": representation,
                        "inactive_pairs": inactive_pairs,
                        "inactive_pairs_any_nonzero": inactive_pairs_any,
                        "inactive_nonzero_steps": inactive_nonzero,
                        "inactive_total_steps": inactive_total,
                        "inactive_nonzero_rate": safe_div(inactive_nonzero, inactive_total),
                    }
                )

    # Verify whether equation trajectories are identical over KAN seeds. The
    # benchmark uses one fixed PySR seed, but this check keeps reporting honest.
    equation_identical = {
        system: all(np.array_equal(signs[0], other) for other in signs[1:])
        for system, signs in equation_signs.items()
    }

    OUT.mkdir(parents=True, exist_ok=True)
    pair_path = OUT / "sign_trajectory_gt_per_coupling.csv"
    summary_path = OUT / "sign_trajectory_gt_summary.csv"
    inactive_path = OUT / "sign_trajectory_gt_inactive.csv"
    pair_fields = [
        "system", "seed", "representation", "coupling", "sign_mode",
        "active_steps", "correct_steps", "missed_steps", "opposite_steps",
        "accuracy", "coverage", "conditional_accuracy",
    ]
    summary_fields = [
        "system", "seed", "representation", "group", "n_couplings",
        "active_steps", "correct_steps", "missed_steps", "opposite_steps",
        "accuracy", "coverage", "conditional_accuracy", "missed_rate",
        "opposite_rate",
    ]
    inactive_fields = list(inactive_stats[0])
    for path, rows, fields in (
        (pair_path, per_pair, pair_fields),
        (summary_path, summaries, summary_fields),
        (inactive_path, inactive_stats, inactive_fields),
    ):
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    lines = [
        "Analytic-Jacobian sign-trajectory comparison",
        "Protocol: paper1-segment-euler; cached Jacobians; no retraining",
        "All representations: 5% per-coupling full-trajectory dead zone.",
        "Main metrics use GT-active steps on structural couplings only.",
        "accuracy=correct/GT-active; coverage=predicted-nonzero/GT-active; "
        "conditional=correct/predicted-nonzero.",
        "",
        "Selected-equation signs identical over five KAN seeds: "
        + ", ".join(f"{s}={v}" for s, v in equation_identical.items()),
        "",
    ]

    for system in SYSTEMS:
        lines.append(f"=== {system} ===")
        for group in ("all_true", "fixed", "switching"):
            relevant = [
                row for row in summaries
                if row["system"] == system and row["group"] == group
            ]
            if not relevant:
                continue
            lines.append(f"  {group}:")
            for representation in ("kan", "equation"):
                reps = [r for r in relevant if r["representation"] == representation]
                if not reps:
                    continue
                if representation == "equation" and equation_identical[system]:
                    reps = reps[:1]
                metrics = []
                for key in ("accuracy", "coverage", "conditional_accuracy"):
                    values = np.asarray([r[key] for r in reps], dtype=float)
                    metrics.append(
                        f"{key}={fmt(float(np.mean(values)))}"
                        + (
                            f" [{fmt(float(np.min(values)))}–"
                            f"{fmt(float(np.max(values)))}]"
                            if len(values) > 1 else ""
                        )
                    )
                lines.append(f"    {representation}: " + "  ".join(metrics))
        lines.append("  structurally inactive pairs (predicted-nonzero step rate):")
        for representation in ("kan", "equation"):
            reps = [
                row for row in inactive_stats
                if row["system"] == system and row["representation"] == representation
            ]
            if representation == "equation" and equation_identical[system]:
                reps = reps[:1]
            if not reps or int(reps[0]["inactive_pairs"]) == 0:
                lines.append(f"    {representation}: not applicable (no inactive pairs)")
                continue
            values = np.asarray([r["inactive_nonzero_rate"] for r in reps], dtype=float)
            text = f"{fmt(float(np.mean(values)))}"
            if len(values) > 1:
                text += f" [{fmt(float(np.min(values)))}–{fmt(float(np.max(values)))}]"
            lines.append(
                f"    {representation}: {text} over "
                f"{int(reps[0]['inactive_pairs'])} inactive pairs"
            )
        lines.append("")

    # Across-system summary: KAN distribution over seeds; equations once/system.
    lines.append("=== across systems (micro over GT-active steps) ===")
    for group in ("all_true", "fixed", "switching"):
        lines.append(f"  {group}:")
        for representation in ("kan", "equation"):
            pooled = []
            seeds = SEEDS if representation == "kan" else (0,)
            for seed in seeds:
                rows = [
                    row for row in per_pair
                    if row["representation"] == representation
                    and row["seed"] == seed
                    and (group == "all_true" or row["sign_mode"] == group)
                ]
                pooled.append(aggregate(rows))
            bits = []
            for key in ("accuracy", "coverage", "conditional_accuracy"):
                values = np.asarray([row[key] for row in pooled], dtype=float)
                bit = f"{key}={fmt(float(np.mean(values)))}"
                if len(values) > 1:
                    bit += (
                        f" [{fmt(float(np.min(values)))}–"
                        f"{fmt(float(np.max(values)))}]"
                    )
                bits.append(bit)
            lines.append(f"    {representation}: " + "  ".join(bits))

    lines.extend(
        [
            "",
            "Inactive-pair activity is in sign_trajectory_gt_inactive.csv; it is "
            "not included in the active-sign accuracy above.",
        ]
    )
    text_path = OUT / "sign_trajectory_gt.txt"
    text_path.write_text("\n".join(lines) + "\n")

    print("\n".join(lines))
    print(f"\nWrote {pair_path}")
    print(f"Wrote {summary_path}")
    print(f"Wrote {inactive_path}")
    print(f"Wrote {text_path}")


if __name__ == "__main__":
    main()
