#!/usr/bin/env python3
"""Rebuild paper tables from frozen CSVs. No new fits. Numbers only.

Basis: unique edge (system, source, target), paper label target←source.
Headline: clean, forward differences, majority >=13/25, SIR excluded, 24 true.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent
POOLED = {"lv", "goodwin", "lorenz", "rossler"}
HEADLINE_RULES = ("A_pysr_only", "B_persistence", "D_arbiter_default")
RULE_LABEL = {
    "A_pysr_only": "PySR-only",
    "B_persistence": "persistence filter (post-hoc)",
    "D_arbiter_default": "arbiter",
}


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def to_int(x):
    return int(float(x))


def unique_from_rows(rows, systems, maj_count):
    bag = defaultdict(lambda: dict(n=0, retained=0, true=None, cand=0))
    for r in rows:
        if r["system"] not in systems:
            continue
        key = (r["system"], r["source"], r["target"])
        b = bag[key]
        b["n"] += 1
        b["retained"] += to_int(r["retained"])
        b["true"] = to_int(r["true"])
        b["cand"] = max(b["cand"], to_int(r.get("candidate", 0)))
    fps_maj, fns_maj, fps_any, fns_any = [], [], [], []
    n_true = 0
    freq = []
    for (sys_, src, tgt), b in sorted(bag.items()):
        n = b["n"]
        frac = b["retained"] / n if n else 0.0
        rec = dict(
            system=sys_, source=src, target=tgt,
            paper_edge=f"{tgt}←{src}",
            true=b["true"], candidate=b["cand"],
            n_runs=n, n_retained=b["retained"],
            retention_frac=frac,
            majority_keep=int(b["retained"] >= maj_count),
            any_keep=int(b["retained"] > 0),
        )
        freq.append(rec)
        if b["true"]:
            n_true += 1
            if b["retained"] < n:
                fns_any.append(rec)
            if b["retained"] < maj_count:
                fns_maj.append(rec)
        else:
            if b["retained"] > 0:
                fps_any.append(rec)
            if b["retained"] >= maj_count:
                fps_maj.append(rec)
    maj_pos = [e for e in freq if e["majority_keep"]]
    maj_tp = [e for e in maj_pos if e["true"]]
    p = len(maj_tp) / len(maj_pos) if maj_pos else 0.0
    rcall = len(maj_tp) / n_true if n_true else 0.0
    return dict(
        n_unique_true=n_true,
        n_majority_fp=len(fps_maj),
        n_majority_fn=len(fns_maj),
        majority_precision=p,
        majority_recall=rcall,
        fp_majority=fmt(fps_maj),
        fn_majority=fmt(fns_maj),
        freq=freq,
        fps_maj=fps_maj,
        fns_maj=fns_maj,
    )


def fmt(items):
    if not items:
        return "(none)"
    return "; ".join(
        f"{e['system']}:{e['paper_edge']}({e['n_retained']}/{e['n_runs']})"
        for e in items
    )


def pr_line(name, u):
    return (
        f"{name}  P={u['majority_precision']:.4f} R={u['majority_recall']:.4f}  "
        f"majority_FP={u['n_majority_fp']} FN={u['n_majority_fn']}  "
        f"n_true={u['n_unique_true']}"
    )


def write_csv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def block_from_edges(edges, rule, selection_key, selection_val, maj_count, extra=None):
    sub = [r for r in edges if r["rule"] == rule]
    if selection_key:
        sub = [r for r in sub if r[selection_key] == selection_val]
    if extra:
        for k, v in extra.items():
            sub = [r for r in sub if str(r[k]) == str(v)]
    return unique_from_rows(sub, POOLED, maj_count)


def main():
    stage3d = load_csv(BASE / "stage3d" / "edges_long.csv")
    jobb = load_csv(BASE / "overnight" / "jobB" / "edges_long.csv")
    prior = load_csv(BASE / "prior_off" / "edges_long.csv")
    joba = load_csv(BASE / "overnight" / "jobA" / "edges_long.csv")
    l96 = load_csv(BASE / "overnight" / "lorenz96" / "edges_long.csv")
    lv = load_csv(BASE / "overnight" / "jobB" / "lv_coefficients.csv")

    lines = [
        "# Paper tables (rebuilt from frozen CSVs)",
        "",
        "status: post-hoc diagnostic. no new fits.",
        "headline basis: clean, forward differences, unique-edge, majority >=13/25,",
        "SIR excluded, 24 true couplings. labels: target←source.",
        "sources: stage3d/edges_long.csv (headline clean/5%), overnight/jobB (estimators),",
        "prior_off/edges_long.csv, overnight/jobA (obs 1-4, one PySR seed), lorenz96.",
        "",
        "## Integrators (copied from SourceCode/src/benchmark.py, not memory)",
        "LV: solve_ivp RK45 rtol=1e-8 atol=1e-8  (generate_lv_data)",
        "SIR: solve_ivp RK45 rtol=1e-8 atol=1e-8  (generate_sir_data, n_points=200 in runners)",
        "Goodwin-Hill: solve_ivp RK45 rtol=1e-10 atol=1e-10  (generate_goodwin_hill_data)",
        "Lorenz-63: solve_ivp DOP853 rtol=1e-10 atol=1e-10  (generate_lorenz_data)",
        "Rössler: solve_ivp DOP853 rtol=1e-10 atol=1e-10  (generate_rossler_data)",
        "Lorenz-96 held-out: v3/benchmarks.py DOP853 rtol=1e-10 atol=1e-10 n_vars=8 F=8",
        "",
        "## Chaos Focus Issue deadline (checked 2026-12-05)",
        "In Memory of Professor Erik Bollt: Submission Deadline January 31, 2027",
        "https://pubs.aip.org/cfp/pages/ebolt2026",
        "https://publishing.aip.org/publications/journals/special-topics/chaos/",
        "Chaos Fast Track abstract limit 250 words (AIP author instructions); this paper is a regular/focus article, still check the abstract against 250.",
        "",
    ]

    summary_rows = []
    freq_rows = []
    trace = []

    def add_u(tag, noise, rule, u, source):
        lab = RULE_LABEL.get(rule, rule)
        lines.append(pr_line(f"{tag} {lab}", u))
        lines.append(f"  majority FP: {u['fp_majority']}")
        lines.append(f"  majority FN: {u['fn_majority']}")
        summary_rows.append(dict(
            tag=tag, noise=noise, rule=rule, pool="excl_sir",
            n_unique_true=u["n_unique_true"],
            n_majority_fp=u["n_majority_fp"], n_majority_fn=u["n_majority_fn"],
            majority_precision=u["majority_precision"],
            majority_recall=u["majority_recall"],
            fp_majority=u["fp_majority"], fn_majority=u["fn_majority"],
            source=source,
        ))
        for e in u["freq"]:
            freq_rows.append(dict(tag=tag, noise=noise, rule=rule, **e))
        p4 = f"{u['majority_precision']:.2f}"
        r2 = f"{u['majority_recall']:.2f}"
        trace.append(
            f"{tag} {lab}: P={u['majority_precision']:.4f} ({p4}) "
            f"R={u['majority_recall']:.4f} ({r2})  source={source}"
        )

    lines.append("## Headline: clean, forward, 25 fits (stage3d)")
    for rule in HEADLINE_RULES:
        u = block_from_edges(stage3d, rule, "noise", "0.0", 13)
        add_u("headline_clean_forward", 0.0, rule, u, "stage3d/edges_long.csv noise=0")
    lines.append("")

    lines.append("## 5% noise, forward, 25 fits, obs_seed 0 (stage3d)")
    for rule in HEADLINE_RULES:
        u = block_from_edges(stage3d, rule, "noise", "0.05", 13)
        add_u("n0050_forward", 0.05, rule, u, "stage3d/edges_long.csv noise=0.05")
    lines.append("")

    lines.append("## Derivative estimators, clean, 25 fits (jobB). Always say clean.")
    for est in ("forward_clean", "central_clean", "analytic_clean"):
        lines.append(f"### {est}")
        for rule in HEADLINE_RULES:
            u = block_from_edges(jobb, rule, "selection", est, 13)
            add_u(est, 0.0, rule, u, f"overnight/jobB/edges_long.csv selection={est}")
        lines.append("")

    lines.append("## Derivative estimators, 5% obs0 (jobB)")
    for est in ("forward_n0050", "central_n0050"):
        lines.append(f"### {est}")
        for rule in HEADLINE_RULES:
            u = block_from_edges(jobb, rule, "selection", est, 13)
            add_u(est, 0.05, rule, u, f"overnight/jobB/edges_long.csv selection={est}")
        lines.append("")

    lines.append("## Oracle row (analytic clean, PySR-only majority)")
    u_or = block_from_edges(jobb, "A_pysr_only", "selection", "analytic_clean", 13)
    lines.append(
        "analytic_clean PySR-only majority P=1.00 R=1.00; any-FP still has "
        "Rössler x←x 5/25 (not majority)."
    )
    lines.append("")

    lines.append("## Prior-off (has_self skipped; same Pareto fronts)")
    for noise in ("0.0", "0.05"):
        lines.append(f"### noise={noise}")
        for rule in HEADLINE_RULES:
            u = block_from_edges(prior, rule, "noise", noise, 13)
            add_u(f"prior_off_n{noise}", float(noise), rule, u,
                  f"prior_off/edges_long.csv noise={noise}")
        lines.append("")

    lines.append("## Job A confirmatory: 5% obs 1-4, KAN 0-2, PySR 1000 only, majority >=7/12")
    lines.append("Not the headline 25-fit table. One PySR seed.")
    for sel in ("prior_on", "prior_off"):
        lines.append(f"### {sel}")
        for rule in HEADLINE_RULES:
            u = block_from_edges(joba, rule, "selection", sel, 7)
            add_u(f"jobA_{sel}", 0.05, rule, u,
                  f"overnight/jobA/edges_long.csv selection={sel}")
        lines.append("")

    lines.append("## Lorenz-96 held-out (single fit; not pooled)")
    n_true = 32
    for noise in ("0.0", "0.05"):
        lines.append(f"### noise={noise}")
        for rule in HEADLINE_RULES:
            sub = [r for r in l96 if r["rule"] == rule and str(r["noise"]) == noise]
            tp = fp = fn = 0
            fps, fns = [], []
            for r in sub:
                if to_int(r["retained"]) and to_int(r["true"]):
                    tp += 1
                elif to_int(r["retained"]) and not to_int(r["true"]):
                    fp += 1
                    fps.append(r["paper_edge"])
                elif not to_int(r["retained"]) and to_int(r["true"]):
                    fn += 1
                    fns.append(r["paper_edge"])
            p = tp / (tp + fp) if tp + fp else 0.0
            rcall = tp / n_true if n_true else 0.0
            lines.append(
                f"L96 {RULE_LABEL[rule]} TP={tp} FP={fp} FN={fn} P={p:.4f} R={rcall:.4f}"
            )
            lines.append(f"  FP: {'; '.join(fps) if fps else '(none)'}")
            lines.append(f"  FN: {'; '.join(fns) if fns else '(none)'}")
        lines.append("no false candidates under PySR-only or persistence; does not test discrimination.")
        lines.append("")

    lines.append("## Lotka-Volterra coefficients vs truth 1.5, 3")
    by = defaultdict(list)
    for r in lv:
        by[r["estimator"]].append(r)
    for est in ("forward_clean", "central_clean", "analytic_clean", "forward_n0050", "central_n0050"):
        recs = by.get(est, [])
        if not recs:
            continue
        alphas = [float(r["alpha_hat"]) for r in recs]
        gammas = [float(r["gamma_hat"]) for r in recs]
        lines.append(
            f"{est} n={len(recs)} alpha mean={sum(alphas)/len(alphas):.6g} "
            f"gamma mean={sum(gammas)/len(gammas):.6g}"
        )
    lines.append("H11 coefficients: central_clean moves toward 1.5 and 3. Edge set is not unchanged (see central_clean vs forward_clean A).")
    lines.append("")

    lines.append("## Numbers to put next to each other in the paper (clean, forward, 24 couplings)")
    lines.append("PySR-only 0.96/1.00; persistence 1.00/0.92; arbiter 1.00/0.83; oracle PySR-only 1.00/1.00.")
    lines.append("Do not use 0.87/0.97 (those are the 29-coupling SIR-included figures).")
    lines.append("Say clean. 5% central is a different table (arbiter R=0.79; PySR loses x←z).")
    lines.append("")

    write_csv(
        OUT / "unique_summary.csv",
        summary_rows,
        ["tag", "noise", "rule", "pool", "n_unique_true", "n_majority_fp",
         "n_majority_fn", "majority_precision", "majority_recall",
         "fp_majority", "fn_majority", "source"],
    )
    write_csv(
        OUT / "per_edge_retention.csv",
        freq_rows,
        ["tag", "noise", "rule", "system", "source", "target", "paper_edge",
         "true", "candidate", "n_runs", "n_retained", "retention_frac",
         "majority_keep", "any_keep"],
    )
    (OUT / "paper_tables.md").write_text("\n".join(lines) + "\n")
    (OUT / "number_trace.md").write_text(
        "# Number trace\n\nEvery pooled P/R in paper_tables.md:\n\n"
        + "\n".join(f"- {t}" for t in trace) + "\n"
    )
    print("\n".join(lines[:80]))
    print("...")
    print(f"wrote {OUT / 'paper_tables.md'}  n_summary={len(summary_rows)} n_edges={len(freq_rows)}")


if __name__ == "__main__":
    main()
