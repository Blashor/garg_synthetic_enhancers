#!/usr/bin/env python3
"""

GENERATED WITH ChatGPT 6.0

Reconstruct the October 24, 2026 PEP/INSIDE ROC and PR analysis.

Reconstructed December 19, 2026 from the original input, archived numerical
outputs, and the earlier generate_basenji_OR36_curves.py. This is NOT the
historical source script. The numerical curves and metrics have been validated
against the saved PEP_OR47_28_ROC_PR_analysis.zip; plotting style is recreated.

Input: headerless, whitespace-separated t1_ce_43_scatter.txt
  column 1: log2(1 + experimental OR)
  column 2: log2(1 + continuous predicted score)
Classify experimental OR >= 47.28 as positive; do not threshold predictions.
All rows are included. The input does not independently identify the original
chromosomes or document the upstream bin selection.


Requires numpy, scikit-learn, matplotlib.
"""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import (
    auc,
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)

PRIMARY_CUTOFF = 47.28
SENSITIVITY_CUTOFFS = (36.0, PRIMARY_CUTOFF, 50.0)


def calculate(experimental, predicted, cutoff):
    log_cutoff = np.log2(1.0 + cutoff)
    positive = experimental >= log_cutoff
    if len(np.unique(positive)) != 2:
        raise ValueError(f"Both classes required at OR >= {cutoff}")
    fpr, tpr, _ = roc_curve(positive, predicted)
    precision, recall, _ = precision_recall_curve(positive, predicted)
    metrics = {
        "threshold_or": cutoff,
        "threshold_log2_or_plus1": log_cutoff,
        "n_total": len(positive),
        "n_positive": int(positive.sum()),
        "n_negative": int((~positive).sum()),
        "positive_fraction": float(positive.mean()),
        "auroc": roc_auc_score(positive, predicted),
        "pr_auc": auc(recall, precision),
        "average_precision": average_precision_score(positive, predicted),
    }
    return metrics, fpr, tpr, recall, precision


def write_rows(path, fields, rows):
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def draw_roc(ax, m, fpr, tpr):
    ax.plot(fpr, tpr, color="#234A70", lw=2)
    ax.plot([0, 1], [0, 1], ls="--", color="0.55", lw=1)
    ax.set(
        xlabel="False-positive rate",
        ylabel="True-positive rate",
        title=f"ROC (AUROC = {m['auroc']:.3f})",
        xlim=(0, 1),
        ylim=(0, 1.01),
    )


def draw_pr(ax, m, recall, precision):
    ax.plot(recall, precision, color="#0C8078", lw=2)
    ax.axhline(m["positive_fraction"], ls="--", color="0.55", lw=1)
    ax.set(
        xlabel="Recall",
        ylabel="Precision",
        title=f"Precision–recall (PR-AUC = {m['pr_auc']:.3f})",
        xlim=(0, 1),
        ylim=(0, 1.01),
    )


def save(fig, outdir, stem):
    for ext in ("pdf", "svg", "png"):
        fig.savefig(outdir / f"{stem}.{ext}", dpi=300, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", default=Path("../data/t1_ce_43_scatter.txt"), type=Path)
    p.add_argument("--outdir", type=Path, default=Path("../figures"))
    args = p.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    dat = np.loadtxt(args.input)
    if dat.ndim != 2 or dat.shape[1] != 2 or not np.isfinite(dat).all():
        raise ValueError("Expected two finite numeric columns.")
    experimental, predicted = dat.T
    m, fpr, tpr, recall, precision = calculate(experimental, predicted, PRIMARY_CUTOFF)
    write_rows(args.outdir / "metrics.tsv", list(m), [m])
    np.savetxt(
        args.outdir / "roc_curve_points.tsv",
        np.column_stack([fpr, tpr]),
        delimiter="\t",
        header="fpr\ttpr",
        comments="",
        fmt="%.17g",
    )
    np.savetxt(
        args.outdir / "pr_curve_points.tsv",
        np.column_stack([recall, precision]),
        delimiter="\t",
        header="recall\tprecision",
        comments="",
        fmt="%.17g",
    )
    fields = ["or_cutoff", "n_positive", "positive_fraction", "auroc", "pr_auc", "average_precision"]
    rows = []
    for cutoff in SENSITIVITY_CUTOFFS:
        s, *_ = calculate(experimental, predicted, cutoff)
        rows.append({"or_cutoff": cutoff, **{k: s[k] for k in fields[1:]}})
    write_rows(args.outdir / "cutoff_sensitivity.tsv", fields, rows)

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig, ax = plt.subplots(figsize=(5, 4.25), constrained_layout=True)
    draw_roc(ax, m, fpr, tpr)
    save(fig, args.outdir, "ROC_OR47_28")
    fig, ax = plt.subplots(figsize=(5, 4.25), constrained_layout=True)
    draw_pr(ax, m, recall, precision)
    save(fig, args.outdir, "PR_OR47_28")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.25), constrained_layout=True)
    draw_roc(axes[0], m, fpr, tpr)
    draw_pr(axes[1], m, recall, precision)
    save(fig, args.outdir, "ROC_PR_OR47_28_combined")
    for k, v in m.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
