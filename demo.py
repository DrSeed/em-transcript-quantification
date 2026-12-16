"""Quantify simulated isoforms three ways and compare with the known truth.
Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from em_quant import (simulate_transcriptome, unique_only, rescue_uniform,
                      em_quantify)

SEED = 5
N_REPS = 5
METHODS = ["unique-only", "uniform rescue", "EM"]


def estimates(classes, n_tx, eff_len):
    est_em, history = em_quantify(classes, n_tx, eff_len)
    return {
        "unique-only": unique_only(classes, n_tx, eff_len),
        "uniform rescue": rescue_uniform(classes, n_tx, eff_len),
        "EM": est_em,
    }, history


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows, panel = [], None
    for rep in range(N_REPS):
        truth, classes = simulate_transcriptome(rng)
        n_tx = len(truth["true_tpm"])
        eff_len = truth["eff_length"].astype(float)
        est, history = estimates(classes, n_tx, eff_len)
        true_tpm = truth["true_tpm"]
        for name in METHODS:
            e = est[name]
            rel = np.abs(e - true_tpm) / true_tpm
            rows.append(dict(
                rep=rep, method=name,
                pearson_log=float(np.corrcoef(np.log1p(true_tpm), np.log1p(e))[0, 1]),
                spearman=float(spearmanr(true_tpm, e).statistic),
                median_rel_error=float(np.median(rel)),
                median_rel_error_ambiguous=float(np.median(rel[truth["ambiguity"] > 0.5])),
                zero_calls=int((e == 0).sum()),
            ))
        if rep == 0:
            panel = (truth, est, history)
    df = pd.DataFrame(rows)

    summary = (df.groupby("method", as_index=False)
                 .agg(pearson_log=("pearson_log", "mean"),
                      spearman=("spearman", "mean"),
                      median_rel_error=("median_rel_error", "mean"),
                      median_rel_error_ambiguous=("median_rel_error_ambiguous", "mean"),
                      zero_calls=("zero_calls", "mean"))
                 .sort_values("median_rel_error"))
    summary.to_csv("results/summary.csv", index=False)

    truth, est, history = panel
    true_tpm = truth["true_tpm"]
    hist = pd.DataFrame(history)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    for name, colour in (("unique-only", "#C44E52"), ("EM", "#4C72B0")):
        ax.scatter(true_tpm, np.maximum(est[name], 1e-2), s=10, alpha=0.6,
                   label=name, color=colour)
    lim = [true_tpm.min() * 0.5, true_tpm.max() * 2]
    ax.plot(lim, lim, "k--", lw=1, label="truth")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("True TPM")
    ax.set_ylabel("Estimated TPM")
    ax.set_title("Estimated vs true abundance")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")

    ax = axes[1]
    bins = [0, 0.01, 0.3, 0.6, 0.9]
    labels = ["unique\n(0%)", "low\n(0-30%)", "medium\n(30-60%)", "high\n(60-90%)"]
    binned = pd.cut(truth["ambiguity"], bins=bins, labels=labels,
                    include_lowest=True)
    width = 0.26
    x = np.arange(len(labels))
    for i, name in enumerate(METHODS):
        rel = np.abs(est[name] - true_tpm) / true_tpm
        med = pd.Series(rel).groupby(binned, observed=False).median()
        ax.bar(x + (i - 1) * width, med.reindex(labels).values * 100, width,
               label=name)
    ax.set_xticks(x, labels, fontsize=8)
    ax.set_xlabel("Share of a gene's reads that are ambiguous")
    ax.set_ylabel("Median error (% of true TPM)")
    ax.set_title("Where the methods differ")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    ax = axes[2]
    ax.semilogy(hist.iteration, hist.max_change, "-", color="#4C72B0")
    ax.set_xlabel("EM iteration")
    ax.set_ylabel("Largest change in any abundance")
    ax.set_title(f"EM converged in {len(hist)} iterations")
    ax.grid(alpha=0.3, which="both")
    ax2 = ax.twinx()
    ax2.plot(hist.iteration, hist.loglik, "--", color="#DD8452")
    ax2.set_ylabel("Log-likelihood", color="#DD8452")
    ax2.tick_params(axis="y", labelcolor="#DD8452")

    fig.suptitle("Multimapping reads are information, not contamination",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    by_bin = pd.DataFrame({
        name: pd.Series(np.abs(est[name] - true_tpm) / true_tpm * 100)
                .groupby(binned, observed=False).median().reindex(labels)
        for name in METHODS})
    by_bin.index = [l.replace("\n", " ") for l in labels]
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print("\nmedian % error by ambiguity bin (replicate 0):")
    print(by_bin.to_string(float_format=lambda v: f"{v:.1f}"))
    tol = 1e-6 * abs(float(hist.loglik.iloc[-1]))
    print(f"\n{len(true_tpm)} transcripts; EM converged in {len(hist)} iterations")
    print("log-likelihood never fell (beyond float noise):",
          bool((hist.loglik.diff().dropna() >= -tol).all()),
          f"[worst step: {float(hist.loglik.diff().min()):.3f} on "
          f"{float(hist.loglik.iloc[-1]):,.0f}]")


if __name__ == "__main__":
    main()
