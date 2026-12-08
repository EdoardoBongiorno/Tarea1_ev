import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

with open(snakemake.log[0], "w") as log_f:
    sys.stderr = log_f
    sys.stdout = log_f

    top_n = int(snakemake.params.top_terms)
    in_path = snakemake.input.table
    out_path = snakemake.output.plot

    df = pd.read_csv(in_path, sep="\t")

    if df.empty or "Term" not in df.columns:
        print(
            f"Empty table or missing column 'Term' in {in_path}; "
            "Creating informative figure without terms."
        )
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.axis("off")
        ax.text(
            0.5,
            0.5,
            f"No enriched terms\n({snakemake.wildcards.subset} | {snakemake.wildcards.direction} | {snakemake.wildcards.library})",
            ha="center",
            va="center",
            fontsize=11,
        )
        plt.tight_layout()
        plt.savefig(out_path, dpi=300)
        plt.close()
        sys.exit(0)

    pval_col = "Adjusted P-value" if "Adjusted P-value" in df.columns else "P-value"
    df = df.dropna(subset=["Term", pval_col]).copy()
    df[pval_col] = pd.to_numeric(df[pval_col], errors="coerce")
    df = df.dropna(subset=[pval_col])

    if df.empty:
        print(
            f"No valid numeric p-values in {in_path}; "
            "Creating informative figure without terms."
        )
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.axis("off")
        ax.text(
            0.5,
            0.5,
            f"No valid enrichment terms\n({snakemake.wildcards.subset} | {snakemake.wildcards.direction} | {snakemake.wildcards.library})",
            ha="center",
            va="center",
            fontsize=11,
        )
        plt.tight_layout()
        plt.savefig(out_path, dpi=300)
        plt.close()
        sys.exit(0)

    df = df.sort_values(pval_col, ascending=True).head(top_n)
    df["neg_log10_pval"] = -np.log10(df[pval_col].clip(lower=1e-300))
    df["short_term"] = df["Term"].astype(str).apply(
        lambda t: t if len(t) <= 60 else t[:57] + "..."
    )
    df = df.iloc[::-1]

    fig, ax = plt.subplots(figsize=(8, max(4, 0.45 * len(df) + 1.5)))
    ax.barh(df["short_term"], df["neg_log10_pval"], color="#2b5c8f")
    ax.set_xlabel(f"-log10({pval_col})")
    ax.set_ylabel("Term")
    ax.set_title(
        f"Enrichr ({snakemake.wildcards.subset}, {snakemake.wildcards.direction}, {snakemake.wildcards.library})"
    )
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()
    print(f"Saved {len(df)} terms in {out_path}")