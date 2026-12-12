import re
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr

log_f = open(snakemake.log[0], "w", buffering=1)
sys.stderr = log_f
sys.stdout = log_f

full_de = pd.read_csv(snakemake.input.full_de, sep="\t")
full_all = pd.read_csv(snakemake.input.full_all, sep="\t").set_index("gene")
F = set(full_de["gene"].dropna())

pattern = re.compile(r"n([0-9]+)_s([0-9]+)")
rows = []

for de_path, all_path in zip(snakemake.input.sub_de, snakemake.input.sub_all):
    match = pattern.search(str(de_path))
    if not match:
        raise ValueError(f"Percorso non riconosciuto: {de_path}")
    n = int(match.group(1))
    seed = int(match.group(2))

    sub_de = pd.read_csv(de_path, sep="\t")
    sub_all = pd.read_csv(all_path, sep="\t").set_index("gene")
    S = set(sub_de["gene"].dropna())

    n_de = len(S)
    inter = len(S & F)
    union = len(S | F)

    sensitivity = inter / len(F) if len(F) > 0 else np.nan
    fdp = len(S - F) / len(S) if len(S) > 0 else np.nan
    jaccard = inter / union if union > 0 else np.nan

    common_genes = full_all.index.intersection(sub_all.index)
    valid = (
        full_all.loc[common_genes, "log2FoldChange"].notna()
        & sub_all.loc[common_genes, "log2FoldChange"].notna()
    )
    common_genes = common_genes[valid]
    if len(common_genes) > 1:
        rho, _ = spearmanr(
            sub_all.loc[common_genes, "log2FoldChange"],
            full_all.loc[common_genes, "log2FoldChange"],
        )
    else:
        rho = np.nan

    rows.append(
        {
            "n": n,
            "seed": seed,
            "n_de": n_de,
            "sensitivity": sensitivity,
            "fdp": fdp,
            "jaccard": jaccard,
            "spearman_lfc": rho,
        }
    )

metrics_df = pd.DataFrame(rows).sort_values(["n", "seed"]).reset_index(drop=True)
metrics_df.to_csv(snakemake.output.tsv, sep="\t", index=False, na_rep="NA")

# Figura: ciascuna metrica rispetto a n (media +- deviazione standard)
metric_cols = [
    ("n_de", "Genes DE (|S|)"),
    ("sensitivity", "Sensitivity (|S ∩ F| / |F|)"),
    ("fdp", "FDP (|S \\ F| / |S|)"),
    ("jaccard", "Jaccard (|S ∩ F| / |S ∪ F|)"),
    ("spearman_lfc", "Spearman log2FC (ρ)"),
]

fig, axes = plt.subplots(2, 3, figsize=(14, 8))
axes = axes.flatten()

for idx, (col, title) in enumerate(metric_cols):
    ax = axes[idx]
    sns.lineplot(
        data=metrics_df,
        x="n",
        y=col,
        errorbar="sd",
        marker="o",
        err_style="bars",
        err_kws={"capsize": 4},
        ax=ax,
    )
    sns.scatterplot(
        data=metrics_df,
        x="n",
        y=col,
        color="black",
        alpha=0.5,
        s=30,
        ax=ax,
    )
    ax.set_title(title)
    ax.set_xlabel("Muestras por grupo (n)")
    ax.set_ylabel(col)
    ax.set_xticks(sorted(metrics_df["n"].unique()))
    ax.grid(True, linestyle="--", alpha=0.4)

axes[-1].axis("off")
plt.tight_layout()
plt.savefig(snakemake.output.png, dpi=300)
plt.close()