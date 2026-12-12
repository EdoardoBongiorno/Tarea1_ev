import re
import sys
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

log_f = open(snakemake.log[0], "w", buffering=1)
sys.stderr = log_f
sys.stdout = log_f

pattern = re.compile(r"n([0-9]+)_s([0-9]+)")
rows = []

for path in snakemake.input.benchmarks:
    match = pattern.search(str(path))
    if not match:
        continue
    n = int(match.group(1))
    seed = int(match.group(2))
    df = pd.read_csv(path, sep="\t")
    rows.append(
        {
            "n": n,
            "seed": seed,
            "seconds": float(df["s"].iloc[0]),
            "max_rss_mb": float(df["max_rss"].iloc[0]),
        }
    )

bench_df = pd.DataFrame(rows).sort_values(["n", "seed"]).reset_index(drop=True)

fig, ax = plt.subplots(figsize=(7, 4.5))
sns.lineplot(
    data=bench_df,
    x="n",
    y="seconds",
    errorbar="sd",
    marker="o",
    err_style="bars",
    err_kws={"capsize": 4},
    ax=ax,
)
sns.scatterplot(
    data=bench_df,
    x="n",
    y="seconds",
    color="black",
    alpha=0.5,
    s=35,
    ax=ax,
)
ax.set_title("Tiempo de ejecución de DESeq2 frente a n")
ax.set_xlabel("Muestras por grupo (n)")
ax.set_ylabel("Tiempo de ejecución (s)")
ax.set_xticks(sorted(bench_df["n"].unique()))
ax.grid(True, linestyle="--", alpha=0.4)
plt.tight_layout()
plt.savefig(snakemake.output.png, dpi=300)
plt.close()