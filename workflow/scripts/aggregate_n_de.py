import re
import sys

import pandas as pd


with open(snakemake.log[0], "w") as log_f:
    sys.stderr = log_f
    sys.stdout = log_f

rows = []
pattern = re.compile(r"n([0-9]+)_s([0-9]+)")

for path in snakemake.input:
    match = pattern.search(str(path))
    if not match:
        raise ValueError(f"Percorso subcampione non riconosciuto: {path}")

    n = int(match.group(1))
    seed = int(match.group(2))
    de_genes = pd.read_csv(path, sep="\t")
    rows.append({"n": n, "seed": seed, "n_de": len(de_genes)})

summary = pd.DataFrame(rows, columns=["n", "seed", "n_de"])
summary = summary.sort_values(["n", "seed"]).reset_index(drop=True)
summary.to_csv(snakemake.output[0], sep="\t", index=False)

print(summary.to_string(index=False))