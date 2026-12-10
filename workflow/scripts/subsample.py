import sys

import numpy as np
import pandas as pd


with open(snakemake.log[0], "w") as log_f:
    sys.stderr = log_f
    sys.stdout = log_f

metadata = pd.read_csv(snakemake.input.metadata, index_col=0)
condition_column = snakemake.params.condition_column
test = snakemake.params.test
reference = snakemake.params.reference
plate_column = snakemake.params.plate_column
plate_strategy = snakemake.params.plate_strategy
n = int(snakemake.params.n)
seed = int(snakemake.params.seed)

if n < 1:
    raise ValueError("n deve essere un numero positivo")

selected_frames = []

for group_number, group in enumerate((test, reference)):
    candidates = metadata.loc[metadata[condition_column] == group].copy()
    if len(candidates) < n:
        raise ValueError(
            f"Il gruppo {group} ha {len(candidates)} campioni, meno dei {n} richiesti"
        )

    if plate_strategy == "stratified" and plate_column in candidates.columns:
        plate_counts = candidates[plate_column].value_counts()
        proportions = plate_counts / plate_counts.sum()
        exact = n * proportions
        allocations = np.floor(exact).astype(int)

        remaining = n - allocations.sum()
        if remaining > 0:
            remainder_order = (
                (exact - allocations)
                .sort_values(ascending=False)
                .index
            )
            for plate in remainder_order[:remaining]:
                allocations[plate] += 1

        plate_frames = []
        for plate_number, plate in enumerate(plate_counts.index):
            amount = int(allocations.loc[plate])
            if amount == 0:
                continue
            plate_candidates = candidates.loc[candidates[plate_column] == plate]
            plate_frames.append(
                plate_candidates.sample(
                    n=amount,
                    random_state=seed + group_number * 1000 + plate_number,
                )
            )

        group_sample = pd.concat(plate_frames)
    else:
        group_sample = candidates.sample(
            n=n,
            random_state=seed + group_number,
        )

    selected_frames.append(group_sample)

subsample = pd.concat(selected_frames).sort_index()
subsample.to_csv(snakemake.output.samples, sep="\t")

print(
    f"Subcampione n={n}, seed={seed}: "
    f"{len(subsample)} campioni totali"
)
print(subsample[condition_column].value_counts().to_string())