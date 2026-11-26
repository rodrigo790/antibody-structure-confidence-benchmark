"""Selective error versus coverage for three crystallographic sequence families."""

import pandas as pd
from inputs import OUT


def main():
    df = pd.read_csv(OUT / "loop_errors.csv")
    fam = (
        df.groupby("domain_family_90pct")
        .agg(
            structures=("pdb", "size"),
            mean_H3_error_A=("observed_H3_RMSD_A", "mean"),
            mean_ensemble_spread_A=("ensemble_H3_spread_A", "mean"),
        )
        .sort_values("mean_ensemble_spread_A")
    )
    fam["retained_families"] = range(1, len(fam) + 1)
    fam["coverage"] = fam.retained_families / len(fam)
    fam["mean_retained_error_A"] = fam.mean_H3_error_A.expanding().mean()
    fam.to_csv(OUT / "family_coverage.csv")


if __name__ == "__main__":
    main()
