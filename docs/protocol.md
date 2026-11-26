# Analysis protocol

## Question

Does nanobody ensemble spread track crystallographic H3 error?

## Population, analysis and validation

Curate one chain per PDB entry and check that its observed sequence is contiguous in the deposited polymer. Apply IMGT numbering using ANARCII. Run all four NanoBodyBuilder2 ensemble weights. Superpose the top unrefined trace on framework Cα atoms, excluding all three CDRs, then compare H3 RMSD with root-mean-square ensemble spread at IMGT positions 105–117.

## Interpretation and scope

Several structures are close relatives and all predate the checkpoint. Training overlap is possible. The points cannot establish prospective uncertainty calibration. Coordinate and weight files stay in the local cache.

## Primary output

[loop_errors.csv](../results/loop_errors.csv)

## Source

[Study or method](https://doi.org/10.1038/s42003-023-04927-7)


The [coverage table](../results/family_coverage.csv) orders three sequence families by mean ensemble spread and reports the average H3 error among retained families.
