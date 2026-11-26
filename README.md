# Does nanobody ensemble spread track crystallographic H3 error?

Five GFP- or lysozyme-binding VHH structures represented three sequence families at a 90% identity threshold. Framework-aligned H3 RMSD ranged from 0.22 to 0.67 Å. Five structures support a descriptive comparison only.

![Does nanobody ensemble spread track crystallographic H3 error?](results/confidence_vs_error.png)

## Study design

Curate one chain per PDB entry and check that its observed sequence is contiguous in the deposited polymer. Apply IMGT numbering using ANARCII. Run all four NanoBodyBuilder2 ensemble weights. Superpose the top unrefined trace on framework Cα atoms, excluding all three CDRs, then compare H3 RMSD with root-mean-square ensemble spread at IMGT positions 105–117.

Several structures are close relatives and all predate the checkpoint. Training overlap is possible. The points cannot establish prospective uncertainty calibration. Coordinate and weight files stay in the local cache.

## Reproduce

Use Python 3.12 from this directory in a fresh virtual environment. The analysis downloads the cited public inputs on its first run. Set `BSC_CACHE` to reuse an existing private cache. The offline tests run with the core dependencies.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python -m pip install -r requirements-model.txt
python analysis.py
python coverage.py
```

The checksum command verifies the committed release. Reruns can change benchmark timings, compressed file timestamps and rendered graphics.

## Data and results

- [Primary results](results/loop_errors.csv)
- [All output tables and figures](results/)
- [Input provenance and checksums](data/sources.json)
- [Protocol](docs/protocol.md)
- [Original data or method](https://doi.org/10.1038/s42003-023-04927-7)

The MIT license covers repository code. Original datasets, model weights and structural coordinates retain the terms of their providers. Only aggregate results are redistributed here.


The [coverage table](results/family_coverage.csv) orders three sequence families by mean ensemble spread and reports the average H3 error among retained families.
