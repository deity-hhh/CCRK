# CCRK

Official MATLAB implementation of **Beyond Co-Association: Contextual Cluster-Relation Kernel Learning for Ensemble Clustering (AAAI 2027)**.

## Overview

CCRK enriches base-partition representations through contextual cluster-relation mining and transfers the learned relations to the sample space to improve consensus geometry.

By exploiting the shared assignment structure, CCRK reuses contingency statistics, performs exact cluster-space calibration, and recovers the sample-space spectral embedding from a reduced eigenproblem without explicitly constructing the sample-level consensus kernel or altering the consensus model.

## Requirements

- MATLAB R2016b or later
- Statistics and Machine Learning Toolbox

## Repository Structure

- `CCRK.m`: Core implementation of CCRK, including contextual accumulation, cluster-space calibration, exact spectral reduction, and embedding recovery.
- `demo.m`: Experimental settings, base-partition sampling, evaluation, and result export.
- `utils/`: Evaluation metrics and auxiliary functions.
- `datasets/`: Benchmark base-partition pools and reference labels.
- `results/`: Automatically generated experimental results.

## Large-scale Dataset

SVHN-Extra is provided separately via GitHub Releases due to its file size.

[Download SVHN-Extra (MAT file)](https://github.com/deity-hhh/CCRK/releases/download/v1.0.0/SVHNExtra_531131n_3072d_10c_LKM200.mat)

Place the downloaded file in the `datasets/` directory before running `demo.m`.

## Usage

1. Download or clone this repository.
2. Open the repository directory in MATLAB.
3. Set `DATASET_NAME` in `demo.m` to the desired dataset filename.
4. Run `demo.m`.

The input MAT file should contain `BPs` (base partitions) and `Y` (reference labels). Each sampled base partition must contain at least two nonempty clusters.

## Default Experimental Settings

| Parameter | Default |
|---|---|
| Base-partition pool size | 200 |
| Ensemble size | 20 |
| Number of runs | 10 |
| Sampling strategy | Random sampling without replacement |
| Sampling seeds | 20260813–20260822 |
| Spectral solver | Full reduced eigendecomposition (`eig`) |
| k-means seed | 1 |
| k-means restarts | 20 |
| Maximum k-means iterations | 200 |
| Computational thread limit | 1 |
| Estimated reduced workspace limit | 512 MiB |

All experimental parameters can be configured in `demo.m`. The workspace limit is an estimated allocation guard rather than a bound on peak process memory.

## Results

Clustering performance is evaluated using ACC, NMI, and ARI. Results are automatically saved as Excel workbooks in the `results/` directory.

Each workbook contains:

- `Summary`: Mean and sample standard deviation across runs.
- `Results`: Per-run clustering performance and execution times.
- `SelectedBPs`: Sampled base-partition indices and random seeds.
- `Setting`: Experimental configuration and timing definitions.

Clustering metrics are reported as fractions, and execution times are reported in seconds. Total runtime excludes data loading, base-partition sampling, evaluation, and result export.

## Citation

Bibliographic information will be updated upon publication.

## License

The original source code is released under the MIT License. Third-party datasets are subject to their respective licenses.
