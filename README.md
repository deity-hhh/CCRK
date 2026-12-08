# CCRK

Official MATLAB implementation of **Beyond Co-Association: Contextual Cluster-Relation Kernel Learning for Ensemble Clustering (AAAI 2027)**.

## Overview

CCRK enriches base-partition representations through contextual cluster-relation mining and enables exact cluster-space computation without constructing dense sample-level kernels.

## Requirements

- MATLAB R2016b or later
- Statistics and Machine Learning Toolbox

## Repository Structure

- `CCRK.m`: Core implementation of CCRK.
- `demo.m`: Example script for running CCRK.
- `utils/`: Evaluation metrics and auxiliary functions.
- `datasets/`: Benchmark base-partition pools and reference labels.

## Large-scale Dataset

SVHN-Extra is provided separately via GitHub Releases
due to its file size.

[Download SVHN-Extra (MAT file)](https://github.com/deity-hhh/CCRK/releases/download/v1.0.0/SVHNExtra_531131n_3072d_10c_LKM200.mat)

Place the downloaded file in the `datasets/` directory
before running `demo.m`.

## Usage

1. Download or clone this repository.
2. Open the repository directory in MATLAB.
3. Set `DATASET_NAME` in `demo.m` to the desired dataset filename.
4. Run `demo.m`.

The input MAT file should contain `BPs` (base partitions) and `Y` (reference labels).

By default, 20 base partitions are randomly sampled from a pool of 200 partitions in each of ten runs. Results are evaluated using ACC, NMI, and ARI and automatically saved in the `results/` directory.

## Citation

Bibliographic information will be updated upon publication.

## License

The original source code is released under the MIT License. Third-party datasets are subject to their respective licenses.
