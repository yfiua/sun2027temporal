# sun2027temporal
Reproducible code and results for the paper "Temporal reinforcement and homophily shape the persistence of human contact".

## Environment

The repository is tested with Ubuntu 22.04.5, Python 3.12.16 and R 4.6.1.
The Python environment is defined in `requirements.txt`.
For the R environment, `sessionInfo` shows the output of `sessionInfo()`.

[`stu`](https://github.com/kunegis/stu) is used for build automation.

Although some random seeds are fixed in the code, bit-to-bit reproducibility is not achievable due to various reasons (e.g., different platforms, compilers, solvers, etc.) and is never the aim.

## Folder structure

* `conferences`: Preprocessing and plotting code for the conferences dataset.
* `schools`: Preprocessing and plotting code for the school datasets.
* `rstan`: Models for conferences dataset and results.
* `rstan-schools`: Models for school datasets and results.
* `prior-*`: Models with more informative priors for conferences dataset and results.
* `simulation`: Simulation code.
* `ppc`: Posterior predictive checks.
* `utils`: Utility functions.

## Execution

1. Configure the Python and R environment (\*nix is strongly recommended)
2. Get and preprocess the datasets (see `conferences/` and `schools/`)
3. Go to corresponding directories to perform the analyses

## Authors

* [Jun Sun](https://orcid.org/0000-0002-4789-7316)\*
* Maximilian Linde
* Fariba Karimi
