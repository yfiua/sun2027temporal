# sun2027temporal
Reproducible code and results for the paper "Temporal reinforcement and homophily shape the persistence of human contact".

## Environment

The repository is tested with Python 3.12.16 and R 4.6.1.
The Python environment is defined in `requirements.txt`.

[`stu`](https://github.com/kunegis/stu) is used for build automation.

## Folder structure

* `conferences`: Preprocessing and plotting code for the conferences dataset.
* `schools`: Preprocessing and plotting code for the school datasets.
* `rstan`: Models for conferences dataset and results.
* `rstan-schools`: Models for school datasets and results.
* `prior-*`: Models with more informative priors for conferences dataset and results.
* `simulation`: Simulation code.
* `ppc`: Posterior predictive checks.
* `utils`: Utility functions.
