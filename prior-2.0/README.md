# Robustness test -- Models with informative priors $\mu_\alpha = 2.0$

Models and analyses of the conferences dataset using informative priors $\mu_\alpha = 2.0$ (Supplementary Note 7).

* `deps.results`: Bayesian model comparison of the five models from Mechanisms I and II (Supplementary Table S6)
* `deps.results.homophily`, `deps.results.homophily-null`: Bayesian model comparison and null models for assessing intergroup differences in contact duration (Supplementary Figure S7)

Results are also included. To perform a clean execution, first run

```
stu @clean
```

## Execution

The data is assumed to be preprocessed (see `/conferences/`).
To run the whole analysis, use

```
stu
```

To plot the results, run

```
stu @plots
```
