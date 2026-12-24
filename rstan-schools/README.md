# Models and analyses - Schools

Models and analyses of the school datasets (Supplementary Note 8).

* `deps.results`: Bayesian model comparison of the five models from Mechanisms I and II (Supplementary Table S7)
* `deps.results.homophily`, `deps.results.homophily-null`: Bayesian model comparison and null models for assessing intergroup differences in contact duration (Supplementary Figure S8)
* `deps.results.cox`, `deps.results.beta-interval`: Cox proportional hazard regression for assessing homophily in contact duration (Supplementary Figure S9)
* `deps.results.ph-test`, `deps.results.rmst`: Proportional-hazards assumption test and Restricted Mean Survival Time (RMST) test (Supplementary Note 9)

Results are also included. To perform a clean execution, first run

```
stu @clean
```

## Execution

The data is assumed to be preprocessed (see `/schools/`).
To run the whole analysis, use

```
stu
```

To plot the results, run

```
stu @plots
```
