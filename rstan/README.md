# Models and analyses - Conferences

Models and analyses of the conferences dataset.

* `deps.results`: Bayesian model comparison of the five models from Mechanisms I and II (Table 1, Supplementary Note 3)
* `deps.results.homophily`, `deps.results.homophily-null`: Bayesian model comparison and null models for assessing intergroup differences in contact duration (Figure 5)
* `deps.results.cox`, `deps.results.beta-interval`: Cox proportional hazard regression for assessing homophily in contact duration (Figure 6)
* `deps.results.ph-test`: Proportional-hazards assumption test (Supplementary Note 9)
* `deps.results.rmst`: Restricted Mean Survival Time (RMST) test (Supplementary Figure S10)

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
