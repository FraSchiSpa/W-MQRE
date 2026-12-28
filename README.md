# Weighted M-quantile random-effects regression (W-MQRE)

R code for the weighted M-quantile random-effects regression model proposed in:

> Schirripa Spagnolo, F., Salvati, N., D'Agostino, A., Nicaise, I. (2020). The use of sampling weights in M-quantile random-effects regression: an application to Programme for International Student Assessment mathematics scores. *Journal of the Royal Statistical Society: Series C (Applied Statistics)*, 69(4), 991–1012. https://doi.org/10.1111/rssc.12418

Preprint: [arXiv:1802.08004](https://arxiv.org/abs/1802.08004)

## What the code does

Survey data often have two levels, such as students within schools, and units selected with unequal probabilities. Ignoring the sampling weights can bias the estimates. This code fits a regression model that:

- describes different parts of the distribution of the response, not only its mean, by fitting the model at a chosen quantile (M-quantile regression);
- accounts for the grouping of the data with a random intercept for each group;
- uses the sampling weights of both levels, with two options for scaling the level-1 weights;
- limits the influence of outliers with the Huber function.

For the chosen quantile, the function `mqre_wt()` works in four steps:

1. it rescales the level-1 weights within each group;
2. it estimates the regression coefficients and the two variance components iteratively;
3. it computes their standard errors;
4. it predicts the random effect of each group.

## Files

| File | Content |
|---|---|
| `W-MQRE.R` | The method: defines the function `mqre_wt()`. Load it with `source()`; it produces no results by itself |
| `example_W-MQRE.R` | A worked example, and the file to start from. It simulates a population of 100 groups of 50 units with about 10% outliers at both levels, draws a two-stage sample with unequal probabilities (50 groups, 15 units each), computes the weights and fits the model at the median (`qtl = 0.5`) |
| `README.md` | This guide |
| `LICENSE` | Terms of use of the code (MIT License) |

The example uses simulated data only. This repository does not contain the PISA data or the scripts for the PISA application.

## Requirements

R packages `MASS`, `nlme` and `Matrix`. The example also needs `sampling`.

```r
install.packages(c("MASS", "nlme", "Matrix", "sampling"))
```

## Usage

To run the example, set the working directory to the repository folder. Note that the script starts by clearing the R workspace.

```r
source("example_W-MQRE.R")
fit
```

To fit the model to your own data:

```r
source("W-MQRE.R")

fit <- mqre_wt(y = y, x = X, w1 = w1, w2 = w2, scaling = "2",
               group = id, qtl = 0.5, k = 1.345, k_v = 1.345)
```

### Arguments

| Argument | Description |
|---|---|
| `y` | Response vector |
| `x` | Design matrix; the first column must be the intercept (a column of 1s) |
| `w1` | Level-1 sampling weights, conditional on the selection of the group (one per unit) |
| `w2` | Level-2 sampling weights, repeated for every unit of the group (same length as `y`) |
| `scaling` | Scaling of the level-1 weights within each group: `"1"` multiplies them by sum(w) / sum(w²), `"2"` makes them sum to the group sample size. Must be given explicitly |
| `group` | Group identifier. Use consecutive integers 1, 2, ..., m, with the data sorted by group |
| `qtl` | Quantile, between 0 and 1 |
| `tol`, `maxit` | Convergence tolerance (default `1e-06`) and maximum number of iterations (default `100`) |
| `k`, `k_v` | Huber tuning constants for estimation and for the prediction of the random effects (default `100`; the example uses `1.345`) |

### Value

A list with:

- `Fixed.Effects`: coefficients, standard errors, z values and p-values;
- `Variances`: level-1 and level-2 variance components, with standard errors and 95% confidence limits;
- `quantile`: the fitted quantile;
- `rand.eff`: predicted random effects, one per group.

### Expected output of the example

Obtained with R 4.3.3, `Matrix` 1.6-5 and `sampling` 2.10:

| | Estimate | Std. error |
|---|---|---|
| Constant | 101.14191 | 0.38608 |
| X1 | 1.98195 | 0.01937 |
| X2 | 0.83644 | 0.29515 |
| Level-1 variance | 6.83704 | 1.45969 |
| Level-2 variance | 4.00108 | 3.33241 |

## Citation

If you use this code, please cite the paper above.

## License

This code is released under the [MIT License](LICENSE).
