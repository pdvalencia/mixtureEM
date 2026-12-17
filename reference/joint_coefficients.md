# Association coefficients of a two-latent-variable model

The association between the two class variables of a
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
fit, as a table of coefficients with standard errors, z and p. Each
coefficient is a log-odds of a `y` class against the last `y` class:

- the intercept (`term = "Intercept"`) is that log-odds among the last
  `x` class;

- an `x` effect (`term = "X#k"`) is how much belonging to `x` class k
  changes it;

- each covariate on `y` adds one row for a common slope or, for a
  covariate acting by `x` class, its slope in the last `x` class
  (`x = NA`) and the difference from that slope in each other class.

## Usage

``` r
joint_coefficients(fit)
```

## Arguments

- fit:

  A `joint_classes` fit.

## Value

A data frame with columns `y`, `term`, `x`, `estimate`, `se`, `z`, `p`.
Each row is also a parameter of
[`wald_test()`](https://pdvalencia.github.io/mixtureEM/reference/wald_test.md)
and
[`derived_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/derived_estimates.md),
under the label `"Y#j Intercept"`, `"Y#j ON X#k"`, `"Y#j ON x"` or, for
the difference of a covariate's slope in `x` class k from the last
class's, `"Y#j ON x | X#k"`.

## Examples

``` r
# \donttest{
set.seed(1)
n  <- 600
cx <- sample(1:2, n, TRUE)
cy <- ifelse(runif(n) < ifelse(cx == 1, 0.8, 0.2), 1L, 2L)
A  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cx == 1, 0.85, 0.15)))
S  <- sapply(1:4, function(j) rbinom(n, 1, ifelse(cy == 1, 0.85, 0.15)))
fit <- fit_joint_classes(A, S, n_x = 2, n_y = 2, n_init = 5,
                         random_state = 1)
# The X#1 row: how much belonging to x class 1 raises the log-odds of
# being in y class 1 rather than y class 2
joint_coefficients(fit)
#>     y      term    x  estimate        se         z            p
#> 1 Y#1 Intercept <NA> -1.291003 0.1807466 -7.142613 9.157312e-13
#> 2 Y#1       X#1  X#1  2.600778 0.2437101 10.671607 1.382148e-26
# }
```
