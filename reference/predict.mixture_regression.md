# Predict from a Mixture Regression on New Long Data

Classifies new people from their own rows, or gives each class's
predicted outcome on every row, with every parameter of the fit held
fixed.

## Usage

``` r
# S3 method for class 'mixture_regression'
predict(
  object,
  newdata,
  type = c("modal", "posterior", "both", "response"),
  ...
)
```

## Arguments

- object:

  A
  [`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
  fit.

- newdata:

  Long data frame, as described in Details.

- type:

  `"modal"` (each person's most probable class), `"posterior"` (one row
  per person, one column per class), `"both"` (a data frame with the id,
  the modal class, its probability and the posteriors), or `"response"`:
  for every row of `newdata` and every outcome, each class's predicted
  value (the mean, or a binomial outcome's probability of 1) and their
  average over the person's posterior. For a categorical outcome the
  values are the probabilities of each category, one column per class
  and category.

- ...:

  Unused.

## Value

For `"modal"` and `"posterior"`, one entry or row per person in the
order they first appear in `newdata`, named by id. For `"response"`, a
named list with one data frame per outcome, one row per row of
`newdata`.

## Details

`newdata` is long data in the fit's layout: the id column, the outcome
columns (any of them may be missing or absent) and every predictor the
formulas use. The formulas are re-applied with the knots, polynomial
coefficients and factor levels of the fit, so a spline means the same
curve on new data; a category or factor level the fit never saw is an
error.

A person's posterior is their class-specific likelihood over their own
observed outcome values times their prior class probability (the class
sizes, or the class-membership regression at their class predictors),
normalised over classes. Missing outcome values and rows with a missing
predictor drop out of that likelihood; a person with none observed gets
the prior. On the estimation data the posterior is
[`class_assignments()`](https://pdvalencia.github.io/mixtureEM/reference/class_assignments.md)'s.

## Examples

``` r
set.seed(1)
n <- 300
d <- data.frame(id = rep(1:n, each = 4), age = rep(0:3, n))
cl <- rep(sample(1:2, n, TRUE), each = 4)
d$y <- c(0, 2)[cl] + c(0.2, -0.5)[cl] * d$age + rnorm(nrow(d), 0, 0.7)
fit <- fit_mixture_regression(
  d[d$id <= 250, ], id = "id", n_classes = 2, n_init = 5,
  outcomes = list(y = list(family = "gaussian", by_class = ~ age)))
head(predict(fit, d[d$id > 250, ], type = "both"))
#>    id class probability      Class 1    Class 2
#> 1 251     2   0.9999778 2.223246e-05 0.99997777
#> 2 252     1   0.9576694 9.576694e-01 0.04233059
#> 3 253     2   0.9995761 4.239018e-04 0.99957610
#> 4 254     2   0.9998160 1.840035e-04 0.99981600
#> 5 255     2   0.9941829 5.817088e-03 0.99418291
#> 6 256     2   0.9996386 3.613840e-04 0.99963862
head(predict(fit, d[d$id > 250, ], type = "response")$y)
#>    id   class 1     class 2    expected
#> 1 251 1.9905800 -0.01384458 -0.01380002
#> 2 251 1.4652804  0.20288336  0.20291142
#> 3 251 0.9399808  0.41961130  0.41962287
#> 4 251 0.4146812  0.63633924  0.63633431
#> 5 252 1.9905800 -0.01384458  1.90573147
#> 6 252 1.4652804  0.20288336  1.41184234
```
