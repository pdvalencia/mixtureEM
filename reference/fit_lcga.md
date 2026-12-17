# Latent Class Growth Analysis

Finds groups of cases that follow different curves over time on a
repeated outcome, with every case in a group following its group's curve
(no variation around it). This is latent class growth analysis, Nagin's
group-based trajectory modelling (Nagin, 2005). The outcome can be
binary, continuous or a count (`family`).

Because no case varies around its class's curve, the occasions are
independent given the class, so everything the package offers for a
latent class model applies unchanged: model selection, the bootstrap
likelihood-ratio test, predictors of class membership, distal outcomes,
survey designs and full-information estimation with missing occasions.

## Usage

``` r
fit_lcga(
  indicators,
  n_classes = 2,
  times = NULL,
  degree = 1,
  family = c("binomial", "gaussian", "poisson", "zip", "negbin"),
  dispersion = c("occasion", "class"),
  inflation_degree = 0,
  time_scores = NULL,
  layout = c("time_major", "item_major"),
  id = NULL,
  time = NULL,
  item = NULL,
  time_labels = NULL,
  predictors = NULL,
  ...,
  indicator = NULL
)
```

## Arguments

- indicators:

  The repeated outcome: a wide matrix or data frame with one column per
  occasion, an n by 1 by times array, or a long data frame with `id` and
  `time`. Binary and count families take one outcome (for trajectory
  classes over several items, see
  [`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md));
  with `family = "gaussian"` several outcomes are allowed, as in
  [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md).

- n_classes:

  Number of trajectory classes.

- times:

  Number of occasions. Required for wide input; read from the data
  otherwise.

- degree:

  Degree of the polynomial in time: `1` for a straight line (intercept
  and slope), `2` for a quadratic, and so on. It must leave one occasion
  spare, so three occasions support a line, four a quadratic and five a
  cubic (Berlin et al., 2014, p. 191).

- family:

  Required: the outcome's distribution, which also sets the scale the
  trajectory is a polynomial on. There is no default, because the
  outcome's distribution is the model's most consequential choice.

  - `"binomial"`: a 0/1 outcome; the trajectory is a curve in the
    log-odds of the event.

  - `"gaussian"`: a continuous outcome; the trajectory is a curve in the
    mean, with one residual variance per occasion shared by the classes.
    This is
    [`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
    with `random_effects = "none"`, which returns the fit; its
    `residual` and `residual_equal` pass through `...`.

  - `"poisson"`: a count (whole and non-negative); the trajectory is a
    curve in the log of the event rate.

  - `"zip"`: a zero-inflated count. See "Count outcomes".

  - `"negbin"`: an overdispersed count. See "Count outcomes".

- dispersion:

  `family = "negbin"` only: `"occasion"` (the default) estimates one
  \\\alpha\\ per occasion, shared by the classes; `"class"` one per
  class, constant over occasions.

- inflation_degree:

  `family = "zip"` only: `0` (the default) holds each class's
  probability of a structural zero constant over occasions; `1` lets it
  rise or fall linearly in time on the logit scale, which is how a share
  of cases that stop or start being at risk with age is written (Nagin &
  Land, 1993). It uses the same `time_scores`.

- time_scores:

  The value of time at each occasion. Defaults to
  `0, 1, ..., times - 1`, which makes the intercept the fitted value at
  the first occasion. Give the actual measurement times when the
  occasions are unequally spaced.

- layout:

  For wide input with a three-dimensional array or several columns per
  occasion, whether columns run `"time_major"` or `"item_major"`.

- id, time:

  For long input, the case and occasion identifiers, as column names or
  vectors.

- item:

  For long input, the column holding the outcome.

- time_labels:

  Optional display labels for the occasions.

- predictors:

  Optional predictors of class membership, as in
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md).

- ...:

  Further arguments passed to
  [`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  such as `outcome` and its companions, `n_init`, `random_state`,
  `weights`, `strata` or `cluster`.

- indicator:

  Old name of `indicators`; still accepted.

## Value

An object of class `c("lcga", "mixture_model")`, or for
`family = "gaussian"` the
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
fit (class `c("gmm", "mixture_model")`). Read the trajectories with
[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The fit
also carries `$growth`: the design matrix, time scores, family, each
class's coefficients and fitted trajectory, and by family:

- `"zip"`: `inflation`, each class's inflation logits, and
  `inflation_probability`, the probability of a structural zero (one per
  class, or a classes-by-occasions matrix with `inflation_degree = 1`).
  The fitted trajectory is the at-risk rate; the expected count is that
  rate times one minus the inflation probability.

- `"negbin"`: `overdispersion`, the classes-by-occasions matrix of
  \\\alpha\\ (repeated where it is shared), and `dispersion`, how it is
  shared.

## The model

Each class's trajectory is a polynomial in time on the link scale,
\$\$g(E\[y\_{it} \mid c_i = k\]) = \beta\_{k0} + \beta\_{k1} t +
\beta\_{k2} t^2 + \dots,\$\$ with the logit link for a binary outcome,
the identity for a continuous one and the log for counts.
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
also finds trajectory classes but leaves each occasion's response free
instead of tying it to a smooth curve; LCGA is the more parsimonious
model and the one that extrapolates.
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
lets cases vary around their class's curve.

## Counting classes when nobody varies within a class

In an LCGA the information criteria can keep improving as classes are
added, because the within-class variation the model leaves out has to be
absorbed somewhere, and more classes is where it goes. Berlin et al.
(2014, p. 196) met this in their own analysis, "increasing the number of
latent classes resulted in increasingly better (i.e., smaller) AICs,
BICs, and SSA-BICs, without any detriment to entropy", and read it as a
symptom: "this is probably a poorly specified model ... The assumption
of zero variance within classes (as modeled here) is not likely tenable
and might account for each successive model ... seeming to improve the
fit." So before reading a BIC that keeps falling as evidence for many
classes, fit a
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
at the same number of classes and compare.

That is not an argument against the model. Where cases within a class
really are alike, LCGAs "often allow for more straightforward
interpretations" (Ram & Grimm, 2009, p. 574), and the constraint "may be
particularly helpful when working with smaller sample sizes or when more
complex models fail due to nonconvergence, out of range estimates, or
other statistical problems, or as an initial modeling step prior to
specifying a GMM model" (Berlin et al., 2014, p. 191), which is also how
Jung and Wickrama (2008, p. 304) recommend starting.

## Count outcomes

`"poisson"` models the trajectory of the event rate. A Poisson count's
variance equals its mean, so counts that spread more, or have more zeros
than the rate implies, can only be absorbed by extra classes. Two
families address that; where it applies, compare them with `"poisson"`
before reading the number of classes.

`"zip"`, the zero-inflated Poisson, gives a zero two sources: a
structural zero, from a case not at risk of the event at that occasion,
and a Poisson zero, from a case at risk that had no event (Lambert,
1992; Nagin & Land, 1993, call the first intermittency). Each class has
its own trajectory in the at-risk rate and its own probability of a
structural zero, constant over occasions or, with
`inflation_degree = 1`, changing linearly in time on the logit scale.
Higher degrees are not offered: a structural zero and a Poisson zero
look alike at every occasion, so the inflation curve is the
weakest-identified part of the model.

`"negbin"`, the negative binomial in its NB2 form, has variance \\\mu +
\alpha \mu^2\\ (Cameron & Trivedi, 2013, ch. 3), so \\\alpha = 0\\ is
the Poisson. Each class has its own trajectory in the mean count, and
`dispersion` says how \\\alpha\\ is shared.

## References

Nagin, D. S. (2005). *Group-Based Modeling of Development*. Harvard
University Press.

Nagin, D. S. (1999). Analyzing developmental trajectories: A
semiparametric, group-based approach. *Psychological Methods*, *4*(2),
139-157.
[doi:10.1037/1082-989X.4.2.139](https://doi.org/10.1037/1082-989X.4.2.139)

Nagin, D. S., & Odgers, C. L. (2010). Group-based trajectory modeling in
clinical research. *Annual Review of Clinical Psychology*, *6*, 109-138.
[doi:10.1146/annurev.clinpsy.121208.131413](https://doi.org/10.1146/annurev.clinpsy.121208.131413)

Berlin, K. S., Parra, G. R., & Williams, N. A. (2014). An introduction
to latent variable mixture modeling (part 2): Longitudinal latent class
growth analysis and growth mixture models. *Journal of Pediatric
Psychology*, *39*(2), 188-203.
[doi:10.1093/jpepsy/jst085](https://doi.org/10.1093/jpepsy/jst085)

Jung, T., & Wickrama, K. A. S. (2008). An introduction to latent class
growth analysis and growth mixture modeling. *Social and Personality
Psychology Compass*, *2*(1), 302-317.
[doi:10.1111/j.1751-9004.2007.00054.x](https://doi.org/10.1111/j.1751-9004.2007.00054.x)

Lee, T. K., Wickrama, K. A. S., & O'Neal, C. W. (2023). An introduction
to growth mixture models (GMM). In *International Encyclopedia of
Education* (4th ed., Vol. 14, pp. 646-655). Elsevier.
[doi:10.1016/B978-0-12-818630-5.10076-4](https://doi.org/10.1016/B978-0-12-818630-5.10076-4)

Cameron, A. C., & Trivedi, P. K. (2013). *Regression analysis of count
data* (2nd ed.). Cambridge University Press.
[doi:10.1017/CBO9781139013567](https://doi.org/10.1017/CBO9781139013567)

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, *34*(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)

Nagin, D. S., & Land, K. C. (1993). Age, criminal careers, and
population heterogeneity: Specification and estimation of a
nonparametric, mixed Poisson model. *Criminology*, *31*(3), 327-362.
[doi:10.1111/j.1745-9125.1993.tb01133.x](https://doi.org/10.1111/j.1745-9125.1993.tb01133.x)

Ram, N., & Grimm, K. J. (2009). Growth mixture modeling: A method for
identifying differences in longitudinal change among unobserved groups.
*International Journal of Behavioral Development*, *33*(6), 565-576.
[doi:10.1177/0165025409343765](https://doi.org/10.1177/0165025409343765)

## See also

[`growth_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/growth_estimates.md)
for the coefficients with standard errors,
[`fit_rmlca()`](https://pdvalencia.github.io/mixtureEM/reference/fit_rmlca.md)
for unconstrained trajectory classes and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
for a model in which class membership itself changes.

## Examples

``` r
# \donttest{
# Simulated data: a 0/1 outcome at four occasions in two groups, one
# whose chance of the event climbs steeply and one that stays low.
set.seed(1)
n <- 400
cls <- rbinom(n, 1, 0.5)
eta <- outer(ifelse(cls == 1, 0.0, -0.8), rep(1, 4)) +
  outer(ifelse(cls == 1, 1.1, -0.1), 0:3)
y <- matrix(rbinom(n * 4, 1, plogis(eta)), n, 4)
fit <- fit_lcga(y, times = 4, n_classes = 2, family = "binomial",
                n_init = 5, random_state = 1)
fit
#> 
#> =========================================================
#>            LATENT CLASS GROWTH ANALYSIS
#> =========================================================
#> Occasions          : 4 (time scores 0, 1, 2, 3)
#> Trajectory         : linear, logit link
#> 
#> GROWTH COEFFICIENTS (link scale)
#>         intercept linear
#> Class 1    -0.732 -0.051
#> Class 2    -0.046  1.147
#> 
#> FITTED TRAJECTORY (probability)
#>            T1    T2    T3    T4
#> Class 1 0.325 0.314 0.303 0.292
#> Class 2 0.489 0.750 0.904 0.968
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 2
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 54 iterations)
#> Observations       : 400 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -1032.40
#>   Parameters     : 5
#>   AIC            : 2074.80
#>   BIC            : 2094.76
#>   SABIC          : 2078.90
#>   Rel. Entropy   : 0.6354
#>   Best solution  : found by 5 of 5 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 58.61%
#>   Class 2: 41.39%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
growth_estimates(fit)   # intercepts and slopes in log-odds, then the
#>      parameter       item class    estimate         se          z       p_value
#> 1  growth_mean  intercept     1 -0.73242856 0.12379027 -5.9166890  3.284869e-09
#> 2  growth_mean  intercept     2 -0.04595756 0.17393693 -0.2642197  7.916107e-01
#> 3  growth_mean     linear     1 -0.05094010 0.09667989 -0.5268945  5.982669e-01
#> 4  growth_mean     linear     2  1.14683622 0.16917758  6.7788900  1.211027e-11
#> 5       fitted         T1     1  0.32466202 0.02714183 11.9616834  5.640668e-33
#> 6       fitted         T1     2  0.48851263 0.04346128 11.2401807  2.588520e-29
#> 7       fitted         T2     1  0.31359432 0.02000348 15.6769911  2.173073e-55
#> 8       fitted         T2     2  0.75042470 0.04203380 17.8528857  2.744797e-71
#> 9       fitted         T3     1  0.30273478 0.03032745  9.9822019  1.823739e-23
#> 10      fitted         T3     2  0.90445324 0.03088506 29.2844950 1.634212e-188
#> 11      fitted         T4     1  0.29209127 0.04685242  6.2342835  4.538505e-10
#> 12      fitted         T4     2  0.96753381 0.01608875 60.1372882  0.000000e+00
#> 13 class_logit log(p1/p2)     1  0.34790596 0.20098947  1.7309661  8.345781e-02
                        # fitted probability at each occasion
# }
```
