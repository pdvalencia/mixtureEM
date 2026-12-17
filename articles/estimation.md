# What mixtureEM Estimates, and Why

``` r

library(mixtureEM)
```

Most of the time you do not need this vignette. The defaults are the
settings the package intends you to use, and the other vignettes show
the analyses.

This one exists for the moments when a number does not look the way you
expected: a log-likelihood that differs from a published one, a warning
about a collapsed variance, a probability reported as 0.000. Each of
those is a deliberate choice with a literature behind it, and each is
easier to live with once you know which choice it was.

## Mixture likelihoods have more than one maximum

Fitting a mixture model means climbing a surface with several peaks. The
EM algorithm climbs the one it starts nearest, so a single run is a coin
toss rather than an estimate.
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
therefore runs 20 random starts by default and keeps the best, and it
reports how many of them found that best solution:

``` r

set.seed(1)
n <- 400
p <- matrix(c(.9, .85, .8, .15,
              .1, .20, .15, .90), nrow = 2, byrow = TRUE)
z <- sample(1:2, n, TRUE)
X <- matrix(rbinom(n * 4, 1, p[z, ]), n, 4)
colnames(X) <- paste0("q", 1:4)

fit <- fit_mixture(X, n_classes = 2, measurement = "binary", random_state = 1)
fit
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 2
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 17 iterations)
#> Observations       : 400 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -909.47
#>   Parameters     : 9
#>   AIC            : 1836.94
#>   BIC            : 1872.86
#>   SABIC          : 1844.31
#>   Rel. Entropy   : 0.8316
#>   Best solution  : found by 20 of 20 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 52.06%
#>   Class 2: 47.94%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
```

**Why 20.** In Hipp and Bauer’s (2006) simulations of correctly
specified models, “in all replications the highest log-likelihood
occurred in at least 39% of the random starts” (p. 46). At that rate 20
starts find the maximum several times over, which is enough to *see* a
stable maximum when there is one.

**How to read the count.** A best solution found by only 1 of 20 starts
cannot be told apart from luck. The applied benchmark is a rate:
Nylund-Gibson and Choi (2018, p. 454) cite a recommendation that 3-10%
of starts reach the best log-likelihood, and at 20 starts that band is
0.6 to 2 replications, too coarse to judge. Raising the number of starts
is what sharpens it.

**What to do.** Refit with `n_init = 100`. Hipp and Bauer (p. 49): “at
least 50 to 100 sets of starting values will be needed. This becomes
even more necessary with models containing more classes since they
converge less frequently.” If the maximum still does not replicate at
100 starts, stop raising it: “if the optimal solution is found only
rarely, this may suggest an error in the model specification” (p. 48),
most often more classes than the data support. mixtureEM warns about
this case and names the same number.

**Twenty is a floor, not a guarantee.** Local maxima multiply as classes
are added and as separation falls. In Shireman, Steinley and Brusco’s
(2017) simulations the rate of local solutions rose from 0.62 at two
clusters to 0.86 at six, and on one large real data set 1,000 random
starts produced 1,000 different solutions. Nor is “the best
log-likelihood appeared twice” a standard to meet: Hipp and Bauer
(p. 49) reject that rule of thumb.

The count treats starts whose log-likelihoods are within 0.01 of each
other as the same maximum: genuinely different maxima sit whole units
apart, and four starts at -6483.1620, -6483.1613, -6483.1612 and
-6483.1607 are one maximum reported four times.

Set `random_state` to make the search reproducible.

## How long EM runs, and when it stops

Each start stops when the log-likelihood improves by less than `1e-6`
between iterations, or after `max_iter = 1000` iterations, whichever
comes first.

**If a fit stops at the cap**, mixtureEM warns you and names a doubled
`max_iter`. Double it rather than multiplying by ten: slow fits usually
need a little more room, not an order of magnitude (Biernacki, Celeux &
Govaert, 2003, p. 574: “do not skimp on the number of iterations”).

**Why both rules.** A slow EM can improve by less than the tolerance
while still climbing. The cap makes that case visible, because a fit
that hits it says so; a fit that stopped on the tolerance did not.

## The bootstrap test and how many draws it needs

[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
compares *k* against *k* - 1 classes by generating data from the smaller
model, refitting both to each generated sample, and locating the
observed likelihood-ratio statistic among the generated ones. With all
*B* draws run, the p-value is

``` math
p = \frac{1 + \#\{t^*_r \ge t\}}{B + 1},
```

Davison and Hinkley’s (1997) eq. (4.11). The `+1`s make the test exact:
under the null the p-value is uniform on $`\{1/(B+1), \ldots, 1\}`$
(p. 141).
[`?blrt`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
explains how it stops early on pairs that are clearly not significant.

**How many draws.** The default `n_reps = 100` follows Dziak, Lanza and
Tan (2014), who used B = 100 on McLachlan’s (1987) evidence that B
should be at least 99. Davison and Hinkley give the price: against the
full test, 99 draws keep a power ratio of 0.83 at α = .05, and 999 draws
keep 0.95. At 100 draws the attainable p-values are about 0.01 apart, so
the test cannot separate .04 from .06;
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
warns when the result lands within one step of .05 and names
`n_reps = 999`.

**How many starts per draw.** The smaller model’s refit on each draw
starts from its own observed estimates, since the draw was generated
from them. The larger model gets `2 * n_init_boot` random starts (20 by
default). That is a compute compromise, not a recommendation: too few
starts there can leave the larger model at a poorer maximum and make the
likelihood-ratio statistic negative (Dziak et al., 2014, p. 4, who used
50).
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md)
counts the negative draws and, if there are any, warns and names
`n_init_boot = 50`.

**A non-significant BLRT is not evidence that there is no extra class.**
Its power turns on class separation far more than on sample size. In
Tekle, Gudicha and Vermunt’s (2016) Table 2, telling two classes from
three with six indicators needs 25 cases at high separation and 670 at
low; three from four, 1,830. Dziak et al. (p. 6) report power of 4% at
*n* = 100 with unequal classes and poor measurement, against 99% with
strong measurement and equal classes.

## When mixtureEM warns you

| Warning | What it means | What to do |
|----|----|----|
| EM did not converge within `max_iter` | The estimates are wherever the algorithm had reached, which need not be a maximum. | Refit with `max_iter` doubled. If doubling does not help, the model is probably weakly identified at this number of classes. |
| The solution was found by 1 start | The maximum may be the best of a small sample of the surface rather than the best there is. | Refit with `n_init = 100`. If it still does not replicate, suspect the specification — most often too many classes. |
| A variance has collapsed | A class has been fitted to a spike rather than to a subgroup. Its likelihood, and so its BIC, is not comparable with a clean fit’s. | Refit with a stronger variance prior, `bayes_constants = list(variances = n_classes)`, or with fewer classes. Do **not** raise `n_init`: more starts is more chances to find the spike. |
| Probabilities at the boundary | An item every member of a class answers identically. The standard error for that parameter is not interpretable. | Read it substantively — this is often the finding — or refit with a stronger `bayes_constants = list(categorical = ...)` if you need the standard error. |
| Latent classes have converged on the same chain | The model is describing one process with the parameters of several. | Refit with fewer classes, or with a restriction such as `mover_stayer = TRUE` that tells them apart. |
| The transition prior is carrying more than 5% of some rows | An origin status few cases occupy, so its transitions rest partly on the prior rather than on the sample. Not a failure — read those transitions as indicative. | Pool the occasions with `transition_invariance = "full"` where that is defensible, which adds information. `smoothing = 0.5` halves the pull; `smoothing = 0` gives back the zeros the prior prevents. |
| The BLRT p-value is next to .05 | With `n_reps` draws the p-value moves in steps of 1/(B+1) and cannot resolve the decision. | Refit with `n_reps = 999`. |
| Negative bootstrap draws | A replicate’s *k*-class fit landed below the (*k*−1)-class model nested inside it: the replicate search stopped short. | Refit with `n_init_boot = 50`. Until then the p-value is biased. |

## The estimator is a posterior mode, not maximum likelihood

Maximum likelihood in latent class analysis routinely pushes a
conditional probability to exactly 0 or 1. When that happens the
information matrix loses rank, and standard errors, confidence intervals
and significance tests for those parameters stop meaning anything
(Galindo Garre & Vermunt, 2006, sec. 2.1).

mixtureEM avoids that with weak priors that hold estimates strictly
inside the parameter space — the *Bayes constants* approach, controlled
by four named counts:

``` r

bayes_constants = list(latent = 1, categorical = 1, poisson = 1, variances = 1)
```

Each is a count of artificial observations spread over the classes, so
its influence shrinks as the sample grows and is negligible on any class
with real data behind it. All four default to 1.

Three consequences worth knowing:

- **The reported log-likelihood is the log-likelihood**, evaluated at
  the posterior mode — not the log-posterior. It is the same function a
  maximum-likelihood fit reports, evaluated at slightly different
  estimates, so it is bounded above by the ML value. The gap grows with
  the number of parameters ML would have placed on the boundary, and it
  keeps AIC and BIC on a defensible scale.
- **Setting a constant to `0` recovers plain maximum likelihood** for
  that block. That is an escape hatch, not a recommended setting.
- **[`measurement_summary()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_summary.md)
  flags probabilities that reached the boundary anyway.** Those tell you
  something real — a class defined partly by an item every case in it
  answers the same way — and warn you not to read their standard errors.

## Continuous indicators: the likelihood is unbounded

For continuous indicators the problem is sharper. Put a class mean on a
few identical cases and shrink its variance towards zero, and the
density at those cases grows without limit: the likelihood is
*unbounded*, and the highest-scoring solution can be one that describes
nothing (Day, 1969; Kiefer & Wolfowitz, 1956).

When a fit lands there, mixtureEM says so and names the item and the
class. The important thing about that warning is what it is **not**: it
is not a convergence failure. Raising `n_init` will not fix it and can
make it worse, because a longer search finds a taller spike. For the
same reason a flagged fit’s BIC cannot be compared with a clean one’s —
it is inflated by the spike.

There are three ways out, and they change the model in different ways:

- `variances_equal = TRUE` holds each item’s variance equal across
  classes. The likelihood is then bounded and the problem cannot arise.
  This is the homoscedastic latent-profile model and the constrained
  approach of Hathaway (1985).
- **Fewer classes.** A class describing a spike rather than a subgroup
  usually means the data do not support this many.
- **A stronger prior**, `bayes_constants = list(variances = ...)`. A
  useful starting point is one artificial observation per class — that
  is `variances = n_classes` — increasing it a little at a time if the
  warning persists. The warning prints that number for your model.

Then check the result rather than just that the warning stopped: the
flagged variance should no longer be far below the others, and its class
mean should have come off the floor or ceiling of the response scale.

Two things about that prior make the advice a rule rather than a number
to copy. It is centred on each item’s *own* observed variance, so one
constant means the same thing on a five-point scale and on an income
variable (the data-scaled form Chen, Tan & Zhang, 2008, sec. 4, prefer).
And the constant is divided among the classes, so
`variances = n_classes` keeps it at one artificial observation per class
at *every* number of classes; a bare number would be a different amount
of prior in a three-class model than in a six-class one. Theory settles
the form of this prior, not its size, which is why the default is weak
and the advice above comes with a check attached.

### A clean fit is not proof that there is no spike

The absence of the warning does not establish that no collapsed solution
exists. The warning can only report on the solution the search actually
reached, and some degenerate solutions sit in basins so narrow that
random starts never land in them. A fit can replicate its maximum on
every one of hundreds of starts, and still not be the highest point on
the likelihood.

This is worth checking whenever an indicator has a floor or a ceiling —
a bounded scale with a visible pile-up of cases at an endpoint. That
pile-up is a set of near-identical values, which is exactly what a
collapsing class latches onto, but it attracts only starts that begin
very close to it. Two cheap checks: refit with
`bayes_constants = list(variances = n_classes)` and see whether the
solution moves at all, and look at whether any class mean is sitting on
a scale endpoint with a variance far below that item’s marginal.
Splitting the sample into subgroups widens these basins, because the
pile-up makes up a larger share of each smaller sample, so a model that
looks clean on the whole sample deserves the check again on the parts.

One check runs on its own. After the search, every converged start is
scored again with its single best-fitted case removed, the 1-deleted
log-likelihood of Seo and Lindsay (2010, sec. 4). A real subgroup
survives losing one case; a spike does not, because most of its height
came from that case. When some other start beats the reported one on
this score, [`print()`](https://rdrr.io/r/base/print.html) adds a
`Spike check` line: the reported maximum may rest on a few observations
rather than on a subgroup. The answer is not changed, and the numbers
are in `$metrics` (`kdel_ll`, `kdel_best`, `kdel_disagrees`). The check
is silent on a class wrapped around a single outlier, since the rest of
that solution still fits the other cases best; the collapsed-variance
warning covers that one.

## Transitions get their own prior

[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
smooths the status prevalences and the transition matrices with a
second, separate prior, set by `smoothing` rather than by
`bayes_constants`: `bayes_constants` governs how the statuses relate to
the items, `smoothing` governs the chain. Sparse transition tables are
the reason. A transition probability estimated at exactly zero says the
move never happens, which is rarely what a handful of cases in an origin
row can support, and it carries the same broken standard errors as any
other boundary estimate.

What is added is **one pseudo-case per conditional table**, spread
evenly over its cells, in the spirit of the prior Chung, Lanza and Loken
(2008) use for this model. With $`K`$ statuses, an origin row of a
transition matrix carries $`\alpha / K`$ of that case. The even spread
claims nothing about where a rare origin row’s cases go (Fienberg &
Holland, 1973, sec. 6).

The cost falls on rows with few cases, and it has an exact form. Writing
$`a`$ for the share of the pseudo-case a row carries, then for a row
with $`m`$ expected cases and $`K_a`$ reachable destinations the prior
can move any probability in it by at most

``` math
\text{pull} = \frac{a}{m + a}\left(1 - \frac{1}{K_a}\right)
```

A fit reports this per row and tells you when it exceeds five percentage
points on any of them, naming the worst. That is a reading caution, not
a verdict on the model: report those transitions as indicative rather
than at face value. The remedy worth reaching for first is
`transition_invariance = "full"`, which puts every occasion’s cases
behind the one pseudo-case and adds information, whenever the
transitions can be assumed constant over time. `smoothing = 0.5` simply
halves the pull. `smoothing = 0` is not a good answer: it hands back the
zeros the prior exists to prevent.

Adding statuses makes this worse and adding occasions does not. An
origin row’s expected count is the sample divided among the statuses
(and, with `n_classes` \> 1, among the classes as well), while every
occasion’s transition table is built from all *n* cases.

## Missing data needs nothing from you

Any indicator containing `NA` is estimated by full-information maximum
likelihood under the usual missing-at-random assumption, selected
automatically. Cases missing on *every* indicator are dropped, with a
warning saying how many, because they contribute nothing while still
counting towards the sample size in BIC.

## Multiple groups: what the log-likelihood is over

With `group =`, mixtureEM maximises the likelihood of the indicators
**given** the group. The grouping variable’s own distribution is not
modelled and its proportions are not counted as parameters.

That is a convention. The other one – the known-class formulation, which
treats a fully observed grouping variable as a latent class variable
observed without error – adds the group’s multinomial term to the
log-likelihood and its `G - 1` proportions to the parameter count. Both
differences are fixed constants: they cancel in any likelihood-ratio
test and in any comparison among models fitted here. A `group` fit
carries both scales: `metrics$ll_knownclass` and
`metrics$n_params_knownclass` are the known-class figures.

## References

Biernacki, C., Celeux, G., & Govaert, G. (2003). Choosing starting
values for the EM algorithm for getting the highest likelihood in
multivariate Gaussian mixture models. *Computational Statistics & Data
Analysis*, *41*(3-4), 561-575.

Chen, J., Tan, X., & Zhang, R. (2008). Inference for normal mixtures in
mean and variance. *Statistica Sinica*, *18*(2), 443-465.

Chung, H., Lanza, S. T., & Loken, E. (2008). Latent transition analysis:
inference and estimation. *Statistics in Medicine*, *27*(11), 1834-1854.

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their
Application* (ch. 4). Cambridge University Press.

Day, N. E. (1969). Estimating the components of a mixture of normal
distributions. *Biometrika*, *56*(3), 463-474.

Dziak, J. J., Lanza, S. T., & Tan, X. (2014). Effect size, statistical
power and sample size requirements for the bootstrap likelihood ratio
test in latent class analysis. *Structural Equation Modeling*, *21*(4),
534-552.

Fienberg, S. E., & Holland, P. W. (1973). Simultaneous estimation of
multinomial cell probabilities. *Journal of the American Statistical
Association*, *68*(343), 683-691.

Galindo Garre, F., & Vermunt, J. K. (2006). Avoiding boundary estimates
in latent class analysis by Bayesian posterior mode estimation.
*Behaviormetrika*, *33*(1), 43-59.

Hathaway, R. J. (1985). A constrained formulation of maximum-likelihood
estimation for normal mixture distributions. *The Annals of Statistics*,
*13*(2), 795-800.

Hipp, J. R., & Bauer, D. J. (2006). Local solutions in the estimation of
growth mixture models. *Psychological Methods*, *11*(1), 36-53.

Kiefer, J., & Wolfowitz, J. (1956). Consistency of the maximum
likelihood estimator in the presence of infinitely many incidental
parameters. *The Annals of Mathematical Statistics*, *27*(4), 887-906.

McLachlan, G. J. (1987). On bootstrapping the likelihood ratio test
statistic for the number of components in a normal mixture. *Applied
Statistics*, *36*(3), 318-324.

Nylund-Gibson, K., & Choi, A. Y. (2018). Ten frequently asked questions
about latent class analysis. *Translational Issues in Psychological
Science*, *4*(4), 440-461.

Seo, B., & Lindsay, B. G. (2010). A computational strategy for doubly
smoothed MLE exemplified in the normal mixture model. *Computational
Statistics & Data Analysis*, *54*(8), 1930-1941.

Shireman, E., Steinley, D., & Brusco, M. J. (2017). Examining the effect
of initialization strategies on the performance of Gaussian mixture
modeling. *Behavior Research Methods*, *49*(1), 282-293.

Tekle, F. B., Gudicha, D. W., & Vermunt, J. K. (2016). Power analysis
for the bootstrap likelihood ratio test for the number of classes in
latent class models. *Advances in Data Analysis and Classification*,
*10*(2), 209-224.
