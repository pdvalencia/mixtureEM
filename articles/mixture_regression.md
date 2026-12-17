# Mixture Regression on Long Data: Expectations, Events and Distal Outcomes

``` r

library(mixtureEM)
library(splines)
```

Some questions about change are about people who are seen at different
ages, for different numbers of years, and who stop being at risk of an
event once it has happened. Do young adults fall into groups that differ
in how their wish to have children develops with age, and in when they
become parents? Do those groups differ in personality? Özoruç, Vermunt,
Ivanova and van Scheppingen (2026) asked exactly this of a Dutch
household panel. Their model has one latent class variable and two
outcomes measured on the same person-year rows: whether the person
expects to have children (no, unsure, yes), and whether a first child
was born that year. Both depend on age through a curve that differs
between classes. The Big Five traits then enter as distal outcomes of
the classes.

[`fit_mixture_regression()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture_regression.md)
fits this kind of model: latent classes of people whose regression of an
outcome on its predictors differs, on long data with any number of rows
per person. This vignette rebuilds the analysis on simulated data with
the same structure (the panel’s data are available only under a user
agreement), and shows how a discrete-time survival model with latent
classes is written along the way.

## The data

Each of 1,500 simulated people enters the study at an age between 18 and
32 and is seen once a year for up to ten years, at their own exact age.
Each year they say whether they expect to have children (`wants`: 1 no,
2 unsure, 3 yes; one answer in ten is skipped) and whether a first child
was born (`birth`). A person’s rows stop after the first birth: from
then on they are no longer at risk of a *first* birth. Behind the data
are three classes: early parents, later parents and a mostly child-free
group, which also differ in a person-level personality score,
`openness`.

``` r

set.seed(2025)
n <- 1500
entry <- sample(18:32, n, replace = TRUE)          # each person's age at entry
cls <- sample(1:3, n, replace = TRUE, prob = c(0.40, 0.35, 0.25))
openness <- rnorm(n, mean = c(0.3, 0, -0.5)[cls])
rows <- vector("list", n)
for (i in seq_len(n)) {
  k <- cls[i]
  age <- entry[i] + 0:9 + runif(10, -0.3, 0.3)      # up to ten yearly waves
  a <- (age - 27) / 5
  # first birth: early parents, later parents, mostly child-free
  hazard <- plogis(switch(k, -1.8 + 0.8 * a - 0.5 * a^2, -3.2 + 1.2 * a, -4.5 + 0 * a))
  birth <- rbinom(10, 1, hazard)
  last <- if (any(birth == 1)) which(birth == 1)[1] else 10  # no rows after a birth
  # wants children: 1 no, 2 unsure, 3 yes (log-odds against "no")
  e2 <- switch(k, 0.5 + 0 * a, 1.5 - 0.5 * a, -0.5 + 0 * a)
  e3 <- switch(k, 3.0 + 0 * a, 0.5 + 1.0 * a, -2.0 - 0.5 * a)
  p <- exp(cbind(0, e2, e3)); p <- p / rowSums(p)
  wants <- apply(p, 1, function(pp) sample(1:3, 1, prob = pp))
  wants[runif(10) < 0.10] <- NA                     # 10% of answers skipped
  rows[[i]] <- data.frame(id = i, age = age, wants = wants, birth = birth)[seq_len(last), ]
}
person_years <- do.call(rbind, rows)
people <- data.frame(id = seq_len(n), openness = openness)
head(person_years)
#>   id      age wants birth
#> 1  1 29.96258     2     0
#> 2  1 30.86363     3     0
#> 3  1 31.99195     3     1
#> 4  2 29.27437     3     0
#> 5  2 29.83235     2     0
#> 6  2 31.06885     3     0
```

That is the whole data preparation. There is no wide table with one
column per age, because nobody shares an age grid: each row carries its
own age.

## Discrete-time survival is a binary outcome on the rows at risk

The `birth` column is a discrete-time survival outcome (Muthén & Masyn,
2005). Written one row per person and year *at risk*, with a 1 in the
year the event happens and no rows after it, the probability of a 1 on a
row is the *hazard*: the chance the event happens this year, given that
it has not happened yet. A logistic regression of `birth` on age over
these rows is a discrete-time survival model, and with class-specific
coefficients it is a survival model with latent classes. The recipe has
two steps:

1.  Keep a row for every year a person is observed and still at risk,
    and drop the rows after the event (above, `[seq_len(last), ]`). A
    person who never has the event keeps all their rows and simply ends:
    that is censoring, and it needs nothing else.
2.  Fit `birth` as a `"binomial"` outcome. Its curve in age is the
    hazard.

Nothing in the model treats `birth` differently from any other binary
outcome; the meaning comes from the rows.

## Fitting the model

Each outcome is an entry of `outcomes` with its family and its formula.
Effects that differ between classes go in `by_class`; the class-specific
intercept is included. Age enters through a cubic B-spline with one
knot, placed in the middle of the observed ages by
[`equal_knots()`](https://pdvalencia.github.io/mixtureEM/reference/equal_knots.md),
so the curves can bend without a chosen shape. The priors are the
package defaults: weak pseudo-observations that keep a class from
collapsing onto a probability of exactly 0 or 1, as in the published
analysis.

``` r

spline_age <- ~ bs(age, knots = equal_knots(age, 1))
fits <- lapply(1:4, function(k)
  fit_mixture_regression(person_years, id = "id", n_classes = k,
    outcomes = list(wants = list(family = "nominal", by_class = spline_age),
                    birth = list(family = "binomial", by_class = spline_age)),
    random_state = 1))
#> Warning: Class 4's coefficients for `birth` are not all finite: the class's
#> probability or rate is near 0 on most of its rows (for a hazard, no events in
#> early periods). 1 of them get no standard error; fewer classes or fewer terms
#> usually removes this.
data.frame(classes = 1:4,
           LL  = sapply(fits, function(f) round(f$metrics$ll, 2)),
           BIC = sapply(fits, function(f) round(f$metrics$bic, 2)))
#>   classes        LL      BIC
#> 1       1 -13548.09 27205.88
#> 2       2 -11599.31 23425.34
#> 3       3 -11049.52 22442.76
#> 4       4 -11032.02 22524.77
```

How to choose the number of classes, and why the BIC is only one of the
signals, is the subject of
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md).
Here the BIC is lowest at three classes, the number the data were made
with. The warning comes from the four-class fit: one of its classes has
hardly any births on its rows, so one of its hazard coefficients has no
finite value, one more sign that four classes is one too many.

``` r

fit <- fits[[3]]
fit
#> Mixture regression: 3 classes, 1500 people, 11223 rows
#> Outcomes: wants (nominal), birth (binomial)
#> Log-likelihood -11049.520, 47 parameters, BIC 22442.76
#> Class sizes: 0.396 0.358 0.246 
#> Spline bs(age) for wants: degree 3, inner knots 29.4968; boundary 17.7032, 41.2904
#> Spline bs(age) for birth: degree 3, inner knots 29.4968; boundary 17.7032, 41.2904
#> 
#> wants (nominal, log-odds against the first category):
#>                                           class 1 class 2 class 3
#> (Intercept) [2]                            0.4918  3.2434 -1.3913
#> bs(age, knots = equal_knots(age, 1))1 [2] -0.0918 -1.9157  1.4344
#> bs(age, knots = equal_knots(age, 1))2 [2]  0.5323 -1.4026  0.7679
#> bs(age, knots = equal_knots(age, 1))3 [2] -0.0668 -3.3786  0.6077
#> bs(age, knots = equal_knots(age, 1))4 [2]  0.0777 -0.7421  1.3344
#> (Intercept) [3]                            2.7266 -0.0848 -1.3757
#> bs(age, knots = equal_knots(age, 1))1 [3]  0.2068 -1.1895  0.3977
#> bs(age, knots = equal_knots(age, 1))2 [3]  1.0215  1.3636 -0.6866
#> bs(age, knots = equal_knots(age, 1))3 [3] -0.6477  2.5167 -2.8791
#> bs(age, knots = equal_knots(age, 1))4 [3]  0.6749  5.2149 -0.8100
#> 
#> birth (binomial, log-odds):
#>                                       class 1 class 2 class 3
#> (Intercept)                           -4.4408 -4.5356 -3.4873
#> bs(age, knots = equal_knots(age, 1))1  1.6246 -0.1244 -2.8001
#> bs(age, knots = equal_knots(age, 1))2  3.6256  2.4960  0.5197
#> bs(age, knots = equal_knots(age, 1))3  2.4592  3.1927 -1.3901
#> bs(age, knots = equal_knots(age, 1))4  1.1501  6.2950  0.3310
#> 
#> Standard errors: measurement_estimates(fit).
```

The class numbers carry no meaning of their own (classes are ordered by
size); what each class is gets read from its curves.

## Reading the classes from their curves

The coefficients of a B-spline mean little one by one; the curves are
what a reader takes away.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
class’s predicted curve against a predictor: for `wants`, the
probability of one chosen category; for `birth`, the hazard.

``` r

plot(fit, x_var = "age", outcome = "wants", category = 3)
```

![plot of chunk plot-wants](mixture_regression-plot-wants-1.png)

plot of chunk plot-wants

``` r

plot(fit, x_var = "age", outcome = "birth")
```

![plot of chunk plot-birth](mixture_regression-plot-birth-1.png)

plot of chunk plot-birth

One class has its first births around 30, one later and later still, and
one hardly at all. The steep climb of the late class past 38 rests on
few rows: only people who entered at 29 or later are seen at those ages,
and a spline bends freely where the data are thin. Read the ends of a
curve with that in mind.

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the same
curves as numbers, for any ages, and a new person’s class probabilities
from their own rows.

``` r

grid <- data.frame(id = 1, age = c(20, 25, 30, 35), wants = NA, birth = NA)
hazard <- predict(fit, grid, type = "response")$birth
cbind(age = grid$age, round(hazard[, paste("class", 1:3)], 3))
#>   age class 1 class 2 class 3
#> 1  20   0.028   0.011   0.009
#> 2  25   0.101   0.027   0.007
#> 3  30   0.170   0.082   0.014
#> 4  35   0.139   0.207   0.014
```

Each column is one class’s chance of a first birth in a year at that
age, for someone still childless.

## Personality as a distal outcome

The traits are measured once per person and are thought to differ
between the classes. Putting them into the class model itself would let
them move the classes; the bias-adjusted three-step method (BCH; Bolck,
Croon & Hagenaars, 2004; Vermunt, 2010) keeps the classes found from the
expectations and births, and estimates each class’s mean trait from the
posterior class probabilities, corrected for classification error. That
is
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md),
with one value per person in the order of the fit’s people.

``` r

open_by_person <- people$openness[match(fit$regression$ids, people$id)]
summary(add_outcome(fit, open_by_person, outcome_type = "continuous"))
#> Using 'BCH' bias correction (set `correction` to override).
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 4 of 4 starts that ran to convergence (of 20 requested)
#> Step 1 n           : 1500 (767 incomplete, FIML)
#> Step 3 n           : 1500 (complete)
#> (What these counts mean: ?missing_data)
#> 
#> CONTINUOUS DISTAL OUTCOME (MEANS)
#> Standard errors: Bakk-Oberski-Vermunt corrected (BCH case-clustered sandwich step 3, hessian step 1)
#> ---------------------------------------------------------
#> 
#> Omnibus test (class differences): Wald chi^2(2) = 134.38, p < .001
#> 
#>                  Mean       [95% CI]        SE
#>   Class 1        0.256  [ 0.169,  0.344]     0.045
#>   Class 2        0.019  [-0.074,  0.111]     0.047
#>   Class 3       -0.539  [-0.643, -0.434]     0.053
#> 
#> Pairwise class differences:
#>                     Difference       [95% CI]        P-Value
#>   Class 2 vs 1        -0.237  [-0.373, -0.102]    < .001
#>   Class 3 vs 1        -0.795  [-0.931, -0.659]    < .001
#>   Class 3 vs 2        -0.557  [-0.701, -0.413]    < .001
#> =========================================================
```

Read with the curves above: the class whose first births come earliest
scores highest on openness, and the mostly child-free class scores
lowest, about 0.8 standard deviations below it. The data were made with
means of 0.3, 0 and -0.5.

The standard errors carry the uncertainty of the classes themselves (the
default `se = "corrected"`); see
[`?add_outcome`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
for the other choices and for outcomes that are categorical.

## For whom does a treatment work?

A randomized trial answers “does the treatment work on average?”. The
average can hide a mix: people the treatment helps a lot and people it
does not help at all. A mixture regression asks the next question
directly: are there classes of people whose *treatment effect* differs,
and who is in them?

The data below are simulated, so the answer is known. Six hundred people
are assigned to treatment or control by a coin flip and have their
symptoms measured at four visits (visit 0 is before treatment starts).
Behind the data are two classes: *responders*, whose symptoms fall by
about two points a visit when treated, and *non-responders*, whom the
treatment does not change. People with more social support (`support`, a
standardized score) are more often responders. About one person in
twelve still in the study drops out after each visit; their later visits
are missing.

``` r

set.seed(20261129)
n <- 600
people <- data.frame(id      = 1:n,
                     treat   = rbinom(n, 1, 0.5),
                     support = round(rnorm(n), 2),
                     female  = rbinom(n, 1, 0.5))
responder <- rbinom(n, 1, plogis(-0.4 + 1.0 * people$support + 0.5 * people$female))
trial <- merge(people, data.frame(id = rep(1:n, each = 4), visit = rep(0:3, n)))
trial <- trial[order(trial$id, trial$visit), ]
r <- responder[trial$id]
trial$symptoms <- round(ifelse(r == 1, 22, 24) - 0.3 * trial$visit -
                        ifelse(r == 1, 2, 0) * trial$treat * trial$visit +
                        rnorm(nrow(trial), 0, 2.5), 1)
# about 8% of those still in the study drop out after each visit
dropped <- tapply(trial$visit, trial$id, function(v)
  cumsum(c(0, rbinom(3, 1, 0.08))) > 0)
trial$symptoms[unlist(dropped)] <- NA
rownames(trial) <- NULL
head(trial)
#>   id treat support female visit symptoms
#> 1  1     0   -0.13      1     0     21.0
#> 2  1     0   -0.13      1     1     23.8
#> 3  1     0   -0.13      1     2     21.5
#> 4  1     0   -0.13      1     3     19.9
#> 5  2     1    1.50      1     0     19.4
#> 6  2     1    1.50      1     1     19.2
```

The missing visits need nothing special: a missing `symptoms` value
drops that value only, and each person keeps the visits they came to.

Each class gets its own symptom level, its own change per visit without
treatment (`visit`), and its own extra change per visit under treatment
(`visit:treat`). There is no separate `treat` term: thanks to the coin
flip, the two arms start out the same at visit 0, and the treatment can
only show up as a difference in change.

``` r

treatment_by_class <- list(symptoms = list(family = "gaussian",
                                           by_class = ~ visit + visit:treat))
trial_fits <- lapply(1:3, function(k)
  fit_mixture_regression(trial, id = "id", n_classes = k,
                         outcomes = treatment_by_class, random_state = 1))
data.frame(classes = 1:3,
           LL  = sapply(trial_fits, function(f) round(f$metrics$ll, 2)),
           BIC = sapply(trial_fits, function(f) round(f$metrics$bic, 2)))
#>   classes       LL      BIC
#> 1       1 -5574.86 11175.31
#> 2       2 -5275.72 10609.02
#> 3       3 -5271.34 10632.24
```

The BIC is lowest at two classes.

``` r

trial_fits[[2]]
#> Mixture regression: 2 classes, 600 people, 2400 rows
#> Outcomes: symptoms (gaussian)
#> Log-likelihood -5275.725, 9 parameters, BIC 10609.02
#> Class sizes: 0.562 0.438 
#> 
#> symptoms (gaussian):
#>                   class 1 class 2
#> (Intercept)       23.8835 21.8136
#> visit             -0.2500 -0.3033
#> visit:treat       -0.0165 -1.9048
#> residual variance  6.6523  5.9135
#> 
#> Standard errors: measurement_estimates(fit).
```

One class’s symptoms barely move under treatment (`visit:treat` near 0);
the other’s fall by almost two points a visit, the effect the data were
made with. The average effect over everyone, about -0.9 a visit in the
one-class model, describes nobody in particular.

### Is the difference real?

The one-class model is not the right comparison for “does the effect
differ?”, because it also forces everyone to share a level. The right
one keeps the two classes and makes only the treatment effect the same
for both: `visit:treat` moves from `by_class` to `shared`. The two
models are nested, so a likelihood-ratio test compares them.

``` r

same_effect <- fit_mixture_regression(trial, id = "id", n_classes = 2,
  outcomes = list(symptoms = list(family = "gaussian", by_class = ~ visit,
                                  shared = ~ visit:treat)),
  random_state = 1)
lr_test(same_effect, trial_fits[[2]])
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -5364.2464   parameters = 8
#>   Full       : LL =   -5275.7246   parameters = 9
#>   -2 x diff  : 177.0435   df = 1   p = < 1e-16
#>   The restriction is rejected: the full model fits significantly better.
```

Giving each class its own treatment effect improves the fit by far more
than chance would: the effect does differ between the classes.

### Who is in the class the treatment helps?

Person-level variables that may predict class membership go in
`predictors`. They enter the model itself, as a multinomial logistic
regression of the class on them.

``` r

who <- fit_mixture_regression(trial, id = "id", n_classes = 2,
                              outcomes = treatment_by_class,
                              predictors = ~ support + female, random_state = 1)
est <- measurement_estimates(who)
est[est$parameter == "class_regression", c("item", "class", "estimate", "se", "p_value")]
#>         item class    estimate        se      p_value
#> 9  Intercept     1  0.21273260 0.1641293 1.949314e-01
#> 10   support     1 -0.89635267 0.1301548 5.705327e-12
#> 11    female     1  0.09298714 0.2223975 6.758650e-01
```

The class regression is written against the last class (here the
responders): each coefficient is the change in the log-odds of being in
class 1, the non-responders, rather than class 2. One standard deviation
more social support lowers those log-odds by about 0.9, so it multiplies
the odds of being a responder by about exp(0.9) = 2.5. Gender shows no
clear effect. The data were made with an effect of 0.5 for `female`, but
that is too small to pick out reliably from 600 people.

Finally, a check that costs one line. Classes are kinds of people who
existed before the coin was flipped, so the arms should hold them in
about equal shares.

``` r

arm <- people$treat[match(who$regression$ids, people$id)]
round(prop.table(table(arm, class = class_assignments(who)), 1), 2)
#>    class
#> arm    1    2
#>   0 0.57 0.43
#>   1 0.56 0.44
```

If one arm held far more responders, the classes would be picking up the
treatment itself rather than the people, and their meaning would need a
second look.

### The two curves

Each class’s expected symptoms over the visits, without and with
treatment (`at` fixes the other predictors):

``` r

op <- par(mfrow = c(1, 2))
plot(who, x_var = "visit", at = list(treat = 0), main = "Control", ylim = c(14, 29))
plot(who, x_var = "visit", at = list(treat = 1), main = "Treated", ylim = c(14, 29))
```

![plot of chunk plot-trial](mixture_regression-plot-trial-1.png)

plot of chunk plot-trial

``` r

par(op)
```

In the control arm the two classes differ only by about two points in
level and change little. In the treated arm they part ways. This is also
why a person’s class is less certain in the control arm: there, the only
clues are their symptom level and their social support.

The repeated visits are what make this model trustworthy. With a single
measurement per person, classes can also come from the *shape* of the
outcome’s distribution: a skewed score splits neatly into a “low and
steady” and a “high and spread out” class whether or not two kinds of
people exist (Bauer & Curran, 2003). Four visits per person, and a
treatment effect that is read off the change between them, leave much
less room for that.

## References

Bauer, D. J., & Curran, P. J. (2003). Distributional assumptions of
growth mixture models: Implications for overextraction of latent
trajectory classes. *Psychological Methods*, *8*(3), 338-363.
<https://doi.org/10.1037/1082-989X.8.3.338>

Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
structure models with categorical variables: One-step versus three-step
estimators. *Political Analysis*, *12*(1), 3-27.
<https://doi.org/10.1093/pan/mph001>

Muthén, B., & Masyn, K. (2005). Discrete-time survival mixture analysis.
*Journal of Educational and Behavioral Statistics*, *30*(1), 27-58.
<https://doi.org/10.3102/10769986030001027>

Özoruç, İ., Vermunt, J. K., Ivanova, K., & van Scheppingen, M. (2026).
Big Five personality traits and trajectories of fertility expectations
across the reproductive age period. *Journal of Personality*, *94*,
547-562. <https://doi.org/10.1111/jopy.70021>

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, *18*(4), 450-469.
<https://doi.org/10.1093/pan/mpq025>
