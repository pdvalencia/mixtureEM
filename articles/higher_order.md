# Profiles of Profiles: Higher-Order Latent Class Analysis

``` r

library(mixtureEM)
```

## The question

Many constructs have several dimensions, and each dimension has its own
types. Adolescent health risk is one: a student can be a fighter or not,
can be low or high on sadness, can drink or use several substances, can
be sexually inactive or take sexual risks. A latent class analysis of
each dimension finds its types. The next question is about the
combinations: *which types tend to go together?* Is the student who
fights also the one who uses several substances, or are those different
students?

The common way to answer it is in two passes: one latent class analysis
per dimension, each student given their most likely type, and a second
latent class analysis run on those assigned types. That ignores the fact
that the assignments are uncertain, and the uncertainty is not small: a
student whose answers sit between two types is counted as certainly one
of them.

[`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
fits both layers in one model. Each dimension has its types (first-order
classes), and a second layer of latent classes, the overall
**profiles**, sits above them. Given the profile, the types of the
different dimensions are independent; given the type, the items of a
dimension are independent. Classification error in the types is carried
into the profiles instead of being ignored.

What a latent class analysis is, and how to read its fit statistics, is
in
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md).
This vignette assumes it.

## The data

`yrbs2005` is the 2005 national Youth Risk Behavior Survey, 13,840 high
school students (public domain, from the CDC). Besides the twelve items
used in
[`vignette("survey_lca")`](https://pdvalencia.github.io/mixtureEM/articles/survey_lca.md),
it carries four of the questionnaire’s own domains with four or five
yes/no items each:

``` r

data(yrbs2005)
blocks <- list(
  violence  = yrbs2005[, c("carried_weapon_30d", "carried_gun_30d",
                           "fought_12m", "fight_injury_12m",
                           "fought_school_12m")],
  mood      = yrbs2005[, c("sad_2wks_12m", "considered_suicide_12m",
                           "planned_suicide_12m", "attempted_suicide_12m")],
  substance = yrbs2005[, c("smoked_30d", "drank_30d", "binge_drink_30d",
                           "marijuana_30d", "cocaine_30d")],
  sex       = yrbs2005[, c("had_sex_ever", "sex_before_13",
                           "sex_4plus_partners", "sex_current_3m")]
)
sapply(blocks, function(b) round(colMeans(b, na.rm = TRUE), 2))
#> $violence
#> carried_weapon_30d    carried_gun_30d         fought_12m   fight_injury_12m 
#>               0.18               0.05               0.36               0.04 
#>  fought_school_12m 
#>               0.13 
#> 
#> $mood
#>           sad_2wks_12m considered_suicide_12m    planned_suicide_12m 
#>                   0.30                   0.17                   0.13 
#>  attempted_suicide_12m 
#>                   0.09 
#> 
#> $substance
#>      smoked_30d       drank_30d binge_drink_30d   marijuana_30d     cocaine_30d 
#>            0.22            0.44            0.25            0.21            0.04 
#> 
#> $sex
#>       had_sex_ever      sex_before_13 sex_4plus_partners     sex_current_3m 
#>               0.52               0.07               0.17               0.38
```

Some answers are missing, and about one student in nine skipped the
whole block on sexual behaviour. Both are allowed: missing items and
missing dimensions are summed out under the assumption that they are
missing at random, and the printout counts the students missing each
dimension.

## Step 1: how many types in each dimension?

Settle the first layer first. Each dimension is an ordinary latent class
analysis of its own items, so its number of types is chosen as usual,
one dimension at a time:

``` r

bic_types <- suppressWarnings(sapply(blocks, function(b)
  sapply(1:3, function(k)
    fit_mixture(b, n_classes = k, measurement = "binary", n_init = 50,
                random_state = 1)$metrics$bic)))
rownames(bic_types) <- paste(1:3, "types")
round(bic_types)
#>         violence  mood substance   sex
#> 1 types    51440 47560     65213 51075
#> 2 types    44077 37903     52029 37587
#> 3 types    42438 37779     51232 37112
```

([`suppressWarnings()`](https://rdrr.io/r/base/warning.html) only hides
the note, repeated for every fit, that the students who skipped a whole
domain were left out of that domain’s analysis.)

The lowest BIC is at three types in every column. For violence and
substance use, with five items each, three types it is. For mood and
sex, with four items each, three types is a model the data cannot pin
down, however well it fits: with four yes/no items, a three-class model
has several sets of values that reproduce the data equally well
(Goodman, 1974), and the BIC cannot see that, because it only counts
parameters.
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
says so in a warning
([`?identification`](https://pdvalencia.github.io/mixtureEM/reference/identification.md)).
Two types it is for those two domains, so the types are **3, 2, 3 and
2**.

## Step 2: how many profiles?

With the types settled, fit the profiles for an increasing number of
profiles:

``` r

n_types <- c(violence = 3, mood = 2, substance = 3, sex = 2)
fits <- lapply(1:5, function(C)
  fit_higher_order(blocks, n_types = n_types, n_profiles = C, n_init = 50,
                   random_state = 1))
data.frame(profiles = 1:5,
           loglik = sapply(fits, function(f) round(f$loglik, 2)),
           parameters = sapply(fits, function(f) f$n_params),
           BIC = sapply(fits, function(f) round(f$metrics$bic, 1)))
#>   profiles    loglik parameters      BIC
#> 1        1 -84332.58         52 169161.0
#> 2        2 -82509.21         59 165581.0
#> 3        3 -82404.56         66 165438.5
#> 4        4 -82382.18         73 165460.4
#> 5        5 -82372.75         80 165508.3
```

One profile is the four separate analyses side by side: with nothing
above them, the dimensions are unrelated. Every profile after that lets
them go together, and the log-likelihood rises a lot from one profile to
two and again to three, then barely. The BIC is lowest at three
profiles.

The order matters. Choosing the types and the profiles together would
let a dimension’s number of types drift with the number of profiles, so
that “type 2 of substance use” means something different in each
candidate model. Settling the types first, dimension by dimension, keeps
their meaning fixed while the profiles are compared.

## Reading the profiles

``` r

fit <- fits[[3]]
fit
#> Higher-order latent class model: 3 profiles over 4 dimensions
#>   violence: 3 types, 5 binary items
#>   mood: 2 types, 4 binary items
#>   substance: 3 types, 5 binary items
#>   sex: 2 types, 4 binary items
#> Log-likelihood -82404.562, 66 free parameters, BIC 165438.456
#> Cases missing a whole dimension: violence 5, mood 57, substance 26, sex 1515
#> 
#> Profile sizes
#> Profile 1 Profile 2 Profile 3 
#>     0.437     0.432     0.131 
#> 
#> What each profile is made of: P(type | profile)
#> violence
#>           Type 1 Type 2 Type 3
#> Profile 1  0.565  0.356  0.079
#> Profile 2  0.889  0.095  0.016
#> Profile 3  0.242  0.351  0.407
#> mood
#>           Type 1 Type 2
#> Profile 1  0.794  0.206
#> Profile 2  0.940  0.060
#> Profile 3  0.624  0.376
#> substance
#>           Type 1 Type 2 Type 3
#> Profile 1  0.487  0.462   0.05
#> Profile 2  0.952  0.047   0.00
#> Profile 3  0.002  0.168   0.83
#> sex
#>           Type 1 Type 2
#> Profile 1  0.358  0.642
#> Profile 2  0.851  0.149
#> Profile 3  0.061  0.939
```

Read the composition table one dimension at a time, and name the types
first.
[`measurement_estimates()`](https://pdvalencia.github.io/mixtureEM/reference/measurement_estimates.md)
says what each type is in terms of its items:

``` r

me <- measurement_estimates(fit)
#> 18 probabilities sit at the boundary (column `boundary`); their standard errors are not interpretable. See ?measurement_estimates.
me <- me[me$parameter == "probability", c("dimension", "item", "type", "estimate")]
types <- reshape(me, idvar = c("dimension", "item"), timevar = "type",
                 direction = "wide")
names(types)[-(1:2)] <- paste("type", 1:3)
types[, -(1:2)] <- round(types[, -(1:2)], 2)
types
#>    dimension                   item type 1 type 2 type 3
#> 1   violence     carried_weapon_30d   0.07   0.17   1.00
#> 4   violence        carried_gun_30d   0.00   0.00   0.58
#> 7   violence             fought_12m   0.06   1.00   0.80
#> 10  violence       fight_injury_12m   0.00   0.10   0.18
#> 13  violence      fought_school_12m   0.00   0.41   0.38
#> 16      mood           sad_2wks_12m   0.21   0.78     NA
#> 18      mood considered_suicide_12m   0.03   0.89     NA
#> 20      mood    planned_suicide_12m   0.02   0.70     NA
#> 22      mood  attempted_suicide_12m   0.01   0.52     NA
#> 24 substance             smoked_30d   0.05   0.31   0.87
#> 27 substance              drank_30d   0.12   1.00   0.91
#> 30 substance        binge_drink_30d   0.00   0.64   0.71
#> 33 substance          marijuana_30d   0.05   0.28   0.89
#> 36 substance            cocaine_30d   0.00   0.01   0.28
#> 39       sex           had_sex_ever   0.10   1.00     NA
#> 41       sex          sex_before_13   0.00   0.16     NA
#> 43       sex     sex_4plus_partners   0.00   0.36     NA
#> 45       sex         sex_current_3m   0.00   0.82     NA
```

Violence: type 1 neither fights nor carries anything, type 2 fights,
type 3 carries a weapon (and often a gun). Mood: type 1 low distress,
type 2 serious distress, most of whom considered suicide. Substance use:
type 1 abstains, type 2 drinks (two in three binge), type 3 uses several
substances. Sex: type 1 not yet active, type 2 active.

With the types named, the profiles read off the composition table:

- **Profile 1**, 44% of students: mostly drinkers and sexually active, a
  third of them fighters, some distress. A common adolescent pattern
  rather than a high-risk one.
- **Profile 2**, 43%: low on every dimension.
- **Profile 3**, 13%: high on every dimension at once. Most use several
  substances, most fight or carry a weapon, nearly all are sexually
  active, and this profile has the most distress of the three.

That last profile is the answer to the opening question: the student who
uses several substances *is*, more often than not, the one who fights
and the one who is distressed.
[`profile_table()`](https://pdvalencia.github.io/mixtureEM/reference/profile_table.md)
has every one of these probabilities with its standard error:

``` r

head(profile_table(fit))
#>   dimension type profile probability         se profile_size profile_size_se
#> 1  violence    1       1   0.5654948 0.02775682    0.4372005      0.03047934
#> 2  violence    1       2   0.8891428 0.01598509    0.4322003      0.03981272
#> 3  violence    1       3   0.2416146 0.02686830    0.1305992      0.01793427
#> 4  violence    2       1   0.3559574 0.02042329    0.4372005      0.03047934
#> 5  violence    2       2   0.0948990 0.01526632    0.4322003      0.03981272
#> 6  violence    2       3   0.3510518 0.02465526    0.1305992      0.01793427
```

``` r

plot(fit)
```

![plot of chunk plot](higher_order-plot-1.png)

plot of chunk plot

## One step, two steps or three

[`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
has three estimators, set by `n_steps`:

- **One step** (the default) fits everything together.
- **Two steps** first fits each dimension’s types on their own, then
  holds those item probabilities fixed and estimates the profiles (Bakk
  & Kuha, 2018). The types then mean the same thing whatever number of
  profiles is fitted.
- **Three steps** assigns each student their most likely type in each
  dimension, measures how often that assignment is wrong, and fits the
  profiles to the assigned types with that error held fixed (Vermunt,
  2010).

``` r

fit2 <- fit_higher_order(blocks, n_types = n_types, n_profiles = 3,
                         n_steps = 2, n_init = 50, random_state = 1)
fit3 <- fit_higher_order(blocks, n_types = n_types, n_profiles = 3,
                         n_steps = 3, n_init = 50, random_state = 1)
sizes <- rbind(one_step   = sort(fit$profile_sizes, decreasing = TRUE),
               two_step   = sort(fit2$profile_sizes, decreasing = TRUE),
               three_step = sort(fit3$profile_sizes, decreasing = TRUE))
colnames(sizes) <- c("largest", "middle", "smallest")
round(sizes, 3)
#>            largest middle smallest
#> one_step     0.437  0.432    0.131
#> two_step     0.492  0.408    0.100
#> three_step   0.453  0.420    0.126
```

The three estimators give profiles of similar sizes, not identical ones.
On simulated data whose true profiles are known, the one-step estimator
recovered what each profile is made of more closely than the two-step
one in most replications, and was not worse on average in any condition,
which is why it is the default. The stepwise estimators earn their place
when the types must not move: when the number of profiles is being
compared, or when the types were already published and the profiles are
a new question about them.

## What predicts the profiles?

[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
relates the profiles to predictors while holding the measurement part of
the fit fixed, so adding a predictor does not change what the profiles
are:

``` r

cov_fit <- add_covariates(fit, yrbs2005[, c("sex", "grade")])
#> Using 'ML' bias correction (set `correction` to override).
#> 22 cases missing a predictor were left out of the class-membership regression (n = 13818 used). Set `missing_predictors = "mean"` to complete them instead.
summary(cov_fit)
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 5 of 5 starts that ran to convergence (of 50 requested)
#> Step 1 n           : 13840 (13840 incomplete, FIML)
#> Step 3 n           : 13818 of 13840 (22 listwise)
#> (What these counts mean: ?missing_data)
#> 
#> CATEGORICAL LATENT VARIABLE REGRESSION (CLASS PREDICTORS)
#> Reference Profile: 1
#> Standard errors: Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>                               OR         [95% CI]         P-Value
#> 
#> Profile 2 ON
#>   Intercept                1.726  [    1.185,     2.515]     0.004
#>   sex.Male                 0.919  [    0.756,     1.118]     0.399
#>   grade.10                 0.759  [    0.626,     0.921]     0.005
#>   grade.11                 0.507  [    0.409,     0.627]    < .001
#>   grade.12                 0.331  [    0.257,     0.426]    < .001
#> 
#> Profile 3 ON
#>   Intercept                0.224  [    0.153,     0.327]    < .001
#>   sex.Male                 2.387  [    1.799,     3.168]    < .001
#>   grade.10                 0.928  [    0.699,     1.231]     0.604
#>   grade.11                 0.758  [    0.552,     1.040]     0.086
#>   grade.12                 0.681  [    0.474,     0.979]     0.038
#> 
#> OMNIBUS TEST PER COVARIATE (effect across all classes)
#> ---------------------------------------------------------
#>                          Wald Chi2   df  P-Value
#>   sex                       73.137    2    < .001
#>   grade                     90.586    6    < .001
#>   Note: a non-significant test beside large coefficients can be the
#>         Hauck-Donner effect; confirm with wald_omnibus_test().
#> =========================================================
```

The comparison is with profile 1, the drinking and sexually active one.
Older students are less likely to be in the low-risk profile 2 than in
profile 1 (an odds ratio of about a third in grade 12 against grade 9),
so the move into profile 1 happens with age. Boys are more than twice as
likely as girls to be in the high-risk profile 3, while grade barely
separates profile 3 from profile 1. The standard errors carry the
uncertainty of the profiles themselves (the “Bakk-Oberski-Vermunt”
line), not only that of the regression.

## Waves instead of dimensions

The same model describes sequences of types across waves of a panel, the
latent class profile model of Chung, Anthony and Schafer (2011): give
one block per wave, the same items in each, and set
`equal_measurement = TRUE` so that a type means the same thing at every
wave. The profiles are then pathways, such as “stays abstinent” or
“starts drinking early”. Unlike a latent transition analysis
([`vignette("lta")`](https://pdvalencia.github.io/mixtureEM/articles/lta.md))
there is no chain from one wave to the next: the waves are linked only
through the pathway.

## Summary

- Choose each dimension’s number of types first, one latent class
  analysis per dimension; then the number of profiles.
- [`fit_higher_order()`](https://pdvalencia.github.io/mixtureEM/reference/fit_higher_order.md)
  fits types and profiles together;
  [`profile_table()`](https://pdvalencia.github.io/mixtureEM/reference/profile_table.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) show what
  each profile is made of.
- `n_steps = 2` and `3` keep the types fixed while the profiles are
  estimated.
- [`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
  and
  [`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
  relate the profiles to other variables without changing them.

## References

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, 83(4), 871-892.

Centers for Disease Control and Prevention (2006). *Youth Risk Behavior
Survey, 2005* \[national public-use data set\].

Chung, H., Anthony, J. C., & Schafer, J. L. (2011). Latent class profile
analysis: An application to stage sequential processes in early onset
drinking behaviours. *Journal of the Royal Statistical Society: Series
A*, 174(3), 689-712.

Goodman, L. A. (1974). Exploratory latent structure analysis using both
identifiable and unidentifiable models. *Biometrika*, 61(2), 215-231.

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, 18(4), 450-469.
