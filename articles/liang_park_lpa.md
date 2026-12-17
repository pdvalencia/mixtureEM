# Latent Profile Analysis: Bystander Responses to Sexual Harassment

This vignette is a complete latent profile analysis (LPA) of real survey
data: choosing the number of profiles, choosing how the profiles’
spreads are modelled, reading the profiles, asking who ends up in each
one, and asking what follows from being in it. It reproduces Study 2 of
Liang and Park (2025).

``` r

library(mixtureEM)
```

## The data

Liang and Park surveyed 312 US employees who had witnessed or heard
about sexual harassment at work, in three waves a week apart. The data
are public on the Open Science Framework but carry no licence, so the
package does not ship them. The code below downloads the authors’ file
and checks that it is, byte for byte, the file this vignette was written
for.

``` r

path <- tempfile(fileext = ".csv")
utils::download.file("https://osf.io/download/sqxcm/", path, mode = "wb",
                     quiet = TRUE)
if (unname(tools::md5sum(path)) != "ec6e0b4191175c2077965618f49cc16b")
  stop("The file at osf.io/sqxcm is not the one this vignette was written ",
       "for (its checksum differs); the numbers below may not reproduce.")

# The file has no header row: its 81 columns are named by position.
cols <- c("T1age", "T1sex", paste0("T1OITSH_", 1:3), paste0("T1Masculine_", 1:2),
          paste0("T1SHexp_", 1:28), paste0("T2anger_", 1:3), paste0("T2emp_", 1:3),
          paste0("T2expect_", 1:4), paste0("T3conf_", 1:3), paste0("T3disc_", 1:4),
          paste0("T3emo_", 1:4), paste0("T3rep_", 1:3), paste0("T3spe_", 1:4),
          paste0("T3POR_", 1:4), "T1OITSH", "T1masculine", "T1SHexp", "T2anger",
          "T2emp", "T2expect", "T3confn", "T3disc", "T3emo", "T3repn", "T3spe",
          "T3NHR_1", "T3PTR_3", "T3por")
raw <- read.csv(path, header = FALSE, col.names = cols, na.strings = "-999")

bystander <- data.frame(
  # Wave 3: how often the person did each of five things (1 = almost never,
  # 5 = always). These are the profile indicators.
  confront = raw$T3confn, distract = raw$T3disc, support = raw$T3emo,
  report = raw$T3repn, discuss = raw$T3spe,
  # Waves 1 and 2: who the person is and how they felt.
  age = raw$T1age, male = raw$T1sex, sh_experience = raw$T1SHexp,
  org_intolerance = raw$T1OITSH, masc_context = raw$T1masculine,
  anger = raw$T2anger, empathy = raw$T2emp, expectancy = raw$T2expect,
  # Wave 3: what happened afterwards.
  harasser_aggression = raw$T3NHR_1, target_gratitude = raw$T3PTR_3,
  third_party_elevation = raw$T3por)
ind <- c("confront", "distract", "support", "report", "discuss")
summary(bystander[, ind])
#>     confront        distract        support          report         discuss    
#>  Min.   :1.000   Min.   :1.000   Min.   :1.000   Min.   :1.000   Min.   :1.00  
#>  1st Qu.:1.000   1st Qu.:1.500   1st Qu.:2.750   1st Qu.:1.000   1st Qu.:1.25  
#>  Median :2.000   Median :2.500   Median :4.250   Median :2.000   Median :2.25  
#>  Mean   :2.226   Mean   :2.591   Mean   :3.759   Mean   :2.410   Mean   :2.49  
#>  3rd Qu.:3.000   3rd Qu.:3.750   3rd Qu.:5.000   3rd Qu.:3.667   3rd Qu.:3.50  
#>  Max.   :5.000   Max.   :5.000   Max.   :5.000   Max.   :5.000   Max.   :5.00
```

The five indicators are scale means: `confront` (confronting the
harasser), `distract` (interrupting or distracting), `support`
(comforting the target), `report` (reporting to someone with authority)
and `discuss` (talking it over with the target afterwards). Look at the
first quartiles: a quarter or more of the sample answered exactly 1,
“almost never”, on `confront` and on `report`. That floor comes back
below.

The authors fitted their models by plain maximum likelihood. The
package’s default adds a weak prior (see
[`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
“bayes_constants”); turning it off makes every number below comparable
with the paper’s tables.

``` r

ml <- list(categorical = 0, latent = 0, variances = 0)
```

## How many profiles?

``` r

enum <- compare_mixtures(bystander[, ind], k_range = 1:6,
                         measurement = "continuous", variances_equal = TRUE,
                         bayes_constants = ml, n_init = 40, random_state = 1)
#> Running Model Selection across K = 1 to 6...
#> 
#> Fitting 1-class model...
#> Fitting 2-class model...
#> Fitting 3-class model...
#> Fitting 4-class model...
#> Fitting 5-class model...
#> Fitting 6-class model...
#> 
#> === Model Selection Summary ===
#>  Classes         LL Params      BIC    SABIC     AIC3 Entropy Separation
#>        1 -2661.949      10 5381.328 5349.611 5353.898   1.000           
#>        2 -2365.867      16 4823.622 4772.875 4779.734   0.886      4.343
#>        3 -2227.088      22 4580.522 4510.745 4520.176   0.905      3.929
#>        4 -2162.524      28 4485.853 4397.046 4409.049   0.933      4.312
#>        5 -2122.386      34 4440.034 4332.198 4346.772   0.923      3.683
#>        6 -2095.555      40 4420.830 4293.963 4311.109   0.916      3.391
#> 
#> -> Best model according to BIC: 6 classes
#>    print(x, columns = "all") adds AIC, CAIC, AWE, ICL, BF and cmP.
```

Up to five profiles these are the log-likelihoods of the paper’s Table
5. At six the paper reports -2080.17, a maximum that forty starts do not
reach here; that model is not a candidate either way. BIC keeps falling
all the way to six profiles. That is common on real data, and it does
not mean six profiles: each extra profile buys a smaller drop, and
somewhere the new profile stops describing a different kind of person
and starts describing a wrinkle in this sample. Liang and Park took
three profiles, where the drop flattens (the “elbow”) and every profile
still has a clear meaning. Entropy and the other columns are discussed
in
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md).

## How should the profiles’ spreads be modelled?

The table above made one assumption silently: inside every profile, each
behaviour has the same spread (variance) in every profile, and the five
behaviours are unrelated once you know someone’s profile. Masyn (2013)
names four ways of writing the inside of a profile, and recommends
trying all four:

- **Type 1**: spreads equal across profiles, behaviours unrelated within
  a profile (what the paper fitted);
- **Type 2**: each profile has its own spreads, behaviours unrelated;
- **Type 3**: spreads and the links between behaviours (covariances)
  equal across profiles;
- **Type 4**: each profile has its own spreads and its own links.

`covariance_types` fits all four over the same range of K, with the
prior off as everywhere else in this vignette. The search uses 40
starts, because with the default 10 the best Type 3 solution at four
profiles is missed.

``` r

types <- compare_mixtures(bystander[, ind], k_range = 1:4,
                          measurement = "continuous", covariance_types = 1:4,
                          bayes_constants = ml, n_init = 40, random_state = 7)
#> Type 1 (variances equal across classes, no covariances): K = 1 to 4...
#> Fitting 1-class model...
#> Fitting 2-class model...
#> Fitting 3-class model...
#> Fitting 4-class model...
#> Type 2 (variances class-varying, no covariances): K = 1 to 4...
#> Fitting 1-class model...
#> Fitting 2-class model...
#> Fitting 3-class model...
#> Fitting 4-class model...
#> Type 3 (variances and covariances equal across classes): K = 1 to 4...
#> Fitting 1-class model...
#> Fitting 2-class model...
#> Fitting 3-class model...
#> Fitting 4-class model...
#> Type 4 (variances and covariances class-varying): K = 1 to 4...
#> Fitting 1-class model...
#> Fitting 2-class model...
#> Fitting 3-class model...
#> Fitting 4-class model...
#> 
#> === Phase 1: the number of classes under each covariance structure ===
#> 
#> === Type 1: variances equal across classes, no covariances ===
#>  Classes         LL Params      BIC    SABIC     AIC3 Entropy Separation
#>        1 -2661.949      10 5381.328 5349.611 5353.898   1.000           
#>        2 -2365.867      16 4823.622 4772.875 4779.734   0.886      4.343
#>        3 -2227.088      22 4580.522 4510.745 4520.176   0.905      3.929
#>        4 -2162.524      28 4485.853 4397.046 4409.049   0.933      4.312
#> 
#> -> Best model according to BIC under Type 1: 4 classes
#> 
#> === Type 2: variances class-varying, no covariances ===
#>  Classes         LL Params       BIC     SABIC      AIC3 Entropy Separation
#>        1 -2661.949      10  5381.328  5349.611  5353.898   1.000           
#>        2  -815.119^     21  1750.842  1684.237  1693.239   0.999      3.487
#>        3   472.228^     32  -760.679  -862.172  -848.455   0.990      2.103
#>        4  1384.627^     43 -2522.305 -2658.686 -2640.254   0.975      1.097
#> 
#> ^ Collapsed at K = 2, 3, 4: a class sits on one value or a flat slice of the data, so its BIC is not comparable and the row is not a candidate. See its warning.
#> 
#> -> Best model according to BIC under Type 2: 1 class
#> 
#> === Type 3: variances and covariances equal across classes ===
#>  Classes         LL Params      BIC    SABIC     AIC3 Entropy
#>        1 -2304.984      20 4724.828 4661.395 4669.968   1.000
#>        2 -2214.379      26 4578.076 4495.613 4506.758   0.926
#>        3 -2136.882      32 4457.539 4356.046 4369.763   0.912
#>        4 -2093.689      38 4405.612 4285.089 4301.378   0.924
#> 
#> -> Best model according to BIC under Type 3: 4 classes
#> 
#> === Type 4: variances and covariances class-varying ===
#>  Classes         LL Params      BIC    SABIC     AIC3 Entropy
#>        1 -2304.984      20 4724.828 4661.395 4669.968   1.000
#>        2 -2109.001*     41 4453.466 4323.428 4341.003   0.917
#>        3  -919.132^     62 2194.330 1997.687 2024.264   0.974
#>        4  -810.291^     83 2097.250 1834.002 1869.581   0.915
#> 
#> * Unreplicated maximum at K = 2 - refit with n_init = 100 before reporting.
#> 
#> ^ Collapsed at K = 3, 4: a class sits on one value or a flat slice of the data, so its BIC is not comparable and the row is not a candidate. See its warning.
#> 
#> -> Best model according to BIC under Type 4: 2 classes
#> 
#> === Phase 2: each structure's best model, side by side ===
#>  Type                                      Structure Classes         LL Params
#>     1 variances equal across classes, no covariances       4 -2162.524      28
#>     2        variances class-varying, no covariances       1 -2661.949      10
#>     3 variances and covariances equal across classes       4 -2093.689      38
#>     4        variances and covariances class-varying       2 -2109.001*     41
#>       BIC    SABIC     AIC3 Entropy
#>  4485.853 4397.046 4409.049   0.933
#>  5381.328 5349.611 5353.898   1.000
#>  4405.612 4285.089 4301.378   0.924
#>  4453.466 4323.428 4341.003   0.917
#> 
#> -> Best model according to BIC: Type 3, 4 classes
#>    Each structure's number of classes is chosen within its own table;
#>    the VLMR test, where requested, compares K with K - 1 under one
#>    structure only. The structures are compared by the information
#>    criteria.
#>    print(x, columns = "all") adds AIC, CAIC, AWE, ICL, BF and cmP.
```

Read the `^` marks first. In Types 2 and 4 most fits *collapsed*: a
profile sits on one value of an item, and the fit’s warning (hidden
above) names it. For example, the three-profile Type 2 fit:

``` r

types$types[["Type 2"]]$models$K3$degenerate[, c("class", "item", "value", "share")]
#>   class    item value share
#> 1     2 support     5     1
#> 2     3  report     1     1
```

Everyone in one profile answered exactly 5 on `support`, and everyone in
another exactly 1 on `report`, so those profiles’ spreads there are
zero. A normal curve with no spread is infinitely tall, so the
likelihood has no top: watch Type 2’s log-likelihood climb from -815 to
+1385 as profiles are added. That is a spike, not a better description
of the data, so these BICs cannot be compared with the others and the
sweep never picks them. The one Type 4 fit left standing, two profiles,
was reached by a single start (the `*`), and is not a solution to report
without a much larger search.

That leaves Types 1 and 3, and here BIC prefers Type 3 at every K: once
you know someone’s profile, the five behaviours still go together
(within a profile of the three-profile Type 3 model, the correlations
run from about .2 to .46; someone who confronts the harasser more also
tends to distract more). Reporting Type 3 is a defensible choice. This
vignette carries the paper’s Type 1, three-profile model forward,
because the aim is to reproduce the paper’s analysis, and its three
profiles are clear and well separated; a reader who prefers Type 3 runs
the rest unchanged with `residual_covariances = "all"`.

## The three-profile solution

``` r

fit <- fit_mixture(bystander[, ind], n_classes = 3, measurement = "continuous",
                   variances_equal = TRUE, bayes_constants = ml,
                   n_init = 40, random_state = 7)
fit
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 3
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 31 iterations)
#> Observations       : 312 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -2227.09
#>   Parameters     : 22
#>   AIC            : 4498.18
#>   BIC            : 4580.52
#>   SABIC          : 4510.75
#>   Rel. Entropy   : 0.9048
#>   Best solution  : found by 25 of 40 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 43.88%
#>   Class 2: 30.08%
#>   Class 3: 26.03%
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
measurement_summary(fit)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CONTINUOUS MEANS
#> Indicator            | Overall | Class 1 | Class 2 | Class 3
#> ------------------------------------------------------------ 
#> confront             |   2.226 |   1.731 |   3.777 |   1.270
#> distract             |   2.591 |   2.399 |   3.760 |   1.563
#> support              |   3.759 |   4.338 |   4.766 |   1.619
#> report               |   2.410 |   2.023 |   4.030 |   1.192
#> discuss              |   2.490 |   2.429 |   3.552 |   1.364
#> =========================================================
```

The profiles are numbered by size. The means are the paper’s Table 6:
profile 1 (44%) supports the target a lot and does little else; profile
2 (30%) is high on everything; profile 3 (26%) is low on everything. The
paper names them after how much personal risk each involves:

``` r

labels <- c("Low-risk intervention", "Active intervention",
            "No/limited intervention")
plot(fit, type = "bar", class_labels = labels,
     main = "Bystander response profiles")
```

![plot of chunk plot](liang_park_lpa-plot-1.png)

plot of chunk plot

How cleanly are people sorted into them?

``` r

classification_diagnostics(fit)
#> =========================================================
#>           AVERAGE POSTERIOR PROBABILITIES (AvePP)        
#> =========================================================
#> Rows: Modal Assignment | Columns: Mean Probability
#> 
#>                  Prob C 1 Prob C 2 Prob C 3
#> Assigned Class 1    0.951    0.031    0.018
#> Assigned Class 2    0.047    0.953    0.000
#> Assigned Class 3    0.015    0.000    0.985
#> =========================================================
#> 
#> =========================================================
#>                CLASSIFICATION TABLE                      
#> =========================================================
#> Rows: model-expected membership | Columns: modal assignment
#> 
#>          Modal 1 Modal 2 Modal 3    Total
#> Class 1 131.2757  4.4061  1.2282 136.9099
#> Class 2   4.2671 89.5937  0.0000  93.8609
#> Class 3   2.4572  0.0002 78.7718  81.2292
#> Total   138.0000 94.0000 80.0000 312.0000
#> 
#> Classification error: 0.0396 (3.96% of 312 cases)
#> =========================================================
#> 
#> Class sizes and classification quality (Masyn, 2013)
#>  Class Proportion  mcaP AvePP     OCC
#>      1      0.439 0.442 0.951  24.967
#>      2      0.301 0.301 0.953  47.256
#>      3      0.260 0.256 0.985 182.204
#> 
#> Class separation: Mahalanobis distance between class means, 
#> against the pooled within-class variance
#>         Class 1 Class 2 Class 3
#> Class 1   0.000   3.929   4.803
#> Class 2   3.929   0.000   7.538
#> Class 3   4.803   7.538   0.000
#> Smallest distance between two classes: 3.929
#> 
#> Modal minus probability-weighted class means of the indicators 
#> (how far exporting a modal class variable moves each profile)
#>         confront distract support report discuss
#> Class 1   -0.001   -0.006  -0.021 -0.008  -0.018
#> Class 2    0.006    0.020   0.013  0.013   0.025
#> Class 3   -0.016   -0.028  -0.022 -0.017  -0.017
```

## Who ends up in which profile?

``` r

covs <- add_covariates(
  fit,
  ~ age + male + sh_experience + org_intolerance + masc_context +
    anger + empathy + expectancy,
  data = bystander
)
#> Using 'ML' bias correction (set `correction` to override).
#> 4 cases missing a predictor were left out of the class-membership regression (n = 308 used). Set `missing_predictors = "mean"` to complete them instead.
summary(covs)
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 25 of 40 starts
#> Step 1 n           : 312 (complete)
#> Step 3 n           : 308 of 312 (4 listwise)
#> (What these counts mean: ?missing_data)
#> 
#> CATEGORICAL LATENT VARIABLE REGRESSION (CLASS PREDICTORS)
#> Reference Class: 1
#> Standard errors: Bakk-Oberski-Vermunt corrected (robust step 3, hessian step 1)
#> ---------------------------------------------------------
#>                               OR         [95% CI]         P-Value
#> 
#> Class 2 ON
#>   Intercept                0.000  [    0.000,     0.000]    < .001
#>   age                      1.011  [    0.981,     1.042]     0.485
#>   male                     3.590  [    1.366,     9.431]     0.010
#>   sh_experience            4.885  [    2.180,    10.945]    < .001
#>   org_intolerance          2.513  [    1.509,     4.186]    < .001
#>   masc_context             0.565  [    0.106,     3.001]     0.503
#>   anger                    3.406  [    1.301,     8.915]     0.013
#>   empathy                  1.107  [    0.547,     2.241]     0.778
#>   expectancy               2.129  [    1.204,     3.763]     0.009
#> 
#> Class 3 ON
#>   Intercept               25.354  [    0.613,  1048.980]     0.089
#>   age                      1.013  [    0.985,     1.042]     0.372
#>   male                     2.503  [    1.191,     5.259]     0.015
#>   sh_experience            0.401  [    0.163,     0.990]     0.048
#>   org_intolerance          1.198  [    0.791,     1.813]     0.393
#>   masc_context             1.538  [    0.313,     7.555]     0.596
#>   anger                    1.066  [    0.627,     1.812]     0.815
#>   empathy                  0.538  [    0.315,     0.917]     0.023
#>   expectancy               0.539  [    0.338,     0.860]     0.010
#> 
#> OMNIBUS TEST PER COVARIATE (effect across all classes)
#> ---------------------------------------------------------
#>                          Wald Chi2   df  P-Value
#>   age                        0.995    2     0.608
#>   male                       9.189    2     0.010
#>   sh_experience             20.604    2    < .001
#>   org_intolerance           12.645    2     0.002
#>   masc_context               1.079    2     0.583
#>   anger                      6.518    2     0.038
#>   empathy                    6.362    2     0.042
#>   expectancy                17.316    2    < .001
#>   Note: a non-significant test beside large coefficients can be the
#>         Hauck-Donner effect; confirm with wald_omnibus_test().
#> =========================================================
```

This is the three-step approach: the profiles above are held fixed while
the covariates are related to them, and the uncertainty in who belongs
where is carried into the estimates. Four people have a missing
covariate, so 308 are used. The reference profile is profile 1,
*low-risk intervention*. Each odds ratio (OR) says how the odds of being
in profile 2 or 3 rather than profile 1 change per unit of the
covariate: above 1 the odds go up, below 1 they go down (`male` is 1 for
men, 0 for women).

Compared with the low-risk profile, people who see their organisation as
intolerant of harassment (`org_intolerance`), who felt angry about the
incident, who expect harassment can be stopped (`expectancy`) and who
have been harassed more themselves (`sh_experience`) are more likely to
be active interveners. Empathy and expectancy make the no/limited
profile less likely. Men are more likely than women to be in either of
the other two profiles: the low-risk, support-only pattern is more
common among women. Age and the masculine job context make no clear
difference.

The paper’s Table 7 assigned every person to their single most likely
profile before correcting; the package’s default spreads each person
over the profiles by their probabilities, which Bakk, Tekle and Vermunt
(2013) found to work at least as well. The paper’s version is one
argument away:

``` r

covs_modal <- add_covariates(
  fit,
  ~ age + male + sh_experience + org_intolerance + masc_context +
    anger + empathy + expectancy,
  data = bystander, assignment = "modal"
)
#> Using 'ML' bias correction (set `correction` to override).
#> 4 cases missing a predictor were left out of the class-membership regression (n = 308 used). Set `missing_predictors = "mean"` to complete them instead.
# Active versus low-risk intervention, as odds ratios
round(coef(covs_modal)[2, -1], 2)
#>             age            male   sh_experience org_intolerance    masc_context 
#>            1.01            4.02            5.08            2.47            0.46 
#>           anger         empathy      expectancy 
#>            4.18            1.08            1.96
```

These are the paper’s “active versus low-risk” column of Table 7 (1.01,
4.02, 5.08, 2.47, 0.46, 4.18, 1.08, 1.96). The default’s odds ratios
above are smaller for gender and anger: that is how much the choice of
assignment rule can move a result, and why a methods section should name
it.

## What follows from the profile?

The third wave also asked what happened after the person acted: how
aggressive the harasser was towards them, how grateful the target was,
and how much other onlookers were morally uplifted (“elevation”).

``` r

summary(add_outcome(fit, bystander$harasser_aggression,
                    outcome_type = "continuous"))
#> Using 'BCH' bias correction (set `correction` to override).
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 25 of 40 starts
#> Step 1 n           : 312 (complete)
#> Step 3 n           : 312 (complete)
#> (What these counts mean: ?missing_data)
#> 
#> CONTINUOUS DISTAL OUTCOME (MEANS)
#> Standard errors: Bakk-Oberski-Vermunt corrected (BCH case-clustered sandwich step 3, hessian step 1)
#> ---------------------------------------------------------
#> 
#> Omnibus test (class differences): Wald chi^2(2) = 170.06, p < .001
#> 
#>                  Mean       [95% CI]        SE
#>   Class 1        2.415  [ 2.219,  2.612]     0.100
#>   Class 2        3.416  [ 3.205,  3.626]     0.107
#>   Class 3        1.486  [ 1.286,  1.687]     0.102
#> 
#> Pairwise class differences:
#>                     Difference       [95% CI]        P-Value
#>   Class 2 vs 1         1.001  [ 0.702,  1.300]    < .001
#>   Class 3 vs 1        -0.929  [-1.214, -0.643]    < .001
#>   Class 3 vs 2        -1.929  [-2.220, -1.639]    < .001
#> =========================================================
summary(add_outcome(fit, bystander$target_gratitude,
                    outcome_type = "continuous"))
#> Using 'BCH' bias correction (set `correction` to override).
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 25 of 40 starts
#> Step 1 n           : 312 (complete)
#> Step 3 n           : 311 of 312 (1 no outcome)
#> (What these counts mean: ?missing_data)
#> 
#> CONTINUOUS DISTAL OUTCOME (MEANS)
#> Standard errors: Bakk-Oberski-Vermunt corrected (BCH case-clustered sandwich step 3, hessian step 1)
#> ---------------------------------------------------------
#> 
#> Omnibus test (class differences): Wald chi^2(2) = 193.25, p < .001
#> 
#>                  Mean       [95% CI]        SE
#>   Class 1        3.035  [ 2.825,  3.244]     0.107
#>   Class 2        3.938  [ 3.740,  4.137]     0.101
#>   Class 3        1.747  [ 1.510,  1.984]     0.121
#> 
#> Pairwise class differences:
#>                     Difference       [95% CI]        P-Value
#>   Class 2 vs 1         0.904  [ 0.604,  1.203]    < .001
#>   Class 3 vs 1        -1.288  [-1.610, -0.965]    < .001
#>   Class 3 vs 2        -2.191  [-2.500, -1.882]    < .001
#> =========================================================
summary(add_outcome(fit, bystander$third_party_elevation,
                    outcome_type = "continuous"))
#> Using 'BCH' bias correction (set `correction` to override).
#> =========================================================
#>              STRUCTURAL MODEL SUMMARY                    
#> =========================================================
#>   Best solution  : found by 25 of 40 starts
#> Step 1 n           : 312 (complete)
#> Step 3 n           : 311 of 312 (1 no outcome)
#> (What these counts mean: ?missing_data)
#> 
#> CONTINUOUS DISTAL OUTCOME (MEANS)
#> Standard errors: Bakk-Oberski-Vermunt corrected (BCH case-clustered sandwich step 3, hessian step 1)
#> ---------------------------------------------------------
#> 
#> Omnibus test (class differences): Wald chi^2(2) = 204.18, p < .001
#> 
#>                  Mean       [95% CI]        SE
#>   Class 1        2.300  [ 2.134,  2.466]     0.085
#>   Class 2        3.246  [ 3.051,  3.441]     0.099
#>   Class 3        1.400  [ 1.236,  1.565]     0.084
#> 
#> Pairwise class differences:
#>                     Difference       [95% CI]        P-Value
#>   Class 2 vs 1         0.946  [ 0.683,  1.209]    < .001
#>   Class 3 vs 1        -0.900  [-1.138, -0.662]    < .001
#>   Class 3 vs 2        -1.846  [-2.100, -1.591]    < .001
#> =========================================================
```

These are BCH-corrected means (Bolck, Croon and Hagenaars, 2004): each
person’s answer counts towards each profile with a weight that undoes
the classification error, so the means are not diluted by people sorted
into the wrong profile. On all three outcomes the active interveners
score highest and the no/limited group lowest: acting draws more
aggression from the harasser, and also more gratitude and more elevation
from everyone else.

## References

Bakk, Z., Tekle, F. B., & Vermunt, J. K. (2013). Estimating the
association between latent class membership and external variables using
bias-adjusted three-step approaches. *Sociological Methodology*,
*43*(1), 272-311. <https://doi.org/10.1177/0081175012470644>

Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
structure models with categorical variables: One-step versus three-step
estimators. *Political Analysis*, *12*(1), 3-27.
<https://doi.org/10.1093/pan/mph001>

Liang, Y., & Park, Y. (2025). A spectrum of bystander actions: Latent
profile analysis of sexual harassment intervention behavior at work.
*Journal of Applied Psychology*. Advance online publication.
<https://dx.doi.org/10.1037/apl0001280>. Data: <https://osf.io/z7d6t/>.

Masyn, K. E. (2013). Latent class analysis and finite mixture modeling.
In T. D. Little (Ed.), *The Oxford Handbook of Quantitative Methods*
(Vol. 2, pp. 551-611). Oxford University Press.
