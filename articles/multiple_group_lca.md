# Multiple-Group Latent Class Analysis

``` r

library(mixtureEM)
```

## The question

A latent class model assumes the classes mean the same thing to every
case in the data. When the data span groups — here, four grades of high
school — that assumption is worth checking rather than taking for
granted, and it splits into two questions that have to be asked in that
order. First, *measurement invariance*: do the twelve health-risk items
mean the same thing to a ninth-grader as to a twelfth-grader, in the
sense that the same class membership implies the same item-response
probabilities regardless of grade? Second, and only once the first is
settled, *prevalence*: are the risk classes more common in some grades
than others? A prevalence comparison between groups whose items do not
function the same way is comparing different things.

Clogg and Goodman (1985) introduced the simultaneous — multiple-group —
latent structure model, and set out the three models as a ladder. Their
vocabulary is worth having, because it is the vocabulary the literature
uses:

| The model | `group_effects` | Clogg and Goodman’s name |
|----|----|----|
| items and class sizes both free by grade | `"both"` | heterogeneous, unrestricted |
| items pooled, class sizes free by grade | `"prevalence"` | partially homogeneous |
| items and class sizes both pooled | `"none"` | homogeneous |

The middle rung is the one that carries the invariance assumption: in
it, as Kankaraš, Moors and Vermunt (2011) put it, “the relationships
between indicator items and the latent variable are identical across
groups so that the class memberships have the same meaning in all
groups.” So the pipeline below fits all three models, tests the middle
rung against the top one first, and only then tests the bottom rung
against the middle.

The worked example is Collins and Lanza’s (2010, ch. 5). It uses the
same `yrbs2005` data as
[`vignette("survey_lca")`](https://pdvalencia.github.io/mixtureEM/articles/survey_lca.md),
but unweighted, matching how they present it; see that vignette for the
same items analysed with the sampling design in play.

## Data

`grade` is a factor with levels 9 through 12, with no missing values in
the bundled sample:

``` r

data(yrbs2005)
items <- yrbs2005[, 3:14]
grade <- yrbs2005$grade
table(grade)
#> grade
#>    9   10   11   12 
#> 3332 3470 3529 3509
```

## Step 1: do the items mean the same thing in every grade?

The invariant model first. `group_effects = "prevalence"` pools the
item-response probabilities across grades — that pooling *is* the
measurement-invariance assumption — while letting each grade have its
own class sizes:

``` r

set.seed(1)
m_free <- fit_mixture(items, n_classes = 5, measurement = "binary",
                      group = grade, group_effects = "prevalence",
                      n_init = 20, max_iter = 2000, n_steps = 1)
m_free
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 5
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 73 iterations)
#> Observations       : 13840 (3802 incomplete, FIML)
#> Missing Data       : 7186 / 166080 cells (4.3%) in 12 items — FIML (MAR assumption)
#> ---------------------------------------------------------
#>   Log-Likelihood : -48032.86
#>   Parameters     : 76
#>   AIC            : 96217.72
#>   BIC            : 96790.41
#>   SABIC          : 96548.89
#>   Rel. Entropy   : 0.8046
#>   Best solution  : found by 6 of 20 starts
#>   (Known-class scale, counting the grouping variable's own proportions: metrics$ll_knownclass = -67215.74, metrics$n_params_knownclass = 79.)
#> ---------------------------------------------------------
#> Class Weights (Sizes, pooled across groups):
#>   Class 1: 66.06%
#>   Class 2: 13.17%
#>   Class 3: 10.13%
#>   Class 4: 5.91%
#>   Class 5: 4.73%
#>   (Prevalence varies by group; see class_sizes(model) for the by-group breakdown.)
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
```

The solution above was reached by 6 of the 20 starts that ran to
convergence.

`group_effects = "both"` frees the item-response probabilities by grade
as well as the class sizes, and comparing the two by likelihood ratio
tests exactly the assumption the invariant model is making:

``` r

set.seed(1)
m_both <- fit_mixture(items, n_classes = 5, measurement = "binary",
                      group = grade, group_effects = "both",
                      n_init = 20, max_iter = 2000, n_steps = 1)
#> Warning: The reported solution was found by 1 of 5 starts that ran to
#> convergence, out of 20 requested. EM climbs the peak it starts nearest, so a
#> maximum seen once may be the best of a small sample of the likelihood surface
#> rather than the best there is: refit with n_init = 100 before reporting.
lr_test(m_free, m_both)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =  -48032.8623   parameters = 76
#>   Full       : LL =  -47528.7781   parameters = 256
#>   -2 x diff  : 1008.1685   df = 180   p = < 1e-16
#>   The restriction is rejected: the full model fits significantly better.
```

[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
takes the restricted model first and the full model second — reversing
the order is an error.

Read the warning printed with `m_both` before its likelihood: only 1 of
its 5 converged starts reached the solution above, against 6 for
`m_free`. With 256 parameters, a peak that few starts reach is one that
twenty starts can miss. Refit with `n_init = 100` or more before
reporting this comparison as a finding.

With N in the thousands, a likelihood-ratio test can detect a departure
from invariance too small to matter, so a rejection on its own does not
settle the question. Kankaraš, Moors and Vermunt (2011) recommend BIC
when the sample is large. Here the test rejects invariance decisively;
AIC prefers `m_both` and BIC prefers `m_free`. BIC’s preference is weak
evidence, though. Finch (2015) found that information criteria have very
little power to detect noninvariance in designs like this one, and that
unequal group sizes, as here, lower that power further and make a later
prevalence comparison more likely to find a difference that is not
there.

Collins and Lanza’s rule is not to test prevalence once invariance has
been rejected. This vignette carries `m_free` forward anyway, on the
view that the rejection reflects the sample size, so read Step 2 with
that caution. In a real analysis, look at *which* items differ by grade,
with a better-replicated fit, before settling on the invariant model.

## The five classes

``` r

measurement_summary(m_free)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator             | Overall | Class 1 | Class 2 | Class 3 | Class 4 | Class 5
#> --------------------------------------------------------------------------------- 
#> smoked_before_13      |   0.154 |   0.037 |   0.125 |   0.629 |   0.639 |   0.257
#> smoked_daily_30d      |   0.120 |   0.018 |   0.283 |   0.246 |   0.653 |   0.170
#> drove_drinking        |   0.105 |   0.005 |   0.442 |   0.107 |   0.452 |   0.131
#> first_drink_before_13 |   0.255 |   0.134 |   0.175 |   0.771 |   0.683 |   0.430
#> binge_drink_30d       |   0.247 |   0.078 |   0.745 |   0.437 |   0.788 |   0.213
#> marijuana_before_13   |   0.089 |   0.005 |   0.026 |   0.378 |   0.549 |   0.263
#> cocaine_ever          |   0.083 |   0.004 |   0.182 |   0.069 |   0.838 |   0.030
#> glue_ever             |   0.116 |   0.053 |   0.151 |   0.256 |   0.564 |   0.037
#> meth_ever             |   0.058 |   0.004 |   0.087 |   0.030 |   0.692 |   0.008
#> ecstasy_ever          |   0.061 |   0.004 |   0.100 |   0.048 |   0.624 |   0.067
#> sex_before_13         |   0.074 |   0.016 |   0.001 |   0.141 |   0.288 |   0.701
#> sex_4plus_partners    |   0.170 |   0.060 |   0.312 |   0.123 |   0.558 |   0.928
#> 
#> Missing data: 7186 of 166080 cells (4.3%) across 12 items, handled via FIML (MAR assumption).
#> 
#> At the boundary: sex_before_13 in class 2. These probabilities have run to 0 or 1, so the class is defined partly by an item every case in it gives the same answer to, and their standard errors are not interpretable. There are two ways on: read it substantively, since an item every member of a class answers identically is often the finding rather than a fault; or, if that parameter needs a standard error, refit with a stronger prior than the default of 1 - `bayes_constants = list(categorical = 2)` - which holds the estimate off the edge at the cost of shrinking it slightly toward the item's marginal.
#> =========================================================
```

This fit is unweighted and grouped, and its classes do not read the same
way
[`vignette("survey_lca")`](https://pdvalencia.github.io/mixtureEM/articles/survey_lca.md)’s
do — which is precisely the point of comparing them. That fit had one
class high on essentially every item; this one splits that pattern in
two: class 4 is where the hard-drug items (`cocaine_ever`, `glue_ever`,
`meth_ever`, `ecstasy_ever`) and the smoking items peak, while class 5
is instead the class where the two sexual-risk items (`sex_before_13`,
`sex_4plus_partners`) are far higher than in any other class, at
moderate levels of everything else. There is no single “high risk across
everything” class in this solution. In size order, the five classes are
**Low Risk, Binge Drinkers, Early Experimenters, High Risk,** and
**Sexual Risk-Takers**:

``` r

class_labels <- c("Low Risk", "Binge Drinkers", "Early Experimenters",
                  "High Risk", "Sexual Risk-Takers")
plot(m_free, class_labels = class_labels,
     main = "Health-risk behavior classes by grade\n(YRBS 2005, unweighted)")
```

![Probability of each health-risk behavior in the five classes, pooled
across grades.](multiple_group_lca-plot-1.png)

Probability of each health-risk behavior in the five classes, pooled
across grades.

Class 2 (Binge Drinkers) stands out on `drove_drinking` and
`binge_drink_30d` specifically; class 3 (Early Experimenters) stands out
on the two early-onset items, `smoked_before_13` and
`first_drink_before_13`, more than on the items that come later in
adolescence. High Risk and Sexual Risk-Takers replace the single “High
risk” class from the weighted fit because the hard-drug cluster and the
sexual-risk cluster no longer travel together in one class here.

## Step 2: are the classes more common in some grades than others?

Fitting the same model with `group_effects = "none"` forces every grade
to share the same class sizes as well, which is the null hypothesis that
prevalence does not differ by grade at all — Clogg and Goodman’s
homogeneous model:

``` r

set.seed(1)
m_none <- fit_mixture(items, n_classes = 5, measurement = "binary",
                      group = grade, group_effects = "none",
                      n_init = 5, max_iter = 2000, n_steps = 1)
lr_test(m_none, m_free)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =  -48345.2587   parameters = 64
#>   Full       : LL =  -48032.8623   parameters = 76
#>   -2 x diff  : 624.7928   df = 12   p = < 1e-16
#>   The restriction is rejected: the full model fits significantly better.
```

With four grades and five classes there are (4 - 1) x (5 - 1) = 12 free
prevalence contrasts between the two models, and the printed `df` above
confirms it. The restriction is rejected: class prevalence does differ
by grade. This reproduces the “all five latent classes” comparison from
Collins and Lanza’s prevalence-differences table.

## Step 3: which class’s prevalence differs by grade?

The omnibus test says prevalence differs by grade somewhere among the
five classes. Collins and Lanza go further and ask the question
separately for each class: hold Low Risk’s share fixed across grades
while the other four float and renormalise, refit, and see how much
likelihood that costs. Repeated five times, this reproduces their Table
5.24. `group_prevalence_equal` fits exactly this restriction — pass it
the index of the class to freeze and it holds that column of the
per-grade class probabilities to one shared value while the rest adjust
freely.

Two things about this test before reading the table.

**It is a likelihood-ratio test.** A Wald test on the grade coefficients
of the class-size regression asks a different question: whether one
class’s odds *against the reference class* change with grade, not
whether the class’s share is the same in every grade.
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
against the unrestricted fit asks the second question directly.

**Each restricted fit starts from `m_free` and runs no random starts**
(`start_from = m_free`). “Class *k*” means the class numbered *k* in
`m_free`. A fresh search could freeze a different class under that
number, and it would report the same likelihood whichever *k* you asked
for. Starting from `m_free` keeps class *k* the class it was.

``` r

per_class <- lapply(1:5, function(k)
  lr_test(fit_mixture(items, n_classes = 5, measurement = "binary",
                      group = grade, group_effects = "prevalence",
                      group_prevalence_equal = k, start_from = m_free,
                      n_steps = 1, max_iter = 2000),
          m_free))
data.frame(class = class_labels,
           dG2 = vapply(per_class, function(t) t$statistic, numeric(1)),
           df = vapply(per_class, function(t) t$df, numeric(1)),
           p_value = vapply(per_class, function(t) t$p_value, numeric(1)))
#>                 class         dG2 df       p_value
#> 1            Low Risk  61.2475764  3  3.181757e-13
#> 2      Binge Drinkers 468.0496546  3 4.002394e-101
#> 3 Early Experimenters 176.4257982  3  5.215390e-38
#> 4           High Risk   0.4158324  3  9.369528e-01
#> 5  Sexual Risk-Takers   5.6715481  3  1.287307e-01
```

Each row matches Collins and Lanza’s Table 5.24 to about one decimal
(61.3, 468.5, 176.6, 0.4 and 5.7, in the same class order as above), and
the pattern makes substantive sense against the item plot above: Binge
Drinkers, the class whose share changes most across grades in that plot,
is the most expensive to force flat by a wide margin, while High Risk
barely moves across grades and costs almost nothing to freeze. The
all-classes restriction from the previous section (dG2 = 624.8, df = 12,
against the book’s 625.5) is the sum of a similar idea applied to every
class’s share at once, not to each one separately.

## A second example: items with more than two answers

The same ladder works when the items have more than two categories, and
a small table shows every rung clearly. McCutcheon (1987) asked whether
Americans who oppose abortion do so out of a conservative sexual
morality, out of “pro-life” values, or both, and whether the answer
changed between the 1978 and 1983 General Social Surveys.
`abortion_attitudes` rebuilds his table from the survey files:
`abortion` has three categories (not even after rape, after rape only,
for any reason), `euthanasia` two (yes, no) and `premarital` four
(always wrong, almost always wrong, wrong only sometimes, not wrong at
all). The summaries below print them as categories 1, 2, … in that
order.

``` r

data(abortion_attitudes)
att  <- abortion_attitudes[c("abortion", "euthanasia", "premarital")]
year <- abortion_attitudes$year
table(year)
#> year
#> 1978 1983 
#> 1373 1389
```

The fits below switch the priors off (`bayes_constants`), so that their
$`L^2`$ values can be compared with the ones McCutcheon printed. Start
with classes that are free to differ between the years in every respect,
Clogg and Goodman’s heterogeneous model, with two and then three
classes:

``` r

no_prior <- list(categorical = 0, latent = 0)
het <- lapply(2:3, function(k)
  fit_mixture(att, n_classes = k, measurement = "categorical",
              group = year, group_effects = "both", n_steps = 1,
              bayes_constants = no_prior, n_init = 50, random_state = 1))
absolute_fit(het[[1]])
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Multiple-group fit: 2 groups of 24 cells, one table per group,
#> summed (per group in `$by_group`).
#> Table: 48 cells, 48 observed response patterns
#> Free parameters: 26   df: 20
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             83.1651     0.0000
#> X-squared             80.4072     0.0000
#> Cressie-Read          81.0574     0.0000
#> Dissimilarity          0.0710           
#> =========================================================
absolute_fit(het[[2]])
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Multiple-group fit: 2 groups of 24 cells, one table per group,
#> summed (per group in `$by_group`).
#> Table: 48 cells, 48 observed response patterns
#> Free parameters: 40   df: 6
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             15.9120     0.0142
#> X-squared             15.4172     0.0172
#> Cressie-Read          15.5268     0.0165
#> Dissimilarity          0.0228           
#> =========================================================
```

[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
compares each year’s observed table with the one the model implies for
that year, so a two-group model has two tables of 24 cells. Two classes
per year leave a large misfit, $`L^2`$ = 83.17 on 20 df, which is
McCutcheon’s figure. Three classes fit: $`L^2`$ = 15.91 on 6 df.
McCutcheon printed 15.96 on 9 df. The 0.05 difference in $`L^2`$ is
small, and it is not a missed peak: most starts reach the solution
above. The df gap is a convention. Three of the three-class model’s
probabilities are estimated at exactly zero, and the convention of the
time added one degree of freedom back for each.
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
counts the parameters the model has, so it reports 6.

The next question is McCutcheon’s: are the three classes the same kinds
of people in both years, at least as far as abortion goes?
`group_invariant_items` holds the abortion item’s probabilities equal
across the years and leaves everything else free:

``` r

abortion_same <- fit_mixture(att, n_classes = 3, measurement = "categorical",
                             group = year, group_effects = "both",
                             group_invariant_items = "abortion", n_steps = 1,
                             bayes_constants = no_prior, n_init = 50,
                             random_state = 1)
lr_test(abortion_same, het[[2]])
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -7784.3677   parameters = 34
#>   Full       : LL =   -7782.3760   parameters = 40
#>   -2 x diff  : 3.9833   df = 6   p = 0.6789
#>   The restriction is not rejected; prefer the more parsimonious model.
```

The restriction costs almost nothing ($`L^2`$ rises from 15.91 to 19.90
on 6 more df; McCutcheon has 19.91). The three classes mean the same
thing about abortion in 1978 and in 1983:

``` r

measurement_summary(abortion_same)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> Categorical Probabilities: group 1978
#> Indicator            | Class 1 | Class 2 | Class 3
#> -------------------------------------------------- 
#> abortion (Cat 1)     |   0.044 |   0.038 |   0.588
#> abortion (Cat 2)     |   0.376 |   0.688 |   0.412
#> abortion (Cat 3)     |   0.580 |   0.274 |   0.000
#> euthanasia (Cat 1)   |   0.826 |   0.611 |   0.205
#> euthanasia (Cat 2)   |   0.174 |   0.389 |   0.795
#> premarital (Cat 1)   |   0.000 |   0.428 |   0.619
#> premarital (Cat 2)   |   0.021 |   0.222 |   0.121
#> premarital (Cat 3)   |   0.174 |   0.324 |   0.084
#> premarital (Cat 4)   |   0.804 |   0.026 |   0.176
#> 
#> Categorical Probabilities: group 1983
#> Indicator            | Class 1 | Class 2 | Class 3
#> -------------------------------------------------- 
#> abortion (Cat 1)     |   0.044 |   0.038 |   0.588
#> abortion (Cat 2)     |   0.376 |   0.688 |   0.412
#> abortion (Cat 3)     |   0.580 |   0.274 |   0.000
#> euthanasia (Cat 1)   |   0.853 |   0.700 |   0.290
#> euthanasia (Cat 2)   |   0.147 |   0.300 |   0.710
#> premarital (Cat 1)   |   0.000 |   0.391 |   0.612
#> premarital (Cat 2)   |   0.026 |   0.208 |   0.072
#> premarital (Cat 3)   |   0.302 |   0.229 |   0.150
#> premarital (Cat 4)   |   0.672 |   0.172 |   0.167
#> 
#> The Overall column, holding the observed marginal for each item, is omitted above: this fit either does not store its raw indicators - in which case refitting with the current version enables it - or holds item parameters that cannot be matched to them by name, as a multiple-group measurement model does.
#> 
#> At the boundary: abortion in class 3 (G1); premarital in class 1 (G1); abortion in class 3 (G2); premarital in class 1 (G2). These probabilities have run to 0 or 1, so the class is defined partly by an item every case in it gives the same answer to, and their standard errors are not interpretable. There are two ways on: read it substantively, since an item every member of a class answers identically is often the finding rather than a fault; or, if that parameter needs a standard error, refit with a stronger prior than the default of 1 - `bayes_constants = list(categorical = 2)` - which holds the estimate off the edge at the cost of shrinking it slightly toward the item's marginal.
#> =========================================================
attr(class_sizes(abortion_same), "by_group")
#>   group class proportion n_expected n_modal
#> 1  1978     1  0.4257904   584.6102     591
#> 2  1983     1  0.4649199   645.7738     794
#> 3  1978     2  0.3397971   466.5414     462
#> 4  1983     2  0.2992262   415.6252     298
#> 5  1978     3  0.2344126   321.8484     320
#> 6  1983     3  0.2358539   327.6011     297
```

The classes are McCutcheon’s three. The largest is pro-choice: almost
nobody in it opposes abortion after rape, most approve it for any
reason, and most say premarital sex is not wrong at all. The smallest
opposes abortion for any reason and most of its members oppose it even
after rape. It also says premarital sex is always wrong and is the least
willing to allow euthanasia. In between is a class that accepts abortion
after rape but not for any reason. This is McCutcheon’s point: neither a
simple pro-life versus pro-choice split nor sexual morality alone
describes the public. The summary also flags probabilities at the
boundary. Those are findings here, not faults: no one in the pro-choice
class says premarital sex is always wrong.

McCutcheon went on to hold more of the items, and one class’s size,
equal across the years. The test is the same
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
against the model one rung up.

## References

Clogg, C. C., & Goodman, L. A. (1985). Simultaneous latent structure
analysis in several groups. *Sociological Methodology*, *15*, 81-110.

Collins, L. M., & Lanza, S. T. (2010). *Latent class and latent
transition analysis: With applications in the social, behavioral, and
health sciences*. Wiley.

Finch, W. H. (2015). A comparison of methods for assessing measurement
invariance in multiple group latent class analysis. *Frontiers in
Psychology*, *6*, 1400.

Kankaraš, M., Moors, G., & Vermunt, J. K. (2011). Testing for
measurement invariance with latent class analysis. In E. Davidov, P.
Schmidt, & J. Billiet (Eds.), *Cross-cultural analysis: Methods and
applications* (pp. 359-384). Routledge.

McCutcheon, A. L. (1987). Sexual morality, pro-life values, and
attitudes toward abortion: A simultaneous latent structure analysis for
1978-1983. *Sociological Methods & Research*, *16*(2), 256-275.
