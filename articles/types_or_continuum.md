# Types or a Continuum? Located Latent Classes

``` r

library(mixtureEM)
```

A latent class analysis hands you, say, three classes. The temptation is
to give them names, as if they were three kinds of people. Often a
simpler story fits just as well: the classes are low, middle and high on
one underlying dimension, like three marks on a ruler. Both stories can
be true of real data, and they lead to different write-ups. “Three types
of patient” is a typology. “Patients differ in how severe their pain is”
is a scale. This vignette shows how to let the data choose (McCutcheon,
2002; Formann & Kohlmann, 2002; Hagenaars, 2002).

How to fit an ordinary latent class model and pick its number of classes
is in
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md).
Every fit here switches the priors off (`bayes_constants`), which gives
the plain maximum likelihood numbers the source tables report.

## Two models for the same classes

The ordinary (*unrestricted*) model gives every class its own
probability for every item, and nothing ties the classes together. The
*located* model puts the classes at points on one line, at scores -1, 0
and 1 for three classes. Each item then gets just two numbers: an
*intercept* (how common a “yes” is in the middle) and a *slope* (how
fast a “yes” becomes more likely as you move along the line). On the
log-odds scale,

``` math
 \text{log-odds of a "yes" to item } j \text{ in class } k = a_j + b_j\, g_k, 
```

where $`g_k`$ is the class’s score. An item with a large slope separates
the classes well; one with a slope near zero hardly separates them.

The located model is the unrestricted one with restrictions added. So it
has fewer parameters, it can never fit better, and the two can be
compared with a likelihood-ratio test. `fit_mixture(located = TRUE)`
fits it, and
[`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md)
fits it next to an unrestricted model you already have and reads the
comparison for you. With two classes there is nothing to compare: two
points always lie on a line, and the two models are the same model.

## A continuum: back pain

`back_pain` holds five yes/no symptoms reported by 527 people with back
pain in a German survey: high pain intensity, disability in daily
activities, pain lasting more than three months, pain in back-related
regions and pain elsewhere in the body.

``` r

data(back_pain)
colMeans(back_pain)
#>     intensity    disability       chronic  back_regions other_regions 
#>     0.4212524     0.3833017     0.3017078     0.7760911     0.7153700
plain <- list(categorical = 0, latent = 0)
bp2 <- fit_mixture(back_pain, n_classes = 2, measurement = "binary",
                   bayes_constants = plain, n_init = 30, random_state = 1,
                   n_cores = 1, verbose = FALSE)
bp3 <- fit_mixture(back_pain, n_classes = 3, measurement = "binary",
                   bayes_constants = plain, n_init = 30, random_state = 1,
                   n_cores = 1, verbose = FALSE)
absolute_fit(bp2)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 32 cells, 31 observed response patterns
#> Free parameters: 11   df: 20
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             36.4789     0.0135
#> X-squared             32.4174     0.0390
#> Cressie-Read          33.2234     0.0319
#> Dissimilarity          0.0929           
#> =========================================================
absolute_fit(bp3)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 32 cells, 31 observed response patterns
#> Free parameters: 17   df: 14
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             14.7816     0.3932
#> X-squared             13.1384     0.5157
#> Cressie-Read          13.4427     0.4920
#> Dissimilarity          0.0426           
#> =========================================================
```

Two classes miss the table ($`L^2`$ = 36.48 on 20 df), three fit it
($`L^2`$ = 14.78), as in Formann and Kohlmann’s (2002) Table 4. Are
those three classes three kinds of patient, or three grades of severity?

``` r

bp_toc <- types_or_continuum(bp3, class_scores = "estimated", n_init = 30)
bp_toc
#> =========================================================
#>   TYPES OR A CONTINUUM?  (3 classes)
#> =========================================================
#>   Model                           LL  Npar        BIC
#>   unrestricted (types)     -1535.040    17    3176.62
#>   located (continuum)      -1541.119    13    3163.71
#> 
#>   Likelihood-ratio test: 12.16 on 4 df, p = 0.016
#>   Located classes: score -1.00 holds 20%; score -0.21 holds 59%; score  1.00 holds 22%
#> 
#>   Mixed evidence: the test prefers types, BIC prefers the continuum (BIC weighs parsimony more heavily).
#> =========================================================
```

`class_scores = "estimated"` keeps the two outer classes at -1 and 1 but
lets the data place the middle one anywhere between them. Without it the
middle class sits exactly halfway. The located model’s $`L^2`$ is 26.94
on 18 df, Formann and Kohlmann’s “LC/2P-BM”.

How to read the printout:

- **The test** asks whether the restrictions cost more fit than chance
  would. A small p-value says they do, so the profiles differ in ways
  one line cannot carry.
- **BIC** asks the same question but charges more for every extra
  parameter. The lower BIC wins.
- **The verdict** says “types” when both prefer the unrestricted model,
  “a continuum” when both prefer the located one, and “mixed” when they
  disagree.

Here they disagree. The test rejects the located model at the 5% level
(p = .016), while BIC prefers it by 13 points. Two things tip the
balance towards the continuum. First, the unrestricted model has four
probabilities sitting at exactly 0 or 1. Its own measurement table shows
them:

``` r

measurement_summary(bp3)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2 | Class 3
#> ------------------------------------------------------------ 
#> intensity            |   0.421 |   1.000 |   0.000 |   0.164
#> disability           |   0.383 |   0.583 |   0.337 |   0.157
#> chronic              |   0.302 |   0.429 |   0.274 |   0.156
#> back_regions         |   0.776 |   0.912 |   0.805 |   0.539
#> other_regions        |   0.715 |   0.938 |   1.000 |   0.000
#> 
#> At the boundary: intensity in class 1; intensity in class 2; other_regions in class 2; other_regions in class 3. These probabilities have run to 0 or 1, so the class is defined partly by an item every case in it gives the same answer to, and their standard errors are not interpretable. There are two ways on: read it substantively, since an item every member of a class answers identically is often the finding rather than a fault; or, if that parameter needs a standard error, refit with a stronger prior than the default of 1 - `bayes_constants = list(categorical = 2)` - which holds the estimate off the edge at the cost of shrinking it slightly toward the item's marginal.
#> =========================================================
```

A probability pinned at the edge is not estimated in the usual sense,
and the test’s degrees of freedom depend on whether it is counted.
Counted, the comparison has 4 df. Left out, as Formann and Kohlmann do,
the unrestricted model has no more parameters than the located one, and
the chi-square reference no longer applies. A p-value that rests on that
count is weak evidence for types. Second, the located model is the one a
researcher can use. It gives one severity scale with the classes in
order, and the slopes say which symptom marks severity best:

``` r

measurement_summary(bp_toc$located)
#> =========================================================
#>         MEASUREMENT MODEL: LOCATED CLASSES
#> =========================================================
#> Class scores (ends fixed, middle estimated): 1 = -1.000, 2 = -0.211, 3 =  1.000
#> 
#> Intercepts and slopes on the class score
#>   intensity      intercept    -0.115
#>   intensity      slope         2.125
#>   disability     intercept    -0.380
#>   disability     slope         1.488
#>   chronic        intercept    -0.806
#>   chronic        slope         1.012
#>   back_regions   intercept     1.904
#>   back_regions   slope         2.103
#>   other_regions  intercept     2.518
#>   other_regions  slope         4.714
#> 
#> What they imply in each class
#>   Indicator     | Class 1 | Class 2 | Class 3
#>   intensity     |   0.096 |   0.363 |   0.882
#>   disability    |   0.134 |   0.333 |   0.752
#>   chronic       |   0.140 |   0.265 |   0.552
#>   back_regions  |   0.450 |   0.812 |   0.982
#>   other_regions |   0.100 |   0.821 |   0.999
#> =========================================================
```

Pain lasting more than three months has the smallest slope. It separates
the grades of severity least well, which is Formann and Kohlmann’s point
about that clinical criterion.

## Where only a continuum is possible: abortion attitudes

`abortion_1982` asks 1,659 respondents to the 1982 General Social Survey
whether a legal abortion should be possible in four situations. Two
classes do not fit ($`L^2`$ = 182.13 on 6 df, McCutcheon’s Table 8). The
unrestricted three-class model is no way out. With four yes/no items it
has as many parameters as the table can support, and it is not
identified: different sets of estimates fit equally well (Goodman,
1974). The located model is identified, because it spends far fewer
parameters.

``` r

data(abortion_1982)
ab3 <- fit_mixture(abortion_1982, n_classes = 3, measurement = "binary",
                   located = TRUE, bayes_constants = plain, n_init = 30,
                   random_state = 1, n_cores = 1, verbose = FALSE)
absolute_fit(ab3)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 10   df: 5
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              2.7221     0.7427
#> X-squared              2.7263     0.7421
#> Cressie-Read           2.7240     0.7424
#> Dissimilarity          0.0076           
#> =========================================================
```

Three ordered classes fit well: $`L^2`$ = 2.72 on 5 df (McCutcheon’s
model H2).

A located model can be restricted further, with the constraint table
([`vignette("confirmatory_lca")`](https://pdvalencia.github.io/mixtureEM/articles/confirmatory_lca.md)).
Holding three items’ slopes equal says they mark the dimension equally
well, a Rasch-like restriction:

``` r

equal_slopes <- data.frame(parameter = "slope", item = c("single", "poor", "any"),
                           label = "s", value = NA)
ab3_eq <- fit_mixture(abortion_1982, n_classes = 3, measurement = "binary",
                      located = TRUE, constraints = equal_slopes,
                      bayes_constants = plain, n_init = 30, random_state = 1,
                      n_cores = 1, verbose = FALSE)
lr_test(ab3_eq, ab3)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -2676.9756   parameters = 8
#>   Full       : LL =   -2676.0635   parameters = 10
#>   -2 x diff  : 1.8241   df = 2   p = 0.4017
#>   The restriction is not rejected; prefer the more parsimonious model.
```

The two restrictions cost 1.8 in $`L^2`$ on 2 df, so the three items can
be treated as equally good markers. The fourth (`no_more`, a married
woman who wants no more children) keeps its own slope.

## Types: political orientations, with mixed items

The located model is not limited to yes/no items. Items with more
categories get one slope per category, and continuous items get one
slope for their mean, all on the same class scores. `political_action`
has four indices with three levels (low, medium, high) and one yes/no
item, for 1,437 Americans in 1974.

``` r

data(political_action)
pa_items <- list(categorical = c("responsiveness", "repression", "protest",
                                 "participation"),
                 binary = "ideologue")
pa3 <- fit_mixture(political_action, n_classes = 3, measurement = pa_items,
                   bayes_constants = plain, n_init = 30, random_state = 1,
                   n_cores = 1, verbose = FALSE)
types_or_continuum(pa3, n_init = 30)
#> =========================================================
#>   TYPES OR A CONTINUUM?  (3 classes)
#> =========================================================
#>   Model                           LL  Npar        BIC
#>   unrestricted (types)     -6663.846    29   13538.53
#>   located (continuum)      -6719.552    20   13584.51
#> 
#>   Likelihood-ratio test: 111.41 on 9 df, p < .001
#>   Located classes: score -1 holds 39%; score  0 holds 42%; score  1 holds 19%
#> 
#>   Types: the class profiles differ in ways one dimension cannot carry.
#> =========================================================
```

Here the answer is clear, and it is “types”. Putting the three classes
on one line costs over a hundred units of $`L^2`$, and BIC agrees. That
fits what Hagenaars (2002) found with these data. They need *two* latent
dimensions, one for involvement with the political system and one for
tolerance of protest, and no single line can order classes that differ
on both.

## What each answer lets you write

- **A continuum.** The classes are grades of one thing. Report them in
  order, describe the dimension by the items with the largest slopes,
  and treat class membership as a coarse score.
- **Types.** The profiles differ in shape, not only in level. Naming the
  classes as kinds is justified, and so is looking for a second
  dimension.
- **Mixed.** Say so. Look at what drives the disagreement (here,
  estimates stuck at 0 or 1) before choosing a story.

One restriction a located model cannot write is an item that is a
perfect indicator for one class (a probability of exactly 0 or 1). That
needs a fixed probability, and a located model’s constraint table names
only intercepts and slopes.

## References

Formann, A. K., & Kohlmann, T. (2002). Three-parameter linear logistic
latent class analysis. In J. A. Hagenaars & A. L. McCutcheon (Eds.),
*Applied Latent Class Analysis* (pp. 183-212). Cambridge University
Press.

Goodman, L. A. (1974). Exploratory latent structure analysis using both
identifiable and unidentifiable models. *Biometrika*, *61*(2), 215-231.

Hagenaars, J. A. (2002). Directed loglinear modeling with latent
variables: Causal models for categorical data with nonsystematic and
systematic measurement errors. In J. A. Hagenaars & A. L. McCutcheon
(Eds.), *Applied Latent Class Analysis* (pp. 234-286). Cambridge
University Press.

McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
multiple-group latent class analysis. In J. A. Hagenaars & A. L.
McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 56-88).
Cambridge University Press.
