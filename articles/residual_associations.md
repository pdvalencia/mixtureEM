# When Two Items Agree Too Much: Residual Associations

``` r

library(mixtureEM)
```

A latent class model explains why answers go together by one thing only:
people in different classes answer differently. Inside a class the items
are supposed to be unrelated. That assumption is called *local
independence*, and it is the part of the model most often wrong in real
data. The usual culprit is two items that share something the classes do
not: the same question asked twice, two items with the same wording, a
respondent who remembers last time’s answer. When that happens the model
either fits badly or invents an extra class to soak up the pair.

The remedy is to keep the classes as they are and let that one pair be
related inside the classes as well: a *residual association* (Hagenaars,
1988), sometimes called a direct effect between indicators. This
vignette walks through the whole cycle on a classic panel: a model that
fails, the diagnostic that says why, the pair that is freed, and the
test that picks between two ways of freeing it. A second panel then does
the same for a pair whose two items measure two different latent
variables, where the link can also be given a direction.

How to fit a latent class model and choose its number of classes is in
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md);
here the number of classes is fixed at two throughout.

## The data

`leading_crowd` is Coleman’s (1964) panel of 3,398 high-school boys,
asked the same two questions in October 1957 and again in May 1958: are
you a member of the leading crowd at school, and do you agree that to be
part of it a fellow sometimes has to go against his principles?

``` r

data(leading_crowd)
head(leading_crowd, 3)
#>   member_1957 principles_1957 member_1958 principles_1958
#> 1           1               0           1               0
#> 2           1               0           1               0
#> 3           1               0           1               0
```

Hagenaars (1988) fits one latent variable with two classes to the four
answers, reading it as a single disposition towards the leading crowd.
Every fit below switches the priors off (`bayes_constants`) so that each
number is the plain maximum likelihood one and can be checked against
the published tables, and uses 20 random starts.

``` r

plain <- list(categorical = 0, latent = 0)
```

## One class variable fails

``` r

one <- fit_mixture(leading_crowd, n_classes = 2, measurement = "binary",
                   bayes_constants = plain, n_init = 20, random_state = 1,
                   n_cores = 1, verbose = FALSE)
absolute_fit(one)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 9   df: 6
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared            249.5016     0.0000
#> X-squared            251.1710     0.0000
#> Cressie-Read         250.1076     0.0000
#> Dissimilarity          0.1281           
#> =========================================================
```

With four yes/no items there are 16 possible answer patterns, and
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
compares how many people gave each pattern with how many the model
expects. The likelihood-ratio statistic $`L^2`$ = 249.50 on 6 degrees of
freedom is far beyond chance: the model does not reproduce the table
(Hagenaars, 1988, Table 1).

## Which pair is the problem?

A bad overall fit says *that* the model is wrong, not *where*. The
bivariate residuals do the second job: for each pair of items they
compare the two-way table the data show with the one the model implies,
as a Pearson $`\chi^2`$ divided by its degrees of freedom (Oberski, van
Kollenburg & Vermunt, 2013).

``` r

bivariate_residuals(one)
#> =========================================================
#>                BIVARIATE RESIDUALS                       
#> =========================================================
#> Pearson chi-square per item pair, divided by its df.
#> Ranks which pairs strain the model. NOT a calibrated
#> test: referred to chi-square this statistic almost
#> never rejects, so a low value is not evidence of fit.
#> Use n_reps for bootstrap p-values.
#> 
#>                     member_1957 principles_1957     member_1958
#> principles_1957          1.0064
#> member_1958              0.0468          0.3064
#> principles_1958          0.9424        228.6807          0.3490
#> 
#> Largest: principles_1958 x principles_1957 = 228.6807
#> Total BVR: 231.3316
#> To model the largest, refit with
#>   residual_associations = c("principles_1957", "principles_1958")
#> =========================================================
```

One number stands out by two orders of magnitude: the two answers to the
principles question, a year apart (228.68; the next is 1.01). Asked the
same question twice, the boys agree with themselves far more than their
class alone explains. That is exactly the situation a residual
association is for, and the printout already names the argument that
frees it.

The bivariate residual ranks pairs; it is not a calibrated test, and a
low value is not proof that a pair is fine
([`?bivariate_residuals`](https://pdvalencia.github.io/mixtureEM/reference/bivariate_residuals.md)).
Its job is to point; the refit below is what decides.

## Freeing the pair

`residual_associations` names the pair. Inside each class the two
principles answers then get their own log odds ratio, on top of what the
class already explains. The association can be allowed to differ between
the classes (`associations_equal = FALSE`) or held equal in both.

``` r

bd <- c("principles_1957", "principles_1958")
by_class <- fit_mixture(leading_crowd, n_classes = 2, measurement = "binary",
                        residual_associations = bd,
                        associations_equal = FALSE,
                        bayes_constants = plain, n_init = 20, random_state = 1,
                        n_cores = 1, verbose = FALSE)
equal    <- fit_mixture(leading_crowd, n_classes = 2, measurement = "binary",
                        residual_associations = bd,
                        bayes_constants = plain, n_init = 20, random_state = 1,
                        n_cores = 1, verbose = FALSE)
absolute_fit(by_class)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 11   df: 4
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              1.2699     0.8665
#> X-squared              1.2810     0.8646
#> Cressie-Read           1.2772     0.8652
#> Dissimilarity          0.0056           
#> =========================================================
absolute_fit(equal)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 10   df: 5
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              1.4259     0.9215
#> X-squared              1.4323     0.9208
#> Cressie-Read           1.4301     0.9210
#> Dissimilarity          0.0069           
#> =========================================================
```

Both fit: $`L^2`$ = 1.27 on 4 df with an association per class, and 1.43
on 5 df with one shared association (Hagenaars, 1988, Table 3 and
p. 393). The two extra parameters took the misfit from 249.50 to almost
nothing.

Which of the two? They are nested (the equal model is the by-class model
with one constraint), so a likelihood-ratio test compares them directly:

``` r

lr_test(equal, by_class)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =   -8494.7523   parameters = 10
#>   Full       : LL =   -8494.6743   parameters = 11
#>   -2 x diff  : 0.1560   df = 1   p = 0.6928
#>   The restriction is not rejected; prefer the more parsimonious model.
```

The difference is 0.16 on 1 df: the data have no use for a second
association, so the simpler model stands.

``` r

equal
#> =========================================================
#>                   LATENT MIXTURE MODEL                   
#> =========================================================
#> Classes Estimated  : 2
#> Estimation Method  : 1-step
#> Converged          : TRUE (in 172 iterations)
#> Observations       : 3398 (complete)
#> ---------------------------------------------------------
#>   Log-Likelihood : -8494.75
#>   Parameters     : 10
#>   AIC            : 17009.50
#>   BIC            : 17070.81
#>   SABIC          : 17039.04
#>   Rel. Entropy   : 0.7123
#>   Best solution  : found by 20 of 20 starts
#> ---------------------------------------------------------
#> Class Weights (Sizes):
#>   Class 1: 59.92%
#>   Class 2: 40.08%
#> 
#> Residual associations (log odds ratio, equal across classes):
#>   principles_1957 with principles_1958    1.143  (OR 3.14)
#> =========================================================
#> Type summary(model) for structural parameters or measurement_summary(model) for item parameters.
```

Within a class, a boy who agreed in October has odds of agreeing in May
about three times ($`e^{1.14}`$) those of a boy in the same class who
disagreed. The class sizes barely moved (60% and 40% before and after),
because the pair was a local problem: freeing it repaired the fit
without redrawing the classes.

``` r

bivariate_residuals(equal)
#> =========================================================
#>                BIVARIATE RESIDUALS                       
#> =========================================================
#> Pearson chi-square per item pair, divided by its df.
#> Ranks which pairs strain the model. NOT a calibrated
#> test: referred to chi-square this statistic almost
#> never rejects, so a low value is not evidence of fit.
#> Use n_reps for bootstrap p-values.
#> 
#>                     member_1957 principles_1957     member_1958
#> principles_1957          0.0003
#> member_1958              0.0000          0.0009
#> principles_1958          0.0032          0.0000          0.0000
#> 
#> Largest: principles_1958 x member_1957 = 0.0032
#> Total BVR: 0.0043
#> Modelled pairs: principles_1957-principles_1958
#> =========================================================
```

Every remaining pair now sits near zero; the modelled pair is listed at
the foot and left out of the ranking.

## Reading the result

Two cautions apply whenever an association is freed this way.

- **Free what the design explains, not whatever is largest.** Here the
  pair is the same question asked twice, which is a reason the answers
  should share more than the class. A pair with no such reason is better
  read as a sign that the model is missing something else, such as a
  class or a second latent variable.
- **One freed pair at a time.** Freeing a pair changes every other
  pair’s residual, so refit and look again before freeing a second.

## Two latent variables: a pair across them

The same repair works when the model has two latent class variables. In
`house_building` (Hagenaars, 1988), 1,185 Dutch respondents were asked
twice, a month apart, whether house building was an important problem:
once as an open question (A in November, C in December) and once as a
task dividing seven coins between problems (B and D). Hagenaars reads
two latent variables, Y behind the open question and Z behind the coin
task, associated with each other.
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
fits that model
([`vignette("joint_classes")`](https://pdvalencia.github.io/mixtureEM/articles/joint_classes.md)
covers it in full).

``` r

data(house_building)
open  <- house_building[c("open_nov70", "open_dec70")]
coins <- house_building[c("coins_nov70", "coins_dec70")]
joint <- function(...)
  fit_joint_classes(open, coins, smoothing = 0,
                    bayes_constants = list(categorical = 0), n_init = 20,
                    random_state = 1, n_cores = 1, ...)
no_link <- joint()
absolute_fit(no_link)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 11   df: 4
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             45.3722     0.0000
#> X-squared             49.0024     0.0000
#> Cressie-Read          47.5719     0.0000
#> Dissimilarity          0.0653           
#> =========================================================
```

$`L^2`$ = 45.37 on 4 df: the two latent variables do not account for the
table (Hagenaars, 1988, p. 398). The suspect is plain from the design: A
and B are answered in the same interview, so whatever a respondent had
in mind that day pushes both, beyond what Y and Z explain. That is a
pair *across* the two latent variables, and `residual_associations`
takes it the same way.

``` r

symmetric <- joint(residual_associations = "open_nov70 with coins_nov70")
directed  <- joint(residual_associations = "open_nov70 -> coins_nov70")
absolute_fit(symmetric)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 12   df: 3
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              1.9310     0.5868
#> X-squared              1.9521     0.5824
#> Cressie-Read           1.9447     0.5840
#> Dissimilarity          0.0136           
#> =========================================================
absolute_fit(directed)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 12   df: 3
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              1.6717     0.6433
#> X-squared              1.7128     0.6341
#> Cressie-Read           1.6985     0.6373
#> Dissimilarity          0.0112           
#> =========================================================
```

Either link repairs the fit, with one extra parameter: 1.93 and 1.67 on
3 df (Hagenaars prints 1.94 and 1.67). They are two different models of
the same link:

- **`"a with b"`** is symmetric: one log odds ratio between the two
  answers, with neither one first.
- **`"a -> b"`** is directed: the open question is answered as Y alone
  says, and the answer to the coin task leans on it. The odds ratio is
  the same kind of number, but how often A is answered yes now depends
  on Y only.

The difference matters for reading the classes. Under the symmetric
link, how likely a respondent is to name house building in the open
question depends on the coin-task variable Z too (in the first Y class,
0.68 in one Z class and 0.61 in the other), because the link ties the
pair together in both directions; under the directed link it does not,
so the open-question class keeps a clean description. That is why
Hagenaars adopts the directed form. The two models have the same number
of parameters and are not nested, so the likelihood (or BIC) chooses
between them, and here the directed one is a little closer to the data.

``` r

directed
#> 
#> =========================================================
#>   TWO LATENT CLASS VARIABLES WITH RESIDUAL ASSOCIATIONS
#> =========================================================
#> Classes            : 2 (x) and 2 (y)
#> Items              : 2 (x) and 2 (y), binary
#> Observations       : 1185
#> Converged          : TRUE
#> ---------------------------------------------------------
#>   Log-likelihood : -2905.3799
#>   Parameters     : 12
#>   AIC / BIC      : 5834.76 / 5895.69
#>   Best LL found  : 5 of 5 finished starts
#> ---------------------------------------------------------
#> Joint class probabilities P(x, y):
#>        Y#1    Y#2
#> X#1 0.4129 0.1361
#> X#2 0.0733 0.3778
#> 
#> Residual associations (log odds ratio, same in every pair of classes):
#>   open_nov70 -> coins_nov70    1.027  (s.e. 0.145, OR 2.79)
#> =========================================================
#> Type summary(model) for P(y | x) and the item probabilities.
```

Within one latent variable the direction makes no difference (both forms
are the same model), so
[`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md)
takes a direction only for a pair across the two.

## References

Coleman, J. S. (1964). *Introduction to Mathematical Sociology*. Free
Press.

Hagenaars, J. A. (1988). Latent structure models with direct effects
between indicators: Local dependence models. *Sociological Methods &
Research*, *16*(3), 379-405.
<https://doi.org/10.1177/0049124188016003002>

Oberski, D. L., van Kollenburg, G. H., & Vermunt, J. K. (2013). A Monte
Carlo evaluation of three methods to detect local dependence in binary
data latent class models. *Advances in Data Analysis and
Classification*, *7*(3), 267-279.
<https://doi.org/10.1007/s11634-013-0146-2>
