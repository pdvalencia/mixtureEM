# Writing a Hypothesis Into the Model: Fixed and Equal Parameters

``` r

library(mixtureEM)
```

An ordinary latent class analysis is exploratory. You say how many
classes there are, and the data decide what each class looks like.
Often, though, you already have an idea about the classes. “Some people
will say yes to everything.” “These two questions measure the same
thing.” “Some people are just answering at random.” Each of those ideas
is a statement about the model’s parameters, and you can write it into
the model and test it. That is a *confirmatory* (or *restricted*) latent
class model (Goodman, 1974, 1975; McCutcheon, 2002).

In
[`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
the ideas go into one argument, `constraints`: a small table with one
row per parameter you want to restrict. Each row does one of two things.

- **Fix** a parameter at a number you choose: the row has a `value`. A
  class whose answer to item `A` is always “yes” has that probability
  fixed at 1.
- **Tie** parameters together so they are estimated as one: the rows
  share a `label`. Two items that work the same way in class 1 get the
  same label for class 1.

A fixed parameter is not estimated, and a tie counts as one parameter,
so every restriction adds degrees of freedom. That is why a restricted
model can have *more* classes than the free model and still be simpler.

This vignette writes five classic hypotheses, each on a published table,
and each fit gives the number its source reports. Here the hypothesis
sets the number of classes; choosing it from the data is
[`vignette("class_enumeration")`](https://pdvalencia.github.io/mixtureEM/articles/class_enumeration.md).
Every fit switches the priors off (`bayes_constants`), which gives plain
maximum likelihood estimates, the kind the published tables report.

## The data: four dilemmas of loyalty

In 1950 Stouffer and Toby asked students what they would do in four
situations where loyalty to a friend clashes with a general rule:
testify that a friend driving too fast was not speeding (`A`), go easy
on a friend’s bad play as a critic (`B`), shade an insurance medical
exam in a friend’s favour (`C`), and pass on secret company information
to save a friend (`D`). An answer is *particularistic* (side with the
friend, coded 1) or *universalistic* (follow the rule, coded 0). We use
the 216 students who answered with themselves facing the dilemma.

``` r

data(stouffer_toby)
ego <- stouffer_toby[stouffer_toby$version == "ego", c("A", "B", "C", "D")]
colMeans(ego)
#>         A         B         C         D 
#> 0.2083333 0.5000000 0.4861111 0.6898148
```

The items are ordered: hardly anyone sides with the friend in situation
`A`, most do in `D`. First, the ordinary model with two classes and
nothing restricted.

``` r

plain <- list(categorical = 0, latent = 0)
free2 <- fit_mixture(ego, n_classes = 2, measurement = "binary",
                     bayes_constants = plain, n_init = 20, random_state = 1,
                     n_cores = 1, verbose = FALSE)
absolute_fit(free2)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 9   df: 6
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              2.7199     0.8431
#> X-squared              2.7198     0.8431
#> Cressie-Read           2.7173     0.8434
#> Dissimilarity          0.0386           
#> =========================================================
```

It fits well: $`L^2`$ = 2.72 on 6 degrees of freedom (Goodman, 2002,
Table 5a). The question is whether a simpler story fits as well.

## Recipe 1: people who always answer the same way

Goodman (1975) suggested a different picture. Some people are *strict*.
They follow the rule in every situation, or side with the friend in
every situation, and never “err”. Everyone else belongs to one mixed
class whose answers vary. Writing this needs three classes. Class 1 has
every probability fixed at 0 (always the rule), class 3 has every
probability fixed at 1 (always the friend), and class 2 is free. Goodman
called the free class the *intrinsically unscalable* class.

``` r

items <- c("A", "B", "C", "D")
ends <- data.frame(parameter = "probability",
                   item  = rep(items, times = 2),
                   class = rep(c(1, 3), each = 4),
                   value = rep(c(0, 1), each = 4))
ends
#>     parameter item class value
#> 1 probability    A     1     0
#> 2 probability    B     1     0
#> 3 probability    C     1     0
#> 4 probability    D     1     0
#> 5 probability    A     3     1
#> 6 probability    B     3     1
#> 7 probability    C     3     1
#> 8 probability    D     3     1
```

`parameter = "probability"` is the probability of a 1. Each row names an
item and a class, and `value` is where that probability is held.

``` r

m3 <- fit_mixture(ego, n_classes = 3, measurement = "binary",
                  constraints = ends, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
measurement_summary(m3)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2 | Class 3
#> ------------------------------------------------------------ 
#> A                    |   0.208 |   0.000 |   0.204 |   1.000
#> B                    |   0.500 |   0.000 |   0.580 |   1.000
#> C                    |   0.486 |   0.000 |   0.563 |   1.000
#> D                    |   0.690 |   0.000 |   0.825 |   1.000
#> 
#> Constrained: 8 parameters fixed (column `constrained`).
#> =========================================================
class_sizes(m3)
#>   class proportion n_expected n_modal
#> 1     1 0.17464934   37.72426      42
#> 2     2 0.77544439  167.49599     154
#> 3     3 0.04990627   10.77975      20
absolute_fit(m3)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 6   df: 9
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              2.2814     0.9862
#> X-squared              2.2820     0.9862
#> Cressie-Read           2.2802     0.9862
#> Dissimilarity          0.0363           
#> =========================================================
```

The fixed cells stay exactly at 0 and 1, and the footer counts them.
About 17% of the students always follow the rule, 5% always side with
the friend, and the remaining 78% are mixed. With only six parameters
(four free probabilities and two class sizes) the model fits *better*
than the two-class model with nine parameters: $`L^2`$ = 2.28 on 9 df
(Goodman, 2002, Table 5b, model M3).

## Recipe 2: two items that work the same way

In the mixed class, situations `B` and `C` have almost the same
probability (0.58 and 0.56). Perhaps they are interchangeable in that
class. Give the two rows one label and they are estimated as a single
number.

``` r

m4_cons <- rbind(
  transform(ends, label = NA),
  data.frame(parameter = "probability", item = c("B", "C"), class = 2,
             value = NA, label = "bc")
)
m4 <- fit_mixture(ego, n_classes = 3, measurement = "binary",
                  constraints = m4_cons, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
absolute_fit(m4)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 5   df: 10
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              2.3911     0.9924
#> X-squared              2.4208     0.9920
#> Cressie-Read           2.4087     0.9921
#> Dissimilarity          0.0377           
#> =========================================================
lr_test(m4, m3)
#> 
#> Likelihood-ratio test for nested models
#> ---------------------------------------------------------
#>   Restricted : LL =    -504.3033   parameters = 5
#>   Full       : LL =    -504.2484   parameters = 6
#>   -2 x diff  : 0.1097   df = 1   p = 0.7405
#>   The restriction is not rejected; prefer the more parsimonious model.
```

When a table mixes fixed rows and tied rows, it needs both a `value` and
a `label` column, with `NA` in whichever one a row does not use. The tie
costs almost nothing in fit ($`L^2`$ = 2.39 on 10 df, Goodman’s M4). The
two models are nested, because M4 is M3 with one extra restriction. So
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
compares them directly: a difference of 0.11 on 1 df, nowhere near
significant.

The same idea across classes is McCutcheon’s (2002) *parallel
indicators*. Two items have the same probability in every class. Here
that means the same `B`-`C` tie in both classes of the free two-class
model, one label per class.

``` r

parallel <- data.frame(parameter = "probability", item = c("B", "C", "B", "C"),
                       class = c(1, 1, 2, 2), label = c("b1", "b1", "b2", "b2"))
h2 <- fit_mixture(ego, n_classes = 2, measurement = "binary",
                  constraints = parallel, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
absolute_fit(h2)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 7   df: 8
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              2.8857     0.9413
#> X-squared              2.8377     0.9441
#> Cressie-Read           2.8499     0.9434
#> Dissimilarity          0.0400           
#> =========================================================
```

$`L^2`$ = 2.89 and $`X^2`$ = 2.84 on 8 df (McCutcheon, 2002, Table 5,
H2).

## Recipe 3: two items that mirror each other

Goodman’s most parsimonious model, M5, adds one more idea. In the mixed
class, the chance of siding with the friend in situation `A` equals the
chance of *following the rule* in situation `D`. Written out, that is
P(A = 1) = 1 - P(D = 1): a mirror image, not an equality. The table only
ties probabilities that are equal, but there is a simple way around it.
Flip `D`, so that 1 means “follows the rule”, and the mirror becomes an
ordinary tie. The fixed classes flip with it, so the always-rule class
now has `D` fixed at 1.

``` r

ego_flip <- transform(ego, D = 1L - D)
m5_cons <- data.frame(
  parameter = "probability",
  item  = c(items, items, "B", "C", "A", "D"),
  class = c(rep(1, 4), rep(3, 4), 2, 2, 2, 2),
  value = c(0, 0, 0, 1,  1, 1, 1, 0,  NA, NA, NA, NA),
  label = c(rep(NA, 8), "bc", "bc", "ad", "ad")
)
m5 <- fit_mixture(ego_flip, n_classes = 3, measurement = "binary",
                  constraints = m5_cons, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
measurement_summary(m5)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2 | Class 3
#> ------------------------------------------------------------ 
#> A                    |   0.208 |   0.000 |   0.189 |   1.000
#> B                    |   0.500 |   0.000 |   0.567 |   1.000
#> C                    |   0.486 |   0.000 |   0.567 |   1.000
#> D                    |   0.310 |   1.000 |   0.189 |   0.000
#> 
#> Constrained: 8 parameters fixed; 4 held equal in 2 ties (column `constrained`).
#> =========================================================
absolute_fit(m5)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 4   df: 11
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              2.7217     0.9939
#> X-squared              2.8460     0.9926
#> Cressie-Read           2.8005     0.9931
#> Dissimilarity          0.0388           
#> =========================================================
```

Three classes, four parameters (two ties and two class sizes), and
$`L^2`$ = 2.72 on 11 df: as many degrees of freedom as the model in
which the four items are simply unrelated, with a fit as good as the
free two-class model (Goodman, 2002, Table 5b, M5, and Table 8 for the
probabilities).

Flipping works because the mirror sits *inside one class*. A mirror
*across* classes is written directly instead: a row with `mirror = TRUE`
sets its cell to 1 minus the value of its label. McCutcheon’s (2002)
“equal error rates” is one. The chance that a rule-follower sides with
the friend in `D` equals the chance that a friend-sider follows the rule
in `D`: the two classes make the same mistake on `D`, in opposite
directions. Model H3 says that, plus the parallel `B` and `C` from
above.

``` r

h3_cons <- data.frame(
  parameter = "probability",
  item   = c("B", "C", "B", "C", "D", "D"),
  class  = c(1, 1, 2, 2, 1, 2),
  label  = c("bc1", "bc1", "bc2", "bc2", "d", "d"),
  mirror = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)
)
h3 <- fit_mixture(ego, n_classes = 2, measurement = "binary",
                  constraints = h3_cons, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
absolute_fit(h3)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 6   df: 9
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              3.6504     0.9329
#> X-squared              3.6027     0.9356
#> Cressie-Read           3.6132     0.9350
#> Dissimilarity          0.0431           
#> =========================================================
```

$`L^2`$ = 3.65 on 9 df (McCutcheon, 2002, Table 5, H3). In a two-class
model, equal error rates on `D` are the same as placing the two classes
at the two ends of one dimension and fixing `D`’s intercept there at 0
(`located = TRUE`;
[`vignette("types_or_continuum")`](https://pdvalencia.github.io/mixtureEM/articles/types_or_continuum.md)
covers located classes). McCutcheon’s next model, H4, adds one row: the
second class never sides with the friend in `A`.

``` r

h4_cons <- rbind(
  transform(h3_cons, value = NA),
  data.frame(parameter = "probability", item = "A", class = 2,
             label = NA, mirror = FALSE, value = 0)
)
h4 <- fit_mixture(ego, n_classes = 2, measurement = "binary",
                  constraints = h4_cons, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
measurement_summary(h4)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2
#> -------------------------------------------------- 
#> A                    |   0.208 |   0.275 |   0.000
#> B                    |   0.500 |   0.636 |   0.046
#> C                    |   0.486 |   0.636 |   0.046
#> D                    |   0.690 |   0.852 |   0.148
#> 
#> Constrained: 1 parameter fixed; 6 held equal in 3 ties (column `constrained`).
#> =========================================================
absolute_fit(h4)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 5   df: 10
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared              3.6586     0.9614
#> X-squared              3.6055     0.9634
#> Cressie-Read           3.6177     0.9630
#> Dissimilarity          0.0430           
#> =========================================================
```

Five parameters and $`L^2`$ = 3.66 on 10 df, with class 1’s 0.852 on `D`
mirrored by class 2’s 0.148 (McCutcheon, 2002, Tables 5 and 6, H4). A
mirror exists only for binary items, where “the other answer” is a
single category.

## Recipe 4: a class that answers at random

Some respondents do not take a question seriously and answer more or
less at random. Langeheine and van de Pol (2002) wrote that as a class
whose every response probability is fixed at one half (one over the
number of categories for an item with more than two).
`life_satisfaction` gives the example: 5,147 people in the German
Socio-Economic Panel said, five years in a row, whether they were
satisfied with their life.

``` r

data(life_satisfaction)
waves <- paste0("satisfied_", 1:5)
colMeans(life_satisfaction[waves])
#> satisfied_1 satisfied_2 satisfied_3 satisfied_4 satisfied_5 
#>   0.5651836   0.5080629   0.4958228   0.5103944   0.5426462
```

Start with the simplest model for one question asked five times: two
classes, satisfied people and unsatisfied people, each answering the
same way every year. “The same way every year” is five tied
probabilities per class.

``` r

same_each_year <- data.frame(parameter = "probability",
                             item  = rep(waves, times = 2),
                             class = rep(1:2, each = 5),
                             label = rep(c("unsat", "sat"), each = 5))
lc <- fit_mixture(life_satisfaction[waves], n_classes = 2,
                  measurement = "binary", constraints = same_each_year,
                  bayes_constants = plain, n_init = 20, random_state = 1,
                  n_cores = 1, verbose = FALSE)
absolute_fit(lc)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 32 cells, 32 observed response patterns
#> Free parameters: 3   df: 28
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared            414.0631     0.0000
#> X-squared            426.6061     0.0000
#> Cressie-Read         420.4077     0.0000
#> Dissimilarity          0.1160           
#> =========================================================
```

Three parameters, and a very poor fit: $`L^2`$ = 414.1 on 28 df
(Langeheine & van de Pol, 2002, Table 3). Now add a third class with
every probability fixed at 0.5.

``` r

random_class <- data.frame(parameter = "probability", item = waves,
                           class = 3, label = NA, value = 0.5)
rr <- fit_mixture(life_satisfaction[waves], n_classes = 3,
                  measurement = "binary",
                  constraints = rbind(transform(same_each_year, value = NA),
                                      random_class),
                  bayes_constants = plain, n_init = 20, random_state = 1,
                  n_cores = 1, verbose = FALSE)
measurement_summary(rr)
#> =========================================================
#>              MEASUREMENT MODEL PARAMETERS                
#> =========================================================
#> 
#> CATEGORICAL PROBABILITIES
#> Indicator            | Overall | Class 1 | Class 2 | Class 3
#> ------------------------------------------------------------ 
#> satisfied_1          |   0.565 |   0.099 |   0.898 |   0.500
#> satisfied_2          |   0.508 |   0.099 |   0.898 |   0.500
#> satisfied_3          |   0.496 |   0.099 |   0.898 |   0.500
#> satisfied_4          |   0.510 |   0.099 |   0.898 |   0.500
#> satisfied_5          |   0.543 |   0.099 |   0.898 |   0.500
#> 
#> Constrained: 5 parameters fixed; 10 held equal in 2 ties (column `constrained`).
#> =========================================================
class_sizes(rr)
#>   class proportion n_expected n_modal
#> 1     1  0.2700036   1389.709    1654
#> 2     2  0.3340253   1719.228    1966
#> 3     3  0.3959711   2038.063    1527
absolute_fit(rr)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 32 cells, 32 observed response patterns
#> Free parameters: 4   df: 27
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared            227.5095     0.0000
#> X-squared            238.5458     0.0000
#> Cressie-Read         234.0755     0.0000
#> Dissimilarity          0.0679           
#> =========================================================
c(two_classes = lc$metrics$bic, with_random_class = rr$metrics$bic)
#>       two_classes with_random_class 
#>          30960.73          30782.72
```

One extra parameter (the size of the new class) cuts $`L^2`$ from 414 to
228, and BIC falls by 178. Four in ten respondents land in the random
class. The other two classes become sharper: the satisfied class now
says “satisfied” 90% of the time, against 81% in the two-class model.
That is the pattern Langeheine and van de Pol report for their latent
Markov version of the model, where about 41% of respondents answer at
random.

Two cautions. First, do not judge this comparison with
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)’s
chi-square p-value. The two-class model is the three-class model with
the random class’s size at zero, the edge of its range, and there the
difference in $`L^2`$ does not follow a chi-square distribution. Here
the gap is so large that no correction would matter, but use BIC or a
bootstrap when it is close. Second, the model still fits badly ($`L^2`$
= 228 on 27 df), because it assumes nobody’s satisfaction changes from
year to year. Models for change are in
[`vignette("lta")`](https://pdvalencia.github.io/mixtureEM/articles/lta.md),
and
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)
can fix a random-responding status at 0.5 in the same way
([`?fit_lta`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md),
“Cell-by-cell constraints”).

## Recipe 5: the same scale in several groups

Stouffer and Toby asked the same four questions in three versions: about
the student (`ego`), about a hypothetical Mr. Smith (`smith`), and about
the student’s friend (`friend`). Dayton and Macready (2002) asked
whether one scale describes all three. Their classes are response
patterns: somebody of type 0011 sides with the friend in `C` and `D`
only. Answering against one’s pattern is an error, and the model has two
error rates: a 1 where the pattern says 0 (an *intrusion*) and a 0 where
it says 1 (an *omission*). Every class’s cells are written in terms of
those two labels.

With `group`, a row whose `group` is `NA` (or a table without a `group`
column) speaks for every group, so the same two labels tie the error
rates across the three versions as well. `group_effects = "measurement"`
keeps the class sizes equal across versions too, which is their model
M1\*\*:

``` r

pat <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 1), c(0, 0, 1, 1), c(0, 1, 0, 1),
             c(0, 1, 1, 1), c(1, 1, 0, 1), c(1, 1, 1, 1))
cells <- expand.grid(class = 1:7, item = 1:4)
scale_rows <- data.frame(
  parameter = "probability",
  item  = c("A", "B", "C", "D")[cells$item],
  class = cells$class,
  label = ifelse(pat[cbind(cells$class, cells$item)] == 1,
                 "omission", "intrusion")
)
items_all <- stouffer_toby[, c("A", "B", "C", "D")]
m1 <- fit_mixture(items_all, n_classes = 7, measurement = "binary",
                  group = stouffer_toby$version,
                  group_effects = "measurement", constraints = scale_rows,
                  n_steps = 1, bayes_constants = plain, n_init = 20,
                  random_state = 1, n_cores = 1, verbose = FALSE)
absolute_fit(m1)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Multiple-group fit: 3 groups of 16 cells, one table per group,
#> summed (per group in `$by_group`).
#> Table: 48 cells, 47 observed response patterns
#> Free parameters: 8   df: 37
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared             39.0967     0.3758
#> X-squared             37.3152     0.4546
#> Cressie-Read          37.2645     0.4569
#> Dissimilarity          0.0845           
#> =========================================================
```

Eight parameters for three tables of 16 cells: $`L^2`$ = 39.10 on 37 df.
One detail of the table: a cell labelled “omission” is the probability
of a 1 where the pattern says 1, so the number those cells share is 1
minus the omission rate. Three variations are one change each.

- Omissions as likely as intrusions: give the omission rows the label
  `"intrusion"` and `mirror = TRUE` (with pattern 1101 dropped, this is
  their M2\*\*).
- Each version with its own error rates: repeat the rows once per
  version, with `group` set and the labels made version-specific.
- A pattern that cannot occur in one version: add a row such as
  `data.frame(parameter = "prevalence", class = 6, group = "ego", value = 0)`
  and fit with `group_effects = "both"`.

## What a constraint table can say

- `value` fixes a probability (for continuous items, a mean or a
  variance). A fixed parameter has no standard error and is not counted
  in the number of parameters.
- `label` ties parameters, across classes, across items, or both. A tie
  is one parameter with one standard error.
- Classes keep the numbers the table gives them, so class 1 above is
  always the class the table describes as class 1.
- An item with more than two categories names the `category` a fixed
  value belongs to
  ([`?fit_mixture`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md),
  argument `constraints`).
- `mirror = TRUE` on a labelled row of a binary item makes that cell 1
  minus the label’s value.
- With `group`, a `group` column says which group a row is about (`NA`:
  all of them), and a `prevalence` row fixes a class’s size in one
  group.

Restricted models are tested like any other:
[`absolute_fit()`](https://pdvalencia.github.io/mixtureEM/reference/absolute_fit.md)
for how well the model reproduces the table, and
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
for two nested restrictions with no parameter pushed to the edge of its
range.

## References

Goodman, L. A. (1974). Exploratory latent structure analysis using both
identifiable and unidentifiable models. *Biometrika*, *61*(2), 215-231.

Goodman, L. A. (1975). A new model for scaling response patterns: An
application of the quasi-independence concept. *Journal of the American
Statistical Association*, *70*(352), 755-768.

Goodman, L. A. (2002). Latent class analysis: The empirical study of
latent types, latent variables, and latent structures. In J. A.
Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class Analysis*
(pp. 3-55). Cambridge University Press.

Dayton, C. M., & Macready, G. B. (2002). Use of categorical and
continuous covariates in latent class analysis. In J. A. Hagenaars & A.
L. McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 213-233).
Cambridge University Press.

Langeheine, R., & van de Pol, F. (2002). Latent Markov chains. In J. A.
Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class Analysis*
(pp. 304-341). Cambridge University Press.

McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
multiple-group latent class analysis. In J. A. Hagenaars & A. L.
McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 56-88).
Cambridge University Press.

Stouffer, S. A., & Toby, J. (1951). Role conflict and personality.
*American Journal of Sociology*, *56*(5), 395-406.
