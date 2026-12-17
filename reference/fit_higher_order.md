# Fit a higher-order latent class model (profiles of profiles)

A construct has several dimensions, and each dimension has its own types
(the classes of a latent class analysis of that dimension's items). This
model asks which combinations of types go together: a second layer of
latent classes, the overall **profiles**, sits above the types of every
dimension. Given the profile, the types of the different dimensions are
independent; given its type, each dimension's items are independent. The
model is fitted in one step, so classification error in the types is
carried into the profiles rather than ignored, as it is when each
dimension's modal classes are saved and analysed again.

## Usage

``` r
fit_higher_order(
  blocks,
  n_types = 2,
  n_profiles = 2,
  measurement = c("binary", "ordinal"),
  equal_measurement = FALSE,
  n_steps = 1,
  smoothing = 1,
  bayes_constants = NULL,
  n_init = 20,
  random_state = NULL,
  n_cores = .default_n_cores(),
  se = TRUE,
  ...
)
```

## Arguments

- blocks:

  A list of at least three matrices or data frames, one per dimension
  (or wave), the same cases in the same rows. Names, if given, label the
  dimensions.

- n_types:

  Integer vector, the number of types in each dimension (one number is
  recycled).

- n_profiles:

  Integer, the number of profiles. `1` fits the dimensions as separate
  latent class analyses, the baseline that
  [`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
  compares a profile model against.

- measurement:

  `"binary"` (items coded 0/1), `"ordinal"` (ordered categories coded
  from 0 or from 1) or `"continuous"` (scores, each type with its own
  mean and variance on every item), one value or one per block. Blocks
  of different kinds may be mixed in one model. As with any continuous
  mixture, a type can sit on one tied value of an item and run its
  variance to zero; the default priors (`bayes_constants`) keep the
  variances away from that boundary.

- equal_measurement:

  `FALSE` (the default) estimates each dimension's items on their own.
  `TRUE` holds the item parameters of each type (probabilities, or means
  and variances) equal across blocks, which needs the same items, item
  types and number of types in every block: the waves form in Details.

- n_steps:

  `1` (the default) fits everything at once; `2` fits each dimension's
  types first and holds them fixed; `3` assigns types and corrects for
  the classification error. See "Two- and three-step estimators".

- smoothing, bayes_constants, n_init, random_state, n_cores, se:

  As in
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md).

- ...:

  Further arguments for
  [`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md):
  `weights`, `weight_type`, `strata`, `cluster`, `max_iter`, `tol`,
  `refine` (`strata` and `cluster` not with `n_steps = 3`).

## Value

An object of class `higher_order` (inheriting from `lta_model`, so
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
and the information criteria apply), with `n_types`, `n_profiles`,
`profile_sizes`, `profiles` (one matrix per dimension, the probability
of each type given each profile; see
[`profile_table()`](https://pdvalencia.github.io/mixtureEM/reference/profile_table.md))
and `missing_dimensions`.
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
relates a distal outcome to the profiles and
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md)
predicts them, both holding this fit fixed.

## Details

The same model describes sequences of types across waves (the latent
class profile model, Chung, Anthony & Schafer, 2011): give one block per
wave, the same items in each, and set `equal_measurement = TRUE` so a
type means the same thing at every wave. The profiles are then pathways.
Unlike a latent transition analysis there is no Markov chain: the waves
are linked only through the pathway, not through the type held at the
wave before.

## Two- and three-step estimators

With `n_steps = 2` (Bakk & Kuha, 2018), step 1 fits each dimension's
types on its own, as separate latent class analyses, and step 2 holds
those item parameters fixed and estimates the profiles, so the types
mean the same thing whatever number of profiles is fitted. The fit keeps
step 1 as `step1`.

With `n_steps = 3` (the maximum-likelihood correction of Vermunt, 2010),
step 1 is the same separate analyses. Step 2 gives each case its most
likely type in each dimension it answered and measures how often that
assignment is wrong (`classification_error`, one table per dimension,
rows the true type). Step 3 fits the profiles to the assigned types with
those tables held fixed, so the misclassification does not blur the
profiles. The types keep step 1's numbering. The standard errors include
the uncertainty of the tables, which were computed from step 1's
estimates (Bakk, Oberski & Vermunt, 2014); the variance with the tables
treated as known is kept in `se$threestep_V2`. The log-likelihood is
that of the assigned types, so compare it only with other three-step
fits (with `n_profiles = 1` as the baseline). A three-step fit does not
take `strata` or `cluster`.

To relate an outcome or predictors to the profiles, fit in one step and
use the `n_steps` of
[`add_outcome()`](https://pdvalencia.github.io/mixtureEM/reference/add_outcome.md)
or
[`add_covariates()`](https://pdvalencia.github.io/mixtureEM/reference/add_covariates.md).

## Identification

The profiles are a latent class model of the table of types, so they
need at least three dimensions, as a latent class analysis needs at
least three items, and the profiles may not have more free parameters
than that table has cells. A request past that bound is refused.

## Missing data

A case may miss single items or whole dimensions; those are summed out
under the assumption that they are missing at random. The printout
counts the cases missing each dimension.

## References

Bakk, Z., & Kuha, J. (2018). Two-step estimation of models between
latent classes and external variables. *Psychometrika*, 83(4), 871-892.
[doi:10.1007/s11336-017-9592-7](https://doi.org/10.1007/s11336-017-9592-7)

Bakk, Z., Oberski, D. L., & Vermunt, J. K. (2014). Relating latent class
assignments to external variables: Standard errors for correct
inference. *Political Analysis*, *22*(4), 520–540.
[doi:10.1093/pan/mpu003](https://doi.org/10.1093/pan/mpu003)

Chung, H., Anthony, J. C., & Schafer, J. L. (2011). Latent class profile
analysis: An application to stage sequential processes in early onset
drinking behaviours. *Journal of the Royal Statistical Society: Series
A*, 174(3), 689-712.
[doi:10.1111/j.1467-985X.2010.00674.x](https://doi.org/10.1111/j.1467-985X.2010.00674.x)

Vermunt, J. K. (2010). Latent class modeling with covariates: Two
improved three-step approaches. *Political Analysis*, 18(4), 450-469.
[doi:10.1093/pan/mpq025](https://doi.org/10.1093/pan/mpq025)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 900
prof <- sample(1:2, n, TRUE)
blk <- lapply(1:3, function(d) {
  type <- ifelse(runif(n) < ifelse(prof == 1, 0.85, 0.15), 1, 2)
  sapply(1:4, function(j) rbinom(n, 1, ifelse(type == 1, 0.8, 0.2)))
})
names(blk) <- c("work", "family", "health")
fit <- fit_higher_order(blk, n_types = 2, n_profiles = 2, n_init = 5,
                        random_state = 1)
fit
#> Higher-order latent class model: 2 profiles over 3 dimensions
#>   work: 2 types, 4 binary items
#>   family: 2 types, 4 binary items
#>   health: 2 types, 4 binary items
#> Log-likelihood -6628.748, 31 free parameters, BIC 13468.369
#> 
#> Profile sizes
#> Profile 1 Profile 2 
#>     0.508     0.492 
#> 
#> What each profile is made of: P(type | profile)
#> work
#>           Type 1 Type 2
#> Profile 1  0.866  0.134
#> Profile 2  0.128  0.872
#> family
#>           Type 1 Type 2
#> Profile 1  0.862  0.138
#> Profile 2  0.169  0.831
#> health
#>           Type 1 Type 2
#> Profile 1  0.842  0.158
#> Profile 2  0.182  0.818
# }
```
