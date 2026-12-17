# General life satisfaction in five waves of the German Socio-Economic Panel

Whether 5,147 respondents of the German Socio-Economic Panel (SOEP) were
satisfied with their life in general, at five yearly waves (waves 3 to
7), as analysed by Langeheine and van de Pol (2002). The answer was
dichotomised into satisfied and unsatisfied. One question asked five
times is a small table (32 response patterns) with a lot of people in
it, and it is the book example of how much apparent change over time is
measurement error or random answering.

## Usage

``` r
life_satisfaction
```

## Format

A data frame with 5,147 rows (respondents; 2,426 men and 2,721 women)
and 6 columns:

- satisfied_1:

  Satisfied with life in general at the first of the five waves (SOEP
  wave 3). 1 = satisfied, 0 = unsatisfied.

- satisfied_2:

  As `satisfied_1`, second wave.

- satisfied_3:

  As `satisfied_1`, third wave.

- satisfied_4:

  As `satisfied_1`, fourth wave.

- satisfied_5:

  As `satisfied_1`, fifth wave (SOEP wave 7).

- sex:

  Factor, `"male"` or `"female"`.

There are no missing values. The printed table codes 1 = unsatisfied, 2
= satisfied; it is recoded here so that every column counts a
"satisfied".

## Source

Langeheine & van de Pol (2002), Table 1 (observed frequencies by sex),
from the German Socio-Economic Panel. See
`data-raw/life_satisfaction.R`.

## Published fits

Rebuilt from the published counts, the table reproduces the printed
two-class latent class model with the same answer probabilities at every
wave: \\L^2\\ = 414.1 on 28 df (Langeheine & van de Pol, 2002, Table 3),
with the priors switched off.
[`vignette("confirmatory_lca")`](https://pdvalencia.github.io/mixtureEM/articles/confirmatory_lca.md)
writes that model and adds a random-responder class to it.

As latent Markov chains, written with
[`fit_lta()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lta.md)'s
fixed values and the priors off, the table also reproduces the
random-response model (three statuses, the third answering at 0.5,
stationary transitions): \\L^2\\ = 112.8 on 21 df, with 0.41 of the
panel random at the first wave (Table 7); and the partially latent
mover-stayer model (two stayer statuses fixed at 1 and 0 and kept in
place by `forbidden_transitions`): \\L^2\\ = 119.2 on 24 df with
stationary transitions, 11.0 on 18 df without (Table 8).

## References

Langeheine, R., & van de Pol, F. (2002). Latent Markov chains. In J. A.
Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class Analysis*
(pp. 304-341). Cambridge University Press.

## Examples

``` r
data(life_satisfaction)
colMeans(life_satisfaction[1:5])
#> satisfied_1 satisfied_2 satisfied_3 satisfied_4 satisfied_5 
#>   0.5651836   0.5080629   0.4958228   0.5103944   0.5426462 
```
