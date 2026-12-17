# Political orientations: five indices from the Political Action Study

Five indices of political orientation for 1,437 respondents of the
United States sample (1974) of the Political Action Study (Barnes &
Kaase, 1979), as analysed by Hagenaars (2002). Four indices have three
levels and one is yes/no, so the table mixes item types; Hagenaars shows
that it needs two latent variables, involvement with the political
system and tolerance of protest.

## Usage

``` r
political_action
```

## Format

A data frame with 1,437 rows (respondents) and 5 columns:

- responsiveness:

  System responsiveness: agreement with statements such as "public
  officials don't care much what people like me think". 1 = low, 2 =
  medium, 3 = high on the index.

- ideologue:

  Ideological level: 1 = uses left-right ideological concepts when
  describing parties ((near) ideologue), 0 = does not.

- repression:

  Repression potential: approval of police and government action against
  demonstrators. 1 = low, 2 = medium, 3 = high.

- protest:

  Protest approval: approval of seven protest actions, from signing a
  petition to occupying buildings. 1 = low, 2 = medium, 3 = high.

- participation:

  Conventional participation: how often the respondent takes part in
  activities from reading about politics to attending a political
  meeting. 1 = low, 2 = medium, 3 = high.

The few missing scores were assigned to substantive categories in the
source, so there are no missing values.

## Source

Hagenaars (2002), Table 1, from the Political Action Study. See
`data-raw/political_action.R`.

## Published fits

Rebuilt from the published counts, the table reproduces Hagenaars's
(2002, Table 2) Model 1 with the priors switched off: two associated
latent variables with three classes each, system involvement measured by
`responsiveness`, `ideologue` and `participation`, protest tolerance by
`repression` and `protest`, gives \\L^2\\ = 146.56 on 126 df
([`fit_joint_classes()`](https://pdvalencia.github.io/mixtureEM/reference/fit_joint_classes.md),
`ideologue` entered as a two-category item).

## References

Barnes, S. H., & Kaase, M. (Eds.) (1979). *Political Action: Mass
Participation in Five Western Democracies*. Sage.

Hagenaars, J. A. (2002). Directed loglinear modeling with latent
variables: Causal models for categorical data with nonsystematic and
systematic measurement errors. In J. A. Hagenaars & A. L. McCutcheon
(Eds.), *Applied Latent Class Analysis* (pp. 234-286). Cambridge
University Press.

## Examples

``` r
data(political_action)
lapply(political_action, table)
#> $responsiveness
#> 
#>   1   2   3 
#> 345 594 498 
#> 
#> $ideologue
#> 
#>    0    1 
#> 1144  293 
#> 
#> $repression
#> 
#>   1   2   3 
#> 433 462 542 
#> 
#> $protest
#> 
#>   1   2   3 
#> 372 720 345 
#> 
#> $participation
#> 
#>   1   2   3 
#> 488 520 429 
#> 
```
