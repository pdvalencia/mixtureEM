# House building as a political problem: a two-wave Dutch panel

The answers of 1,185 Dutch respondents, in November and again in
December 1970, to two questions about house building (Hagenaars, 1988).
The first was open: which problems should a new government attend to
first? It is scored 1 when the respondent named house building. The
second came soon after in the same interview. The respondent was given
seven coins to divide among ten listed problems as if minister of
finance, and it is scored 1 when house building got at least two. The
open question and the coin task measure two related latent variables.
Answering the open question first can push the coin answer the same way
within an interview, which is a classic case of a residual association
between two items.

## Usage

``` r
house_building
```

## Format

A data frame with 1,185 rows (respondents) and 4 columns, each coded 1 =
yes, 0 = no:

- open_nov70:

  Named house building as an important problem, open question (November
  1970).

- coins_nov70:

  Gave house building at least two of seven coins (November 1970).

- open_dec70:

  As `open_nov70`, December 1970.

- coins_dec70:

  As `coins_nov70`, December 1970.

There are no missing values.

## Source

Hagenaars (1988), Table 4, from a seven-wave Dutch panel study. See
`data-raw/house_building.R`.

## Published fits

Two two-class latent variables, the open question's (`open_*`) and the
coin task's (`coins_*`), associated with each other, give \\L^2\\ =
45.37 on 4 df (Hagenaars, 1988, Table 4). Rebuilt from the published
counts, the table reproduces it, with the priors switched off. Hagenaars
traces the misfit to the November pair: a direct effect between
`open_nov70` and `coins_nov70` brings \\L^2\\ to 1.67 on 3 df.

## References

Hagenaars, J. A. (1988). Latent structure models with direct effects
between indicators: Local dependence models. *Sociological Methods &
Research*, *16*(3), 379-405.
[doi:10.1177/0049124188016003002](https://doi.org/10.1177/0049124188016003002)

## Examples

``` r
data(house_building)
# \donttest{
fit <- fit_joint_classes(house_building[c("open_nov70", "open_dec70")],
                         house_building[c("coins_nov70", "coins_dec70")],
                         random_state = 1, n_cores = 1)
# }
```
