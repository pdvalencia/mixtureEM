# Four reasons for a legal abortion: General Social Survey 1982

Whether 1,659 respondents to the 1982 General Social Survey thought a
woman should be able to obtain a legal abortion in four situations, as
analysed by McCutcheon (2002). Two latent classes do not fit these
answers, and the table is the book example for classes ordered along one
dimension
([`fit_mixture()`](https://pdvalencia.github.io/mixtureEM/reference/fit_mixture.md)
with `located = TRUE`, and
[`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md)).

## Usage

``` r
abortion_1982
```

## Format

A data frame with 1,659 rows (respondents) and 4 columns, each coded 1 =
yes, 0 = no:

- single:

  If she is not married and does not want to marry the man (ABSINGLE).

- poor:

  If the family has a very low income and cannot afford any more
  children (ABPOOR).

- any:

  If the woman wants it for any reason (ABANY).

- no_more:

  If she is married and does not want any more children (ABNOMORE).

Respondents who did not answer all four items are left out. There are no
missing values.

## Source

NORC at the University of Chicago. General Social Survey, 1982,
<https://gss.norc.org/>. Rebuilt from the single-year public file by
`data-raw/abortion_1982.R`.

## Published fits

Two classes give \\L^2\\ = 182.13 on 6 df (McCutcheon, 2002, Table 8),
with the priors switched off.

## References

McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
multiple-group latent class analysis. In J. A. Hagenaars & A. L.
McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 56-88).
Cambridge University Press.

## Examples

``` r
data(abortion_1982)
colMeans(abortion_1982)
#>    single      poor       any   no_more 
#> 0.4575045 0.4852321 0.3942134 0.4599156 
```
