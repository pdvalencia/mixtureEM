# Coleman's "leading crowd" panel: high-school boys asked twice

The answers of 3,398 high-school boys to the same two questions in
October 1957 and again in May 1958 (Coleman, 1964). One question asks
whether the boy is a member of the "leading crowd" at his school; the
other asks whether he agrees that joining it means going against one's
principles. Goodman (1974) used the table to show latent class models
with one and with two latent variables, and Hagenaars (1988) to show
direct effects between indicators. With four yes/no items it is the
smallest real table on which a one-class-variable model fails clearly
and a model with two class variables, membership and attitude, fits.

## Usage

``` r
leading_crowd
```

## Format

A data frame with 3,398 rows (boys) and 4 columns, each coded 1 = yes, 0
= no:

- member_1957:

  Is a member of the leading crowd (October 1957).

- principles_1957:

  Agrees that "if a fellow wants to be a part of the leading crowd
  around here, he sometimes has to go against his principles" (October
  1957).

- member_1958:

  As `member_1957`, May 1958.

- principles_1958:

  As `principles_1957`, May 1958.

There are no missing values. The published table codes the principles
item 1 = no, 2 = yes; it is recoded here so that every column counts a
"yes".

## Source

Coleman, J. S. (1964). *Introduction to Mathematical Sociology*. Free
Press. Table 5.12, boys only, as printed in Hagenaars (1988), Table 1.
See `data-raw/leading_crowd.R`.

## Published fits

Rebuilt from the published counts, the table reproduces them: one latent
variable with two classes gives \\L^2\\ = 249.50 and \\X^2\\ = 251.17 on
6 df; two two-class latent variables, membership measured by the two
`member_*` items and attitude by the two `principles_*` items, give
\\L^2\\ = 1.27 on 4 df (Hagenaars, 1988, Tables 1 and 3), both with the
priors switched off.

## References

Goodman, L. A. (1974). The analysis of systems of qualitative variables
when some of the variables are unobservable. Part I: A modified latent
structure approach. *American Journal of Sociology*, *79*(5), 1179-1259.
[doi:10.1086/225676](https://doi.org/10.1086/225676)

Hagenaars, J. A. (1988). Latent structure models with direct effects
between indicators: Local dependence models. *Sociological Methods &
Research*, *16*(3), 379-405.
[doi:10.1177/0049124188016003002](https://doi.org/10.1177/0049124188016003002)

## Examples

``` r
data(leading_crowd)
# \donttest{
# One class variable does not account for the four answers ...
one <- fit_mixture(leading_crowd, n_classes = 2, measurement = "binary",
                   random_state = 1, n_cores = 1)
absolute_fit(one)
#> =========================================================
#>                   ABSOLUTE FIT                           
#> =========================================================
#> Table: 16 cells, 16 observed response patterns
#> Free parameters: 9   df: 6
#> 
#> Statistic               Value    p-value
#> ---------------------------------------- 
#> L-squared            249.5054     0.0000
#> X-squared            251.1937     0.0000
#> Cressie-Read         250.1239     0.0000
#> Dissimilarity          0.1281           
#> =========================================================
# ... two (membership and attitude) do
two <- fit_joint_classes(leading_crowd[c("member_1957", "member_1958")],
                         leading_crowd[c("principles_1957", "principles_1958")],
                         random_state = 1, n_cores = 1)
# }
```
