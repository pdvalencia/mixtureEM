# Abortion, euthanasia and premarital sex: General Social Survey 1978 and 1983

Three attitude items from the 1978 and 1983 General Social Surveys, as
analysed by McCutcheon (1987) to ask whether opposition to abortion
reflects a conservative sexual morality, "pro-life" values, or both, and
whether the answer changed between the two years. Two of the items have
more than two categories, and the survey year makes it a two-group
table, so it is a compact case for a multiple-group latent class
analysis with polytomous items.

## Usage

``` r
abortion_attitudes
```

## Format

A data frame with 2,762 rows (respondents; 1,373 in 1978 and 1,389 in
1983) and 4 columns:

- year:

  Factor, survey year: `"1978"`, `"1983"`.

- abortion:

  Whether a woman should be able to obtain a legal abortion. 1 = not
  even after rape, 2 = after rape but not for any reason, 3 = for any
  reason.

- euthanasia:

  "When a person has a disease that cannot be cured, do you think
  doctors should be allowed by law to end the patient's life by some
  painless means if the patient and his family request it?" 1 = yes, 2 =
  no.

- premarital:

  "If a man and woman have sex relations before marriage, do you think
  it is ..." 1 = always wrong, 2 = almost always wrong, 3 = wrong only
  sometimes, 4 = not wrong at all.

`abortion` combines the survey's items on abortion after rape (ABRAPE)
and for any reason (ABANY). Following McCutcheon, the ten respondents
(five each year) who approved of abortion for any reason but not after
rape are dropped, as is anyone missing an item. There are no missing
values.

## Source

NORC at the University of Chicago. General Social Survey, 1978 and 1983,
<https://gss.norc.org/>. Rebuilt from the single-year public files by
`data-raw/abortion_attitudes.R`.

## Published fits

The table built from the survey files equals McCutcheon's Table 1 in
every cell. With the classes free to differ between the years, two
classes give \\L^2\\ = 83.17 on 20 df, as printed; three classes give
15.91 on 6 df (printed: 15.96 on 9 df, counting three probabilities
estimated at zero as extra degrees of freedom); three classes with the
abortion item held equal across the years give 19.90 on 12 df (printed:
19.91 on 15). All are fitted with the priors switched off.

## References

McCutcheon, A. L. (1987). Sexual morality, pro-life values, and
attitudes toward abortion: A simultaneous latent structure analysis for
1978-1983. *Sociological Methods & Research*, *16*(2), 256-275.
[doi:10.1177/0049124187016002003](https://doi.org/10.1177/0049124187016002003)

## Examples

``` r
data(abortion_attitudes)
with(abortion_attitudes, table(abortion, year))
#>         year
#> abortion 1978 1983
#>        1  232  237
#>        2  677  660
#>        3  464  492
# \donttest{
fit <- fit_mixture(abortion_attitudes[c("abortion", "euthanasia",
                                        "premarital")],
                   n_classes = 3, measurement = "categorical",
                   group = abortion_attitudes$year, n_steps = 1,
                   random_state = 1, n_cores = 1)
# }
```
