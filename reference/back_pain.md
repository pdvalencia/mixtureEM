# Graded back pain: five symptoms in a German population survey

Five yes/no indicators of back-pain severity reported by 527 respondents
(aged 25 to 74, with a current episode of back pain) in a mail survey in
Luebeck, Germany (Michel et al., 1997), as analysed by Formann and
Kohlmann (2002). The question they asked is the one
[`types_or_continuum()`](https://pdvalencia.github.io/mixtureEM/reference/types_or_continuum.md)
answers: are the latent classes kinds of patient, or grades of one
underlying severity?

## Usage

``` r
back_pain
```

## Format

A data frame with 527 rows (respondents) and 5 columns, each coded 1 =
yes, 0 = no:

- intensity:

  Pain intensity is high.

- disability:

  Pain-related disability in daily activities.

- chronic:

  The current episode has lasted more than three months.

- back_regions:

  Pain in back-related regions (neck, shoulder, hip).

- other_regions:

  Pain in other regions of the body (head, face, arms, ...).

There are no missing values.

## Source

Formann & Kohlmann (2002), Table 3, from the Luebeck back-pain survey.
See `data-raw/back_pain.R`.

## Published fits

Rebuilt from the published counts, the table reproduces the printed
statistics with the priors switched off: one, two and three classes give
\\L^2\\ = 199.18, 36.48 and 14.78 and \\X^2\\ = 256.41, 32.42 and 13.14;
three located classes with the middle score estimated give \\L^2\\ =
26.94, \\X^2\\ = 22.37 on 18 df, and with one common slope 45.12 and
40.71 on 22 df (Formann & Kohlmann, 2002, Table 4).

## References

Formann, A. K., & Kohlmann, T. (2002). Three-parameter linear logistic
latent class analysis. In J. A. Hagenaars & A. L. McCutcheon (Eds.),
*Applied Latent Class Analysis* (pp. 183-212). Cambridge University
Press.

Michel, A., Kohlmann, T., & Raspe, H. (1997). The association between
clinical findings on physical examination and self-reported severity in
back pain: Results of a population-based study. *Spine*, *22*(3),
296-303.

## Examples

``` r
data(back_pain)
colMeans(back_pain)
#>     intensity    disability       chronic  back_regions other_regions 
#>     0.4212524     0.3833017     0.3017078     0.7760911     0.7153700 
```
