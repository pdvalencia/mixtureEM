# Role conflict: Stouffer and Toby's four dilemmas, in three versions

Four situations in which loyalty to a friend conflicts with a wider
social obligation, put to Harvard and Radcliffe students in 1950
(Stouffer & Toby, 1951). In each, the answer is either *particularistic*
(side with the friend) or *universalistic* (honour the general
obligation). Three independent groups of 216 students answered the same
four situations in different forms: Ego faces the dilemma, a stranger
called Smith faces it, or Ego's close friend faces it. The Ego table is
the classic small example of restricted latent class models (Goodman,
1975, 2002; McCutcheon, 2002): classes that always answer the same way,
items that behave identically, an item that never errs.

## Usage

``` r
stouffer_toby
```

## Format

A data frame with 648 rows (students; 216 per version) and 5 columns:

- A:

  A friend riding in Ego's car when Ego hit a pedestrian is asked to
  testify that Ego was not speeding. 1 = particularistic, 0 =
  universalistic.

- B, C:

  A friend who is a drama critic is asked to go easy on a play Ego has
  invested in; a friend who is an insurance doctor is asked to shade
  doubts in Ego's favour. Coded as `A`. (The two are named in this order
  by McCutcheon, 2002, and in the reverse order by Goodman, 2002;
  nothing below depends on which is which.)

- D:

  A friend on a company's board is asked to pass on secret information
  that would save Ego's savings. Coded as `A`.

- version:

  Factor, the form the group answered: `"ego"`, `"smith"`, `"friend"`.

There are no missing values. The four items run from the situation in
which a particularistic answer is least common (`A`) to the one in which
it is most common (`D`).

## Source

Stouffer, S. A., & Toby, J. (1951). Role conflict and personality.
*American Journal of Sociology*, *56*(5), 395-406.
[doi:10.1086/220785](https://doi.org/10.1086/220785) . Counts as printed
by Dayton & Macready (2002), Table 1. See `data-raw/stouffer_toby.R`.

## Published fits

Rebuilt from the published counts, the Ego table reproduces the printed
statistics with the priors switched off: two classes give \\L^2\\ =
\\X^2\\ = 2.72 on 6 df (Goodman, 2002, Table 5a), and the restricted
models in
[`vignette("confirmatory_lca")`](https://pdvalencia.github.io/mixtureEM/articles/confirmatory_lca.md)
give Goodman's (2002) Table 5b and McCutcheon's (2002) Table 5 to the
printed decimals.

## References

Dayton, C. M., & Macready, G. B. (2002). Use of categorical and
continuous covariates in latent class analysis. In J. A. Hagenaars & A.
L. McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 213-233).
Cambridge University Press.

Goodman, L. A. (1975). A new model for scaling response patterns: An
application of the quasi-independence concept. *Journal of the American
Statistical Association*, *70*(352), 755-768.
[doi:10.1080/01621459.1975.10480299](https://doi.org/10.1080/01621459.1975.10480299)

Goodman, L. A. (2002). Latent class analysis: The empirical study of
latent types, latent variables, and latent structures. In J. A.
Hagenaars & A. L. McCutcheon (Eds.), *Applied Latent Class Analysis*
(pp. 3-55). Cambridge University Press.

McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
multiple-group latent class analysis. In J. A. Hagenaars & A. L.
McCutcheon (Eds.), *Applied Latent Class Analysis* (pp. 56-88).
Cambridge University Press.

## Examples

``` r
data(stouffer_toby)
ego <- stouffer_toby[stouffer_toby$version == "ego", c("A", "B", "C", "D")]
# \donttest{
fit <- fit_mixture(ego, n_classes = 2, measurement = "binary",
                   bayes_constants = list(categorical = 0, latent = 0),
                   random_state = 1, n_cores = 1)
absolute_fit(fit)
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

# Dayton & Macready's (2002) scaling model M1** in all three versions:
# seven response patterns as classes, one rate of answering 1 against a
# class's pattern and one of answering 0 against it, both shared by the
# versions, and class sizes equal across versions (G-squared 39.1, 37 df).
pat <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 1), c(0, 0, 1, 1), c(0, 1, 0, 1),
             c(0, 1, 1, 1), c(1, 1, 0, 1), c(1, 1, 1, 1))
cells <- expand.grid(class = 1:7, item = 1:4)
scale_rows <- data.frame(parameter = "probability",
                         item = c("A", "B", "C", "D")[cells$item],
                         class = cells$class,
                         label = ifelse(pat[cbind(cells$class, cells$item)] == 1,
                                        "omission", "intrusion"))
scaling <- fit_mixture(stouffer_toby[, c("A", "B", "C", "D")],
                       n_classes = 7, measurement = "binary",
                       group = stouffer_toby$version,
                       group_effects = "measurement",
                       constraints = scale_rows, n_steps = 1,
                       bayes_constants = list(categorical = 0, latent = 0),
                       random_state = 1, n_cores = 1)
measurement_estimates(scaling)
#>    block   parameter       item category class    estimate         se
#> 1     G1 probability          A       NA     1  0.05995493 0.02653747
#> 2     G1 probability          A       NA     2  0.05995493 0.02653747
#> 3     G1 probability          A       NA     3  0.05995493 0.02653747
#> 4     G1 probability          A       NA     4  0.05995493 0.02653747
#> 5     G1 probability          A       NA     5  0.05995493 0.02653747
#> 6     G1 probability          A       NA     6  0.86373648 0.02501322
#> 7     G1 probability          A       NA     7  0.86373648 0.02501322
#> 8     G1 probability          B       NA     1  0.05995493 0.02653747
#> 9     G1 probability          B       NA     2  0.05995493 0.02653747
#> 10    G1 probability          B       NA     3  0.05995493 0.02653747
#> 11    G1 probability          B       NA     4  0.86373648 0.02501322
#> 12    G1 probability          B       NA     5  0.86373648 0.02501322
#> 13    G1 probability          B       NA     6  0.86373648 0.02501322
#> 14    G1 probability          B       NA     7  0.86373648 0.02501322
#> 15    G1 probability          C       NA     1  0.05995493 0.02653747
#> 16    G1 probability          C       NA     2  0.05995493 0.02653747
#> 17    G1 probability          C       NA     3  0.86373648 0.02501322
#> 18    G1 probability          C       NA     4  0.05995493 0.02653747
#> 19    G1 probability          C       NA     5  0.86373648 0.02501322
#> 20    G1 probability          C       NA     6  0.05995493 0.02653747
#> 21    G1 probability          C       NA     7  0.86373648 0.02501322
#> 22    G1 probability          D       NA     1  0.05995493 0.02653747
#> 23    G1 probability          D       NA     2  0.86373648 0.02501322
#> 24    G1 probability          D       NA     3  0.86373648 0.02501322
#> 25    G1 probability          D       NA     4  0.86373648 0.02501322
#> 26    G1 probability          D       NA     5  0.86373648 0.02501322
#> 27    G1 probability          D       NA     6  0.86373648 0.02501322
#> 28    G1 probability          D       NA     7  0.86373648 0.02501322
#> 29    G2 probability          A       NA     1  0.05995493 0.02653747
#> 30    G2 probability          A       NA     2  0.05995493 0.02653747
#> 31    G2 probability          A       NA     3  0.05995493 0.02653747
#> 32    G2 probability          A       NA     4  0.05995493 0.02653747
#> 33    G2 probability          A       NA     5  0.05995493 0.02653747
#> 34    G2 probability          A       NA     6  0.86373648 0.02501322
#> 35    G2 probability          A       NA     7  0.86373648 0.02501322
#> 36    G2 probability          B       NA     1  0.05995493 0.02653747
#> 37    G2 probability          B       NA     2  0.05995493 0.02653747
#> 38    G2 probability          B       NA     3  0.05995493 0.02653747
#> 39    G2 probability          B       NA     4  0.86373648 0.02501322
#> 40    G2 probability          B       NA     5  0.86373648 0.02501322
#> 41    G2 probability          B       NA     6  0.86373648 0.02501322
#> 42    G2 probability          B       NA     7  0.86373648 0.02501322
#> 43    G2 probability          C       NA     1  0.05995493 0.02653747
#> 44    G2 probability          C       NA     2  0.05995493 0.02653747
#> 45    G2 probability          C       NA     3  0.86373648 0.02501322
#> 46    G2 probability          C       NA     4  0.05995493 0.02653747
#> 47    G2 probability          C       NA     5  0.86373648 0.02501322
#> 48    G2 probability          C       NA     6  0.05995493 0.02653747
#> 49    G2 probability          C       NA     7  0.86373648 0.02501322
#> 50    G2 probability          D       NA     1  0.05995493 0.02653747
#> 51    G2 probability          D       NA     2  0.86373648 0.02501322
#> 52    G2 probability          D       NA     3  0.86373648 0.02501322
#> 53    G2 probability          D       NA     4  0.86373648 0.02501322
#> 54    G2 probability          D       NA     5  0.86373648 0.02501322
#> 55    G2 probability          D       NA     6  0.86373648 0.02501322
#> 56    G2 probability          D       NA     7  0.86373648 0.02501322
#> 57    G3 probability          A       NA     1  0.05995493 0.02653747
#> 58    G3 probability          A       NA     2  0.05995493 0.02653747
#> 59    G3 probability          A       NA     3  0.05995493 0.02653747
#> 60    G3 probability          A       NA     4  0.05995493 0.02653747
#> 61    G3 probability          A       NA     5  0.05995493 0.02653747
#> 62    G3 probability          A       NA     6  0.86373648 0.02501322
#> 63    G3 probability          A       NA     7  0.86373648 0.02501322
#> 64    G3 probability          B       NA     1  0.05995493 0.02653747
#> 65    G3 probability          B       NA     2  0.05995493 0.02653747
#> 66    G3 probability          B       NA     3  0.05995493 0.02653747
#> 67    G3 probability          B       NA     4  0.86373648 0.02501322
#> 68    G3 probability          B       NA     5  0.86373648 0.02501322
#> 69    G3 probability          B       NA     6  0.86373648 0.02501322
#> 70    G3 probability          B       NA     7  0.86373648 0.02501322
#> 71    G3 probability          C       NA     1  0.05995493 0.02653747
#> 72    G3 probability          C       NA     2  0.05995493 0.02653747
#> 73    G3 probability          C       NA     3  0.86373648 0.02501322
#> 74    G3 probability          C       NA     4  0.05995493 0.02653747
#> 75    G3 probability          C       NA     5  0.86373648 0.02501322
#> 76    G3 probability          C       NA     6  0.05995493 0.02653747
#> 77    G3 probability          C       NA     7  0.86373648 0.02501322
#> 78    G3 probability          D       NA     1  0.05995493 0.02653747
#> 79    G3 probability          D       NA     2  0.86373648 0.02501322
#> 80    G3 probability          D       NA     3  0.86373648 0.02501322
#> 81    G3 probability          D       NA     4  0.86373648 0.02501322
#> 82    G3 probability          D       NA     5  0.86373648 0.02501322
#> 83    G3 probability          D       NA     6  0.86373648 0.02501322
#> 84    G3 probability          D       NA     7  0.86373648 0.02501322
#> 85  <NA> class_logit log(p1/p7)       NA     1  0.21341383 0.30309775
#> 86  <NA> class_logit log(p2/p7)       NA     2 -0.51195147 0.33144252
#> 87  <NA> class_logit log(p3/p7)       NA     3 -0.29551996 0.26698814
#> 88  <NA> class_logit log(p4/p7)       NA     4 -0.26007236 0.28973182
#> 89  <NA> class_logit log(p5/p7)       NA     5  0.20923469 0.22084236
#> 90  <NA> class_logit log(p6/p7)       NA     6 -0.57810846 0.27896985
#>             z       p_value boundary constrained
#> 1   2.2592561  2.386746e-02    FALSE   intrusion
#> 2   2.2592561  2.386746e-02    FALSE   intrusion
#> 3   2.2592561  2.386746e-02    FALSE   intrusion
#> 4   2.2592561  2.386746e-02    FALSE   intrusion
#> 5   2.2592561  2.386746e-02    FALSE   intrusion
#> 6  34.5311957 2.730485e-261    FALSE    omission
#> 7  34.5311957 2.730485e-261    FALSE    omission
#> 8   2.2592561  2.386746e-02    FALSE   intrusion
#> 9   2.2592561  2.386746e-02    FALSE   intrusion
#> 10  2.2592561  2.386746e-02    FALSE   intrusion
#> 11 34.5311957 2.730485e-261    FALSE    omission
#> 12 34.5311957 2.730485e-261    FALSE    omission
#> 13 34.5311957 2.730485e-261    FALSE    omission
#> 14 34.5311957 2.730485e-261    FALSE    omission
#> 15  2.2592561  2.386746e-02    FALSE   intrusion
#> 16  2.2592561  2.386746e-02    FALSE   intrusion
#> 17 34.5311957 2.730485e-261    FALSE    omission
#> 18  2.2592561  2.386746e-02    FALSE   intrusion
#> 19 34.5311957 2.730485e-261    FALSE    omission
#> 20  2.2592561  2.386746e-02    FALSE   intrusion
#> 21 34.5311957 2.730485e-261    FALSE    omission
#> 22  2.2592561  2.386746e-02    FALSE   intrusion
#> 23 34.5311957 2.730485e-261    FALSE    omission
#> 24 34.5311957 2.730485e-261    FALSE    omission
#> 25 34.5311957 2.730485e-261    FALSE    omission
#> 26 34.5311957 2.730485e-261    FALSE    omission
#> 27 34.5311957 2.730485e-261    FALSE    omission
#> 28 34.5311957 2.730485e-261    FALSE    omission
#> 29  2.2592561  2.386746e-02    FALSE   intrusion
#> 30  2.2592561  2.386746e-02    FALSE   intrusion
#> 31  2.2592561  2.386746e-02    FALSE   intrusion
#> 32  2.2592561  2.386746e-02    FALSE   intrusion
#> 33  2.2592561  2.386746e-02    FALSE   intrusion
#> 34 34.5311957 2.730485e-261    FALSE    omission
#> 35 34.5311957 2.730485e-261    FALSE    omission
#> 36  2.2592561  2.386746e-02    FALSE   intrusion
#> 37  2.2592561  2.386746e-02    FALSE   intrusion
#> 38  2.2592561  2.386746e-02    FALSE   intrusion
#> 39 34.5311957 2.730485e-261    FALSE    omission
#> 40 34.5311957 2.730485e-261    FALSE    omission
#> 41 34.5311957 2.730485e-261    FALSE    omission
#> 42 34.5311957 2.730485e-261    FALSE    omission
#> 43  2.2592561  2.386746e-02    FALSE   intrusion
#> 44  2.2592561  2.386746e-02    FALSE   intrusion
#> 45 34.5311957 2.730485e-261    FALSE    omission
#> 46  2.2592561  2.386746e-02    FALSE   intrusion
#> 47 34.5311957 2.730485e-261    FALSE    omission
#> 48  2.2592561  2.386746e-02    FALSE   intrusion
#> 49 34.5311957 2.730485e-261    FALSE    omission
#> 50  2.2592561  2.386746e-02    FALSE   intrusion
#> 51 34.5311957 2.730485e-261    FALSE    omission
#> 52 34.5311957 2.730485e-261    FALSE    omission
#> 53 34.5311957 2.730485e-261    FALSE    omission
#> 54 34.5311957 2.730485e-261    FALSE    omission
#> 55 34.5311957 2.730485e-261    FALSE    omission
#> 56 34.5311957 2.730485e-261    FALSE    omission
#> 57  2.2592561  2.386746e-02    FALSE   intrusion
#> 58  2.2592561  2.386746e-02    FALSE   intrusion
#> 59  2.2592561  2.386746e-02    FALSE   intrusion
#> 60  2.2592561  2.386746e-02    FALSE   intrusion
#> 61  2.2592561  2.386746e-02    FALSE   intrusion
#> 62 34.5311957 2.730485e-261    FALSE    omission
#> 63 34.5311957 2.730485e-261    FALSE    omission
#> 64  2.2592561  2.386746e-02    FALSE   intrusion
#> 65  2.2592561  2.386746e-02    FALSE   intrusion
#> 66  2.2592561  2.386746e-02    FALSE   intrusion
#> 67 34.5311957 2.730485e-261    FALSE    omission
#> 68 34.5311957 2.730485e-261    FALSE    omission
#> 69 34.5311957 2.730485e-261    FALSE    omission
#> 70 34.5311957 2.730485e-261    FALSE    omission
#> 71  2.2592561  2.386746e-02    FALSE   intrusion
#> 72  2.2592561  2.386746e-02    FALSE   intrusion
#> 73 34.5311957 2.730485e-261    FALSE    omission
#> 74  2.2592561  2.386746e-02    FALSE   intrusion
#> 75 34.5311957 2.730485e-261    FALSE    omission
#> 76  2.2592561  2.386746e-02    FALSE   intrusion
#> 77 34.5311957 2.730485e-261    FALSE    omission
#> 78  2.2592561  2.386746e-02    FALSE   intrusion
#> 79 34.5311957 2.730485e-261    FALSE    omission
#> 80 34.5311957 2.730485e-261    FALSE    omission
#> 81 34.5311957 2.730485e-261    FALSE    omission
#> 82 34.5311957 2.730485e-261    FALSE    omission
#> 83 34.5311957 2.730485e-261    FALSE    omission
#> 84 34.5311957 2.730485e-261    FALSE    omission
#> 85  0.7041089  4.813649e-01    FALSE        <NA>
#> 86 -1.5446161  1.224391e-01    FALSE        <NA>
#> 87 -1.1068655  2.683521e-01    FALSE        <NA>
#> 88 -0.8976314  3.693821e-01    FALSE        <NA>
#> 89  0.9474391  3.434151e-01    FALSE        <NA>
#> 90 -2.0722973  3.823773e-02    FALSE        <NA>
absolute_fit(scaling)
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
# }
```
