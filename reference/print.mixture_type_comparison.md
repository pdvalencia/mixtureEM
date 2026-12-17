# Print an Enumeration Across Covariance Structures

Prints the result of
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
with `covariance_types`, in the two phases of the enumeration it carries
out (Masyn, 2013; Johnson, 2021). First each structure's own table over
the number of classes, with the number of classes `BIC` prefers under
that structure; then those winners side by side, one row per structure,
and the one with the lowest `BIC`. Likelihood-ratio tests (VLMR) compare
a number of classes with the next one under the same structure only; the
structures are compared by the information criteria.

## Usage

``` r
# S3 method for class 'mixture_type_comparison'
print(x, columns = c("default", "all"), ...)
```

## Arguments

- x:

  A `mixture_type_comparison` object.

- columns:

  `"default"` or `"all"`, passed to each structure's table
  ([`print.mixture_comparison()`](https://pdvalencia.github.io/mixtureEM/reference/print.mixture_comparison.md)).

- ...:

  Ignored.

## Value

`x`, invisibly.

## References

Johnson, S. K. (2021). Latent profile transition analyses and growth
mixture models: A very non-technical guide for researchers in child and
adolescent development. *New Directions for Child and Adolescent
Development*, *2021*, 111-139.
[doi:10.1002/cad.20398](https://doi.org/10.1002/cad.20398)

Masyn, K. E. (2013). Latent class analysis and finite mixture modeling.
In T. D. Little (Ed.), *The Oxford Handbook of Quantitative Methods*
(Vol. 2, pp. 551-611). Oxford University Press.
