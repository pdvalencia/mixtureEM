# Likelihood-Ratio Test for Two Nested Models (deprecated name)

Deprecated: an older name for
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
which accepts any pair of nested fits, longitudinal or not. Use
[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md).

## Usage

``` r
longitudinal_lrt(restricted, full)
```

## Arguments

- restricted:

  The more constrained model (fewer parameters).

- full:

  The less constrained model.

## Value

A list of class `"lr_test"`.

## See also

[`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md)
