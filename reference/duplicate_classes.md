# Copied and empty classes

A fit with K classes can come back holding only K - 1 real ones: two of
its classes are copies of each other, or one class holds no cases at
all. The package warns when it sees either, and the comparison tables of
[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md)
and
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
mark the row (`!` after the log-likelihood, `NoGain = TRUE` in
`$fit_table`). This page says what such a fit is and what to do about
it.

## What the fit is

EM improves a solution one step at a time, and some starting points lead
it to a place it cannot leave even though it is not the best solution.
Two classes with the same parameters are one: every case is exactly as
likely under the first as under the second, so nothing in the data can
pull them apart, and each step splits the cases between them the same
way as the step before. A class with no cases has nothing to learn its
parameters from, so it stays empty. In both cases the model with K
classes is really the model with K - 1 classes written out with one
class too many, and its log-likelihood equals the (K - 1)-class fit's.
The best K-class solution is always at least as good, and almost always
better.

Such a fit is the search stopping early, not an answer about the data.
It says nothing about whether K classes exist: the class counts, the
profiles, and any test of K - 1 against K classes
([`lr_test()`](https://pdvalencia.github.io/mixtureEM/reference/lr_test.md),
[`vlmr_test()`](https://pdvalencia.github.io/mixtureEM/reference/vlmr_test.md),
[`blrt()`](https://pdvalencia.github.io/mixtureEM/reference/blrt.md))
all describe the (K - 1)-class model. A test on it returns a statistic
of zero, or close to it, because it compares a model with itself.

## What to do

Fit the K-class model again with more random starts (`n_init`). Each
start is a different place for EM to begin, and the copy or the empty
class is where only some of them end. If a large `n_init` keeps
returning one, the data are probably not able to support K classes under
this model. The default priors (`bayes_constants`) make a copy unstable,
so this happens mostly to fits with the priors turned off.

## How it is detected

Two classes are copies when no case's log-likelihood differs between
them by more than 0.001; two genuinely different classes differ by far
more on some case. A class is empty when its share of the posterior is
less than one case. In a comparison table, a row is also marked when its
log-likelihood is less than 0.01 above the row with one class fewer,
since a K-class maximum is never below a (K - 1)-class one.

## See also

[`compare_mixtures()`](https://pdvalencia.github.io/mixtureEM/reference/compare_mixtures.md),
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
