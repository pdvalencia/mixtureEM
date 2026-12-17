# Warnings about variances in growth and factor mixture models

The warnings
[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md)
and factor mixture fits give about variances are kept short, so that the
console never cuts them off. This page is the long form: what each one
means, why it happens and what to do about it.

## A class has collapsed

The likelihood of a mixture of normal distributions has no upper bound:
a class that shrinks onto a few cases with the same score (a scale's
floor, a pile of tied answers) can make its own variance as small as it
likes, and its likelihood grows without limit as it does. Such a
solution scores better than any meaningful one while describing a
handful of near-identical cases rather than a subgroup. The warning
names the class and where it sits ("sits on a single value of ...", or
"is closing along ...", the direction in the data along which its spread
is vanishing). Its variances and their standard errors are not valid,
and its BIC must not be compared with a clean fit's, since the spike
inflates it.

The search sets aside any start that ends this way, so a fit reports a
collapsed class only when every start collapsed, or when the collapse is
the maximum itself. In the first case more starts (`n_init`) can find an
admissible solution; in the second they cannot, and the remedies are the
constraints that keep a class from shrinking alone: one growth-factor
covariance for all classes (`psi = "equal"`), residual variances held
equal across classes (`residual_equal = TRUE`), fewer random effects, or
fewer classes.

## Growth factors with no variance left

A class whose growth factors have no variation left, while its residual
variances stay healthy, has not collapsed: its likelihood is bounded,
and the fit is a real maximum on the edge of the model, the latent class
growth model with the same classes (one variance heavier). Its BIC
compares with other fits as usual, so it stays a candidate for the best
number of classes in
[`compare_longitudinal()`](https://pdvalencia.github.io/mixtureEM/reference/compare_longitudinal.md)
and the other sweeps. The warning names the growth factors and how
little of the outcome's variance they still carry; the zero variances
themselves are not estimates. `random_effects = "none"` (or
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md))
fits that model directly. Only when the class's whole covariance closes
too (a residual variance shrinking with the growth factors') is the
finding a collapse, as above.

## A residual variance below zero

The likelihood needs only each class's covariance of the outcomes to be
positive definite, not each piece it is built from, so a residual
variance may be estimated below zero while the fit stays a valid
maximum. A variance below zero has no reading as a variance, though; it
usually means the outcome is measured with almost no error beyond what
the model explains. Two common remedies, each a row of `fix`: fix it at
zero (`parameter = "residual_variance"`, the occasion as `item`,
`value = 0`), or hold it equal to the same outcome's residual variance
at other occasions by giving those rows a shared `label`. Compare the
result on BIC.

## A growth-factor covariance outside its range

The same holds for the growth factors: the likelihood depends on their
covariance only through each class's covariance of the outcomes, so a
negative variance or a correlation beyond +/-1 can be a valid maximum.
The log-likelihood, BIC and the other estimates are reported as
estimated, with no bound applied and no parameter dropped from the
count; only the impossible value itself should not be read. A negative
variance is consistent with one that is truly zero, and the model
without that random effect is the matching one; the warning names it. A
correlation beyond +/-1 between two factors whose variances are positive
says they vary together, so a model with one random effect fewer may fit
as well. Under a covariance held equal across classes either can also
mean the classes' covariances differ, which `psi = "free"` estimates.

## Binary growth factors at the edge of their range

With `family = "binomial"` the growth-factor covariance is estimated in
a form that cannot leave its range, but it can reach the edge: a
variance at zero, or two growth factors correlated at exactly +1 or -1.
A class there varies along fewer directions than the model gives it.
Five or so answers of 0 and 1 say little about how much people differ in
their slopes, so this is common and need not mean anything is wrong: it
is a valid maximum, and the printout notes it rather than warning. It
does mean the class's covariance is held at a boundary, so a smaller
model (the variance dropped, `random_effects = "intercept"`, or held at
zero in that class with `fix`) may fit as well; compare the two on BIC.

## A residual covariance that is not positive definite

Residual covariances requested through `residual_covariances` can
together leave the residual covariance outside the positive definite
range while every class's covariance of the outcomes stays inside it. It
usually means a residual correlation is close to +/-1 or that a
covariance is not needed; compare the fit without it on BIC.

## See also

[`fit_gmm()`](https://pdvalencia.github.io/mixtureEM/reference/fit_gmm.md),
[`fit_lcga()`](https://pdvalencia.github.io/mixtureEM/reference/fit_lcga.md)
