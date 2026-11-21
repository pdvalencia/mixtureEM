# ==============================================================================
# Bundled example datasets
# ==============================================================================

#' Youth Risk Behavior Survey, 2005 (national public-use file)
#'
#' Twelve dichotomous health-risk-behavior items for U.S. high school
#' students, reproducing the empirical illustration used throughout Collins &
#' Lanza (2010), \emph{Latent Class and Latent Transition Analysis}
#' (sections 1.8.1.2, 2.4, 4.6.4 and 5.12.2). The items are CDC's own
#' precomputed dichotomous recodes (the `QN*` variables in the CDC file), so
#' they match CDC's and Collins & Lanza's coding exactly. `grade` is included
#' to reproduce the multiple-group analysis in sec. 5.12.2; `weight`, `psu`
#' and `stratum` reproduce the complex sample design and can be passed to
#' [`fit_mixture()`]'s `weights=`, `cluster=` and `strata=` arguments.
#'
#' @format A data frame with 13,840 rows (respondents) and 17 columns. This is
#'   Collins & Lanza's analysis sample: cases missing on `grade`, and the
#'   cases missing on every indicator, are dropped from the raw CDC file's
#'   13,917 records.
#' \describe{
#'   \item{grade}{Factor, grade in school: `"9"`, `"10"`, `"11"`, `"12"`.}
#'   \item{sex}{Factor: `"Female"`, `"Male"`.}
#'   \item{smoked_before_13}{Smoked a whole cigarette before age 13 (0/1).}
#'   \item{smoked_daily_30d}{Smoked cigarettes daily for 30 days (0/1).}
#'   \item{drove_drinking}{Drove after drinking alcohol, past 30 days (0/1).}
#'   \item{first_drink_before_13}{Had a first drink of alcohol before age 13
#'     (0/1).}
#'   \item{binge_drink_30d}{Had 5 or more drinks in a row, past 30 days
#'     (0/1).}
#'   \item{marijuana_before_13}{Tried marijuana before age 13 (0/1).}
#'   \item{cocaine_ever}{Used cocaine, ever (0/1).}
#'   \item{glue_ever}{Sniffed glue or inhalants, ever (0/1).}
#'   \item{meth_ever}{Used methamphetamines, ever (0/1).}
#'   \item{ecstasy_ever}{Used ecstasy, ever (0/1).}
#'   \item{sex_before_13}{Had sexual intercourse before age 13 (0/1).}
#'   \item{sex_4plus_partners}{Had sexual intercourse with four or more
#'     people, ever (0/1).}
#'   \item{weight}{Analysis (sampling) weight.}
#'   \item{psu}{Primary sampling unit identifier.}
#'   \item{stratum}{Sampling stratum identifier.}
#' }
#'
#' @source Centers for Disease Control and Prevention (2006). Youth Risk
#'   Behavior Survey, 2005 national public-use data set. Downloaded from
#'   \url{https://ftp.cdc.gov/pub/data/yrbs/2005/}. YRBS national data are
#'   produced by a U.S. federal agency and are in the public domain (17
#'   U.S.C. sec. 105); no permission is required to use or redistribute them.
#'   See `data-raw/yrbs2005.R` for the exact recoding script.
#'
#' @references Collins, L. M., & Lanza, S. T. (2010). \emph{Latent Class and
#'   Latent Transition Analysis: With Applications in the Social,
#'   Behavioral, and Health Sciences}. Wiley. Table 2.6 reports the marginal
#'   "Yes" proportions this recoding was checked against.
"yrbs2005"

#' Infidelity behavior patterns in Peruvian young adults
#'
#' Sixteen binary indicators from the Multidimensional Infidelity
#' Inventory-S (MII-S; Romero-Palencia et al. 2007) plus six sociodemographic
#' variables, from a latent class analysis of infidelity-related thoughts and
#' behaviors in a sample of 400 Peruvian young adults. Reproduces the
#' four-class solution (infidelity, sexual desire, affective interest,
#' fidelity) of Ventura-Leon et al. (2025). The original paper related
#' classes to covariates by assigning each respondent to their most likely
#' class and then running chi-square/ANOVA tests on the observed class
#' labels -- a classify-and-analyze approach that ignores classification
#' uncertainty. `fit_mixture()`'s `predictors=` argument with `n_steps = 3`
#' and ML bias correction is used instead in the package vignette, which
#' accounts for that uncertainty when testing the same covariates (sex, age,
#' sexual orientation, relationship duration).
#'
#' @format A data frame with 400 rows (respondents) and 22 columns:
#' \describe{
#'   \item{sex}{Factor: `"Male"`, `"Female"`.}
#'   \item{age}{Age in years.}
#'   \item{birthplace}{Factor: `"Lima"`, `"Outside Lima"`.}
#'   \item{sexual_orientation}{Factor: `"Heterosexual"`, `"Not
#'     heterosexual"`.}
#'   \item{relationship_duration}{Factor: `"Short"`, `"Long"`, dichotomized
#'     at the sample median (50 months), per the original study.}
#'   \item{relationship_type}{Factor: `"Married"`, `"Cohabiting"`, `"In
#'     love"`, `"Engaged"`, `"Dating"`.}
#'   \item{flirting}{"I have flirted with other people besides my partner."
#'     (0/1)}
#'   \item{romantic_partners}{"I have had another romantic partner(s)."
#'     (0/1)}
#'   \item{emotional_bond}{"I have formed an emotional bond with someone
#'     else besides my partner." (0/1)}
#'   \item{romantic_involvement}{"I have been romantically involved with
#'     another person/other people." (0/1)}
#'   \item{loved_another}{"I have loved another person(s) besides my
#'     partner." (0/1)}
#'   \item{in_love}{"I have fallen in love with someone else besides my
#'     partner." (0/1)}
#'   \item{thoughts}{"I have thought about someone else besides my partner."
#'     (0/1)}
#'   \item{interest}{"I have been interested in another person(s) besides my
#'     partner." (0/1)}
#'   \item{sexual_relations}{"I have had sexual relations with another
#'     person/other people besides my partner." (0/1)}
#'   \item{sexual_contact}{"I have had sexual contact with someone else
#'     besides my partner." (0/1)}
#'   \item{desired_relations}{"I have desired to have sexual relations with
#'     another person(s) besides my partner." (0/1)}
#'   \item{desired_contact}{"I have desired to have sexual contact with
#'     another person(s) besides my partner." (0/1)}
#'   \item{sexual_fantasies}{"I have wanted to fulfill my sexual fantasies
#'     with someone else besides my partner." (0/1)}
#'   \item{attraction}{"I have felt attracted to another person(s) besides
#'     my partner." (0/1)}
#'   \item{had_sex}{"I have had sex with another person/other people besides
#'     my partner." (0/1)}
#'   \item{desired_sex}{"I have desired to have sex with another person(s)
#'     besides my partner." (0/1)}
#' }
#'
#' @source OSF repository \url{https://osf.io/8csr9/}. The OSF project has no
#'   license flag set; Pablo D. Valencia, a co-author of the source paper and
#'   of this package, has authorized bundling this dataset in mixtureEM on
#'   behalf of the author team. See `data-raw/ventura_leon.R` for the exact
#'   recoding script.
#'
#' @references Ventura-Leon, J., Reyes, A., Valencia, P. D., Tocto-Munoz, S.,
#'   Gamboa-Melgar, G., Ruiz-Castro, J., & Lino-Cruz, C. (2025). Exploring
#'   infidelity behavior patterns in a sample of Peruvian young adults: A
#'   latent class analysis. \emph{Journal of Marital and Family Therapy},
#'   \emph{51}, e70066. \doi{10.1111/jmft.70066}. Tables 1-4 report the
#'   sociodemographic, item-response and covariate numbers this recoding and
#'   the package vignette are checked against.
"ventura_leon"

#' Simulated bystander intervention data (Liang & Park, Study 2 analogue)
#'
#' @description
#' **Synthetic data.** This dataset contains no real participant responses. It
#' is drawn from the estimated parameters of the published three-class latent
#' profile solution in Liang and Park's Study 2, so that the analysis can be
#' taught reproducibly. The authors' original data are not redistributed here.
#'
#' Five bystander-action indicators define three profiles: a *supportive-only*
#' profile (high emotional support, low everything else), a *disengaged*
#' profile (uniformly low), and a *broad responder* profile (uniformly high).
#'
#' @format A data frame with 300 rows and 19 variables:
#' \describe{
#'   \item{id}{Row identifier.}
#'   \item{age}{Age in years (18-70).}
#'   \item{male}{Sex, 0 = female, 1 = male. 3 values missing.}
#'   \item{org_intolerance_sh}{Organizational intolerance of sexual harassment
#'     (OITSH): perceived likelihood that the organization would respond to a
#'     harassment incident, 1-5, mean of 3 items.}
#'   \item{masc_job_context}{Masculine job-gender context: perceived percentage
#'     of males in the respondent's work unit and among their supervisors,
#'     0-1 slider.}
#'   \item{sh_experience}{Prior sexual-harassment experience, 1-4, mean of 28
#'     items. 1 missing.}
#'   \item{anger}{Anger at the harassment incident, 1-5, mean of 3 items.}
#'   \item{empathy}{Empathy for the target, 1-5, mean of 3 items.}
#'   \item{curb_expectancy}{Expectancy that sexual harassment can be curbed,
#'     1-5, mean of 4 items.}
#'   \item{confront}{LPA indicator: direct confrontation of the harasser, 1-5.}
#'   \item{distract}{LPA indicator: distraction or interruption, 1-5.}
#'   \item{support}{LPA indicator: emotional support to the target, 1-5.}
#'   \item{report}{LPA indicator: reporting to an authority, 1-5.}
#'   \item{discuss}{LPA indicator: speaking with the target afterwards, 1-5.}
#'   \item{harasser_aggression}{Distal outcome (BCH): the harasser's aggression
#'     toward the bystander after the intervention, single item, 1-5.}
#'   \item{target_gratitude}{Distal outcome (BCH): the target's gratitude
#'     toward the bystander after the intervention, single item, 1-5.
#'     1 missing.}
#'   \item{third_party_elevation}{Distal outcome (BCH): other third parties'
#'     moral elevation in response to the bystander's action, 1-5, mean of 4
#'     items. 1 missing.}
#'   \item{class_true}{Generating profile (1, 2, 3). Present only because the
#'     data are simulated; no real dataset would carry this.}
#'   \item{boundary}{\code{TRUE} for cases drawn from a blend of two profiles
#'     rather than one. These are the genuinely ambiguous respondents that give
#'     the data a realistic entropy; also a synthetic-only column.}
#' }
#'
#' @section Interpretation warning:
#' Fit statistics, standard errors, and p-values computed on this dataset
#' describe the simulation, not the original study. Do not cite them as
#' empirical findings about bystander intervention. Cite the paper for the
#' substantive results and this package for the simulated data.
#'
#' @section Known departures from the original:
#' A fraction of cases (flagged by \code{boundary}) are drawn from a blend of
#' two profiles, so the indicator block is deliberately not generated exactly
#' from the three-class model -- this is what gives the data a realistic
#' entropy instead of the artificially sharp separation you get by simulating
#' from a correctly specified model. Covariate-to-class logits are approximate
#' rather than exact; the indicators are independent of the covariates and
#' outcomes within class; item-level variables are not simulated. See
#' \code{vignette("liang_park_lpa")}.
#'
#' @source Simulated from the estimated three-class solution reported in
#'   Liang, Y., & Park, Y. (2025). A spectrum of bystander actions: Latent
#'   profile analysis of sexual harassment intervention behavior at work.
#'   \emph{Journal of Applied Psychology}. Advance online publication.
#'   \doi{10.1037/apl0001280}. The generator and the full generating-parameter
#'   tables are not distributed with the package.
#'
#' @examples
#' data(liang_park_sim)
#'
#' # The three profiles
#' aggregate(
#'   cbind(confront, distract, support, report, discuss) ~ class_true,
#'   data = liang_park_sim, FUN = mean
#' )
#'
#' \donttest{
#' # Blind recovery: free means, equal diagonal variances (as fitted originally)
#' ind <- c("confront", "distract", "support", "report", "discuss")
#' fit <- fit_mixture(liang_park_sim[, ind], n_classes = 3,
#'                    measurement = "continuous", n_init = 10)
#' table(class_assignments(fit), liang_park_sim$class_true)
#' }
"liang_park_sim"

#' Reading proficiency from kindergarten to first grade (ECLS-K)
#'
#' Five binary reading-proficiency indicators measured on the same 3,575
#' children at four occasions -- the fall and spring of kindergarten and the
#' fall and spring of first grade -- from the Early Childhood Longitudinal
#' Study, Kindergarten Class of 1998-99 (ECLS-K), together with a household
#' poverty indicator. The five indicators mark mastery of successive reading
#' skills, which is what makes the data a textbook case for a
#' stage-sequential latent transition analysis (Kaplan, 2008): the latent
#' statuses are stages of learning to read, and children are expected to move
#' forward through them. Used in `vignette("lta")` and
#' `vignette("rilta")`.
#'
#' @format A data frame with 3,575 rows (children) and 21 columns. The
#'   indicator columns are in the wide, occasion-major layout
#'   [`fit_lta()`] reads by default: the five items at `t1`, then the five at
#'   `t2`, and so on.
#' \describe{
#'   \item{poverty}{Household below the U.S. census poverty threshold (0/1;
#'     19% are 1).}
#'   \item{letters_t1, letters_t2, letters_t3, letters_t4}{Letter recognition
#'     mastered (0/1).}
#'   \item{beginning_t1, beginning_t2, beginning_t3, beginning_t4}{Beginning
#'     sounds mastered (0/1).}
#'   \item{ending_t1, ending_t2, ending_t3, ending_t4}{Ending sounds mastered
#'     (0/1).}
#'   \item{sight_t1, sight_t2, sight_t3, sight_t4}{Sight words mastered (0/1).}
#'   \item{context_t1, context_t2, context_t3, context_t4}{Words in context
#'     mastered (0/1).}
#' }
#' Occasions: `t1` = fall of kindergarten, `t2` = spring of kindergarten,
#' `t3` = fall of first grade, `t4` = spring of first grade. There are no
#' missing values.
#'
#' @source U.S. Department of Education, National Center for Education
#'   Statistics. Early Childhood Longitudinal Study, Kindergarten Class of
#'   1998-99, kindergarten-first grade public-use child file.
#'   \url{https://nces.ed.gov/ecls/dataproducts.asp}. ECLS-K public-use data
#'   are produced by a U.S. federal agency and are in the public domain (17
#'   U.S.C. sec. 105); no permission is required to use or redistribute them.
#'   The analytic extract shipped here defines the indicators as in Kaplan
#'   (2008); see `data-raw/ecls_reading.R`.
#'
#' @references Kaplan, D. (2008). An overview of Markov chain methods for the
#'   study of stage-sequential developmental processes. \emph{Developmental
#'   Psychology}, \emph{44}(2), 457-467. \doi{10.1037/0012-1649.44.2.457}
#'
#' @examples
#' data(ecls_reading)
#' # Mastery rises from occasion to occasion, and in the order of the skills
#' round(colMeans(ecls_reading[, -1]), 2)
"ecls_reading"

#' Coleman's "leading crowd" panel: high-school boys asked twice
#'
#' The answers of 3,398 high-school boys to the same two questions in
#' October 1957 and again in May 1958 (Coleman, 1964). One question asks
#' whether the boy is a member of the "leading crowd" at his school; the
#' other asks whether he agrees that joining it means going against one's
#' principles. Goodman (1974) used the table to show latent class models
#' with one and with two latent variables, and Hagenaars (1988) to show
#' direct effects between indicators. With four yes/no items it is the
#' smallest real table on which a one-class-variable model fails clearly and
#' a model with two class variables, membership and attitude, fits.
#'
#' @format A data frame with 3,398 rows (boys) and 4 columns, each coded 1 =
#'   yes, 0 = no:
#' \describe{
#'   \item{member_1957}{Is a member of the leading crowd (October 1957).}
#'   \item{principles_1957}{Agrees that "if a fellow wants to be a part of
#'     the leading crowd around here, he sometimes has to go against his
#'     principles" (October 1957).}
#'   \item{member_1958}{As `member_1957`, May 1958.}
#'   \item{principles_1958}{As `principles_1957`, May 1958.}
#' }
#' There are no missing values. The published table codes the principles
#' item 1 = no, 2 = yes; it is recoded here so that every column counts a
#' "yes".
#'
#' @section Published fits:
#' Rebuilt from the published counts, the table reproduces them: one latent
#' variable with two classes gives \eqn{L^2} = 249.50 and \eqn{X^2} = 251.17
#' on 6 df; two two-class latent variables, membership measured by the two
#' `member_*` items and attitude by the two `principles_*` items, give
#' \eqn{L^2} = 1.27 on 4 df (Hagenaars, 1988, Tables 1 and 3), both with
#' the priors switched off.
#'
#' @source Coleman, J. S. (1964). \emph{Introduction to Mathematical
#'   Sociology}. Free Press. Table 5.12, boys only, as printed in Hagenaars
#'   (1988), Table 1. See `data-raw/leading_crowd.R`.
#'
#' @references Goodman, L. A. (1974). The analysis of systems of qualitative
#'   variables when some of the variables are unobservable. Part I: A
#'   modified latent structure approach. \emph{American Journal of
#'   Sociology}, \emph{79}(5), 1179-1259. \doi{10.1086/225676}
#'
#'   Hagenaars, J. A. (1988). Latent structure models with direct effects
#'   between indicators: Local dependence models. \emph{Sociological Methods
#'   & Research}, \emph{16}(3), 379-405. \doi{10.1177/0049124188016003002}
#'
#' @examples
#' data(leading_crowd)
#' \donttest{
#' # One class variable does not account for the four answers ...
#' one <- fit_mixture(leading_crowd, n_classes = 2, measurement = "binary",
#'                    random_state = 1, n_cores = 1)
#' absolute_fit(one)
#' # ... two (membership and attitude) do
#' two <- fit_joint_classes(leading_crowd[c("member_1957", "member_1958")],
#'                          leading_crowd[c("principles_1957", "principles_1958")],
#'                          random_state = 1, n_cores = 1)
#' }
"leading_crowd"

#' House building as a political problem: a two-wave Dutch panel
#'
#' The answers of 1,185 Dutch respondents, in November and again in December
#' 1970, to two questions about house building (Hagenaars, 1988). The first
#' was open: which problems should a new government attend to first? It is
#' scored 1 when the respondent named house building. The second came soon
#' after in the same interview. The respondent was given seven coins to
#' divide among ten listed problems as if minister of finance, and it is
#' scored 1 when house building got at least two. The open question and the
#' coin task measure two related latent variables. Answering the open
#' question first can push the coin answer the same way within an
#' interview, which is a classic case of a residual association between two
#' items.
#'
#' @format A data frame with 1,185 rows (respondents) and 4 columns, each
#'   coded 1 = yes, 0 = no:
#' \describe{
#'   \item{open_nov70}{Named house building as an important problem, open
#'     question (November 1970).}
#'   \item{coins_nov70}{Gave house building at least two of seven coins
#'     (November 1970).}
#'   \item{open_dec70}{As `open_nov70`, December 1970.}
#'   \item{coins_dec70}{As `coins_nov70`, December 1970.}
#' }
#' There are no missing values.
#'
#' @section Published fits:
#' Two two-class latent variables, the open question's (`open_*`) and the
#' coin task's (`coins_*`), associated with each other, give \eqn{L^2} =
#' 45.37 on 4 df (Hagenaars, 1988, Table 4). Rebuilt from the published
#' counts, the table reproduces it, with the priors switched off. Hagenaars
#' traces the misfit to the November pair: a direct effect between
#' `open_nov70` and `coins_nov70` brings \eqn{L^2} to 1.67 on 3 df.
#'
#' @source Hagenaars (1988), Table 4, from a seven-wave Dutch panel study.
#'   See `data-raw/house_building.R`.
#'
#' @references Hagenaars, J. A. (1988). Latent structure models with direct
#'   effects between indicators: Local dependence models. \emph{Sociological
#'   Methods & Research}, \emph{16}(3), 379-405.
#'   \doi{10.1177/0049124188016003002}
#'
#' @examples
#' data(house_building)
#' \donttest{
#' fit <- fit_joint_classes(house_building[c("open_nov70", "open_dec70")],
#'                          house_building[c("coins_nov70", "coins_dec70")],
#'                          random_state = 1, n_cores = 1)
#' }
"house_building"

#' Abortion, euthanasia and premarital sex: General Social Survey 1978 and 1983
#'
#' Three attitude items from the 1978 and 1983 General Social Surveys, as
#' analysed by McCutcheon (1987) to ask whether opposition to abortion
#' reflects a conservative sexual morality, "pro-life" values, or both, and
#' whether the answer changed between the two years. Two of the items have
#' more than two categories, and the survey year makes it a two-group table,
#' so it is a compact case for a multiple-group latent class analysis with
#' polytomous items.
#'
#' @format A data frame with 2,762 rows (respondents; 1,373 in 1978 and
#'   1,389 in 1983) and 4 columns:
#' \describe{
#'   \item{year}{Factor, survey year: `"1978"`, `"1983"`.}
#'   \item{abortion}{Whether a woman should be able to obtain a legal
#'     abortion. 1 = not even after rape, 2 = after rape but not for any
#'     reason, 3 = for any reason.}
#'   \item{euthanasia}{"When a person has a disease that cannot be cured, do
#'     you think doctors should be allowed by law to end the patient's life
#'     by some painless means if the patient and his family request it?"
#'     1 = yes, 2 = no.}
#'   \item{premarital}{"If a man and woman have sex relations before
#'     marriage, do you think it is ..." 1 = always wrong, 2 = almost always
#'     wrong, 3 = wrong only sometimes, 4 = not wrong at all.}
#' }
#' `abortion` combines the survey's items on abortion after rape (ABRAPE)
#' and for any reason (ABANY). Following McCutcheon, the ten respondents
#' (five each year) who approved of abortion for any reason but not after
#' rape are dropped, as is anyone missing an item. There are no missing
#' values.
#'
#' @section Published fits:
#' The table built from the survey files equals McCutcheon's Table 1 in
#' every cell. With the classes free to differ between the years, two
#' classes give \eqn{L^2} = 83.17 on 20 df, as printed; three classes give
#' 15.91 on 6 df (printed: 15.96 on 9 df, counting three probabilities
#' estimated at zero as extra degrees of freedom); three classes with the
#' abortion item held equal across the years give 19.90 on 12 df (printed:
#' 19.91 on 15). All are fitted with the priors switched off.
#'
#' @source NORC at the University of Chicago. General Social Survey, 1978
#'   and 1983, \url{https://gss.norc.org/}. Rebuilt from the single-year
#'   public files by `data-raw/abortion_attitudes.R`.
#'
#' @references McCutcheon, A. L. (1987). Sexual morality, pro-life values,
#'   and attitudes toward abortion: A simultaneous latent structure analysis
#'   for 1978-1983. \emph{Sociological Methods & Research}, \emph{16}(2),
#'   256-275. \doi{10.1177/0049124187016002003}
#'
#' @examples
#' data(abortion_attitudes)
#' with(abortion_attitudes, table(abortion, year))
#' \donttest{
#' fit <- fit_mixture(abortion_attitudes[c("abortion", "euthanasia",
#'                                         "premarital")],
#'                    n_classes = 3, measurement = "categorical",
#'                    group = abortion_attitudes$year, n_steps = 1,
#'                    random_state = 1, n_cores = 1)
#' }
"abortion_attitudes"
