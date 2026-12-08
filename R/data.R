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
#' Fifteen further CDC recodes follow the design columns, so that, with
#' `binge_drink_30d`, `sex_before_13` and `sex_4plus_partners`, four of the
#' questionnaire's own domains each have four or five items: violence,
#' sadness and suicide, current substance use, and sexual behaviour. They
#' carry the higher-order example in `vignette("higher_order")`.
#'
#' @format A data frame with 13,840 rows (respondents) and 32 columns. This is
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
#'   \item{carried_weapon_30d}{Carried a weapon, past 30 days (0/1).}
#'   \item{carried_gun_30d}{Carried a gun, past 30 days (0/1).}
#'   \item{fought_12m}{In a physical fight, past 12 months (0/1).}
#'   \item{fight_injury_12m}{Injured in a fight and treated by a doctor or
#'     nurse, past 12 months (0/1).}
#'   \item{fought_school_12m}{In a physical fight on school property, past
#'     12 months (0/1).}
#'   \item{sad_2wks_12m}{Felt sad or hopeless almost every day for two weeks
#'     or more, past 12 months (0/1).}
#'   \item{considered_suicide_12m}{Seriously considered suicide, past 12
#'     months (0/1).}
#'   \item{planned_suicide_12m}{Made a plan for suicide, past 12 months
#'     (0/1).}
#'   \item{attempted_suicide_12m}{Attempted suicide, past 12 months (0/1).}
#'   \item{smoked_30d}{Smoked cigarettes, past 30 days (0/1).}
#'   \item{drank_30d}{Had at least one drink of alcohol, past 30 days (0/1).}
#'   \item{marijuana_30d}{Used marijuana, past 30 days (0/1).}
#'   \item{cocaine_30d}{Used cocaine, past 30 days (0/1).}
#'   \item{had_sex_ever}{Ever had sexual intercourse (0/1).}
#'   \item{sex_current_3m}{Had sexual intercourse with at least one person,
#'     past 3 months (0/1).}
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

#' Role conflict: Stouffer and Toby's four dilemmas, in three versions
#'
#' Four situations in which loyalty to a friend conflicts with a wider
#' social obligation, put to Harvard and Radcliffe students in 1950
#' (Stouffer & Toby, 1951). In each, the answer is either
#' *particularistic* (side with the friend) or *universalistic* (honour the
#' general obligation). Three independent groups of 216 students answered
#' the same four situations in different forms: Ego faces the dilemma, a
#' stranger called Smith faces it, or Ego's close friend faces it. The Ego
#' table is the classic small example of restricted latent class models
#' (Goodman, 1975, 2002; McCutcheon, 2002): classes that always answer the
#' same way, items that behave identically, an item that never errs.
#'
#' @format A data frame with 648 rows (students; 216 per version) and 5
#'   columns:
#' \describe{
#'   \item{A}{A friend riding in Ego's car when Ego hit a pedestrian is
#'     asked to testify that Ego was not speeding. 1 = particularistic, 0 =
#'     universalistic.}
#'   \item{B, C}{A friend who is a drama critic is asked to go easy on a
#'     play Ego has invested in; a friend who is an insurance doctor is
#'     asked to shade doubts in Ego's favour. Coded as `A`. (The two are
#'     named in this order by McCutcheon, 2002, and in the reverse order by
#'     Goodman, 2002; nothing below depends on which is which.)}
#'   \item{D}{A friend on a company's board is asked to pass on secret
#'     information that would save Ego's savings. Coded as `A`.}
#'   \item{version}{Factor, the form the group answered: `"ego"`,
#'     `"smith"`, `"friend"`.}
#' }
#' There are no missing values. The four items run from the situation in
#' which a particularistic answer is least common (`A`) to the one in which
#' it is most common (`D`).
#'
#' @section Published fits:
#' Rebuilt from the published counts, the Ego table reproduces the printed
#' statistics with the priors switched off: two classes give \eqn{L^2} =
#' \eqn{X^2} = 2.72 on 6 df (Goodman, 2002, Table 5a), and the restricted
#' models in `vignette("confirmatory_lca")` give Goodman's (2002) Table 5b
#' and McCutcheon's (2002) Table 5 to the printed decimals.
#'
#' @source Stouffer, S. A., & Toby, J. (1951). Role conflict and
#'   personality. \emph{American Journal of Sociology}, \emph{56}(5),
#'   395-406. \doi{10.1086/220785}. Counts as printed by Dayton & Macready
#'   (2002), Table 1. See `data-raw/stouffer_toby.R`.
#'
#' @references Dayton, C. M., & Macready, G. B. (2002). Use of categorical
#'   and continuous covariates in latent class analysis. In J. A. Hagenaars
#'   & A. L. McCutcheon (Eds.), \emph{Applied Latent Class Analysis} (pp.
#'   213-233). Cambridge University Press.
#'
#'   Goodman, L. A. (1975). A new model for scaling response patterns: An
#'   application of the quasi-independence concept. \emph{Journal of the
#'   American Statistical Association}, \emph{70}(352), 755-768.
#'   \doi{10.1080/01621459.1975.10480299}
#'
#'   Goodman, L. A. (2002). Latent class analysis: The empirical study of
#'   latent types, latent variables, and latent structures. In J. A.
#'   Hagenaars & A. L. McCutcheon (Eds.), \emph{Applied Latent Class
#'   Analysis} (pp. 3-55). Cambridge University Press.
#'
#'   McCutcheon, A. L. (2002). Basic concepts and procedures in single- and
#'   multiple-group latent class analysis. In J. A. Hagenaars & A. L.
#'   McCutcheon (Eds.), \emph{Applied Latent Class Analysis} (pp. 56-88).
#'   Cambridge University Press.
#'
#' @examples
#' data(stouffer_toby)
#' ego <- stouffer_toby[stouffer_toby$version == "ego", c("A", "B", "C", "D")]
#' \donttest{
#' fit <- fit_mixture(ego, n_classes = 2, measurement = "binary",
#'                    bayes_constants = list(categorical = 0, latent = 0),
#'                    random_state = 1, n_cores = 1)
#' absolute_fit(fit)
#'
#' # Dayton & Macready's (2002) scaling model M1** in all three versions:
#' # seven response patterns as classes, one rate of answering 1 against a
#' # class's pattern and one of answering 0 against it, both shared by the
#' # versions, and class sizes equal across versions (G-squared 39.1, 37 df).
#' pat <- rbind(c(0, 0, 0, 0), c(0, 0, 0, 1), c(0, 0, 1, 1), c(0, 1, 0, 1),
#'              c(0, 1, 1, 1), c(1, 1, 0, 1), c(1, 1, 1, 1))
#' cells <- expand.grid(class = 1:7, item = 1:4)
#' scale_rows <- data.frame(parameter = "probability",
#'                          item = c("A", "B", "C", "D")[cells$item],
#'                          class = cells$class,
#'                          label = ifelse(pat[cbind(cells$class, cells$item)] == 1,
#'                                         "omission", "intrusion"))
#' scaling <- fit_mixture(stouffer_toby[, c("A", "B", "C", "D")],
#'                        n_classes = 7, measurement = "binary",
#'                        group = stouffer_toby$version,
#'                        group_effects = "measurement",
#'                        constraints = scale_rows, n_steps = 1,
#'                        bayes_constants = list(categorical = 0, latent = 0),
#'                        random_state = 1, n_cores = 1)
#' measurement_estimates(scaling)
#' absolute_fit(scaling)
#' }
"stouffer_toby"

#' General life satisfaction in five waves of the German Socio-Economic Panel
#'
#' Whether 5,147 respondents of the German Socio-Economic Panel (SOEP) were
#' satisfied with their life in general, at five yearly waves (waves 3 to
#' 7), as analysed by Langeheine and van de Pol (2002). The answer was
#' dichotomised into satisfied and unsatisfied. One question asked five
#' times is a small table (32 response patterns) with a lot of people in
#' it, and it is the book example of how much apparent change over time is
#' measurement error or random answering.
#'
#' @format A data frame with 5,147 rows (respondents; 2,426 men and 2,721
#'   women) and 6 columns:
#' \describe{
#'   \item{satisfied_1}{Satisfied with life in general at the first of the
#'     five waves (SOEP wave 3). 1 = satisfied, 0 = unsatisfied.}
#'   \item{satisfied_2}{As `satisfied_1`, second wave.}
#'   \item{satisfied_3}{As `satisfied_1`, third wave.}
#'   \item{satisfied_4}{As `satisfied_1`, fourth wave.}
#'   \item{satisfied_5}{As `satisfied_1`, fifth wave (SOEP wave 7).}
#'   \item{sex}{Factor, `"male"` or `"female"`.}
#' }
#' There are no missing values. The printed table codes 1 = unsatisfied, 2
#' = satisfied; it is recoded here so that every column counts a
#' "satisfied".
#'
#' @section Published fits:
#' Rebuilt from the published counts, the table reproduces the printed
#' two-class latent class model with the same answer probabilities at every
#' wave: \eqn{L^2} = 414.1 on 28 df (Langeheine & van de Pol, 2002, Table
#' 3), with the priors switched off. `vignette("confirmatory_lca")` writes
#' that model and adds a random-responder class to it.
#'
#' As latent Markov chains, written with [fit_lta()]'s fixed values and the
#' priors off, the table also reproduces the random-response model (three
#' statuses, the third answering at 0.5, stationary transitions): \eqn{L^2}
#' = 112.8 on 21 df, with 0.41 of the panel random at the first wave
#' (Table 7); and the partially latent mover-stayer model (two stayer
#' statuses fixed at 1 and 0 and kept in place by `forbidden_transitions`):
#' \eqn{L^2} = 119.2 on 24 df with stationary transitions, 11.0 on 18 df
#' without (Table 8).
#'
#' @source Langeheine & van de Pol (2002), Table 1 (observed frequencies by
#'   sex), from the German Socio-Economic Panel. See
#'   `data-raw/life_satisfaction.R`.
#'
#' @references Langeheine, R., & van de Pol, F. (2002). Latent Markov
#'   chains. In J. A. Hagenaars & A. L. McCutcheon (Eds.), \emph{Applied
#'   Latent Class Analysis} (pp. 304-341). Cambridge University Press.
#'
#' @examples
#' data(life_satisfaction)
#' colMeans(life_satisfaction[1:5])
"life_satisfaction"

#' Four reasons for a legal abortion: General Social Survey 1982
#'
#' Whether 1,659 respondents to the 1982 General Social Survey thought a
#' woman should be able to obtain a legal abortion in four situations, as
#' analysed by McCutcheon (2002). Two latent classes do not fit these
#' answers, and the table is the book example for classes ordered along one
#' dimension ([fit_mixture()] with `located = TRUE`, and
#' [types_or_continuum()]).
#'
#' @format A data frame with 1,659 rows (respondents) and 4 columns, each
#'   coded 1 = yes, 0 = no:
#' \describe{
#'   \item{single}{If she is not married and does not want to marry the man
#'     (ABSINGLE).}
#'   \item{poor}{If the family has a very low income and cannot afford any
#'     more children (ABPOOR).}
#'   \item{any}{If the woman wants it for any reason (ABANY).}
#'   \item{no_more}{If she is married and does not want any more children
#'     (ABNOMORE).}
#' }
#' Respondents who did not answer all four items are left out. There are no
#' missing values.
#'
#' @section Published fits:
#' Two classes give \eqn{L^2} = 182.13 on 6 df (McCutcheon, 2002, Table 8),
#' with the priors switched off.
#'
#' @source NORC at the University of Chicago. General Social Survey, 1982,
#'   \url{https://gss.norc.org/}. Rebuilt from the single-year public file
#'   by `data-raw/abortion_1982.R`.
#'
#' @references McCutcheon, A. L. (2002). Basic concepts and procedures in
#'   single- and multiple-group latent class analysis. In J. A. Hagenaars &
#'   A. L. McCutcheon (Eds.), \emph{Applied Latent Class Analysis} (pp.
#'   56-88). Cambridge University Press.
#'
#' @examples
#' data(abortion_1982)
#' colMeans(abortion_1982)
"abortion_1982"

#' Graded back pain: five symptoms in a German population survey
#'
#' Five yes/no indicators of back-pain severity reported by 527 respondents
#' (aged 25 to 74, with a current episode of back pain) in a mail survey in
#' Luebeck, Germany (Michel et al., 1997), as analysed by Formann and
#' Kohlmann (2002). The question they asked is the one
#' [types_or_continuum()] answers: are the latent classes kinds of patient,
#' or grades of one underlying severity?
#'
#' @format A data frame with 527 rows (respondents) and 5 columns, each
#'   coded 1 = yes, 0 = no:
#' \describe{
#'   \item{intensity}{Pain intensity is high.}
#'   \item{disability}{Pain-related disability in daily activities.}
#'   \item{chronic}{The current episode has lasted more than three months.}
#'   \item{back_regions}{Pain in back-related regions (neck, shoulder, hip).}
#'   \item{other_regions}{Pain in other regions of the body (head, face,
#'     arms, ...).}
#' }
#' There are no missing values.
#'
#' @section Published fits:
#' Rebuilt from the published counts, the table reproduces the printed
#' statistics with the priors switched off: one, two and three classes give
#' \eqn{L^2} = 199.18, 36.48 and 14.78 and \eqn{X^2} = 256.41, 32.42 and
#' 13.14; three located classes with the middle score estimated give
#' \eqn{L^2} = 26.94, \eqn{X^2} = 22.37 on 18 df, and with one common slope
#' 45.12 and 40.71 on 22 df (Formann & Kohlmann, 2002, Table 4).
#'
#' @source Formann & Kohlmann (2002), Table 3, from the Luebeck back-pain
#'   survey. See `data-raw/back_pain.R`.
#'
#' @references Formann, A. K., & Kohlmann, T. (2002). Three-parameter linear
#'   logistic latent class analysis. In J. A. Hagenaars & A. L. McCutcheon
#'   (Eds.), \emph{Applied Latent Class Analysis} (pp. 183-212). Cambridge
#'   University Press.
#'
#'   Michel, A., Kohlmann, T., & Raspe, H. (1997). The association between
#'   clinical findings on physical examination and self-reported severity in
#'   back pain: Results of a population-based study. \emph{Spine},
#'   \emph{22}(3), 296-303.
#'
#' @examples
#' data(back_pain)
#' colMeans(back_pain)
"back_pain"

#' Political orientations: five indices from the Political Action Study
#'
#' Five indices of political orientation for 1,437 respondents of the
#' United States sample (1974) of the Political Action Study (Barnes &
#' Kaase, 1979), as analysed by Hagenaars (2002). Four indices have three
#' levels and one is yes/no, so the table mixes item types; Hagenaars shows
#' that it needs two latent variables, involvement with the political
#' system and tolerance of protest.
#'
#' @format A data frame with 1,437 rows (respondents) and 5 columns:
#' \describe{
#'   \item{responsiveness}{System responsiveness: agreement with statements
#'     such as "public officials don't care much what people like me
#'     think". 1 = low, 2 = medium, 3 = high on the index.}
#'   \item{ideologue}{Ideological level: 1 = uses left-right ideological
#'     concepts when describing parties ((near) ideologue), 0 = does not.}
#'   \item{repression}{Repression potential: approval of police and
#'     government action against demonstrators. 1 = low, 2 = medium, 3 =
#'     high.}
#'   \item{protest}{Protest approval: approval of seven protest actions,
#'     from signing a petition to occupying buildings. 1 = low, 2 = medium,
#'     3 = high.}
#'   \item{participation}{Conventional participation: how often the
#'     respondent takes part in activities from reading about politics to
#'     attending a political meeting. 1 = low, 2 = medium, 3 = high.}
#' }
#' The few missing scores were assigned to substantive categories in the
#' source, so there are no missing values.
#'
#' @section Published fits:
#' Rebuilt from the published counts, the table reproduces Hagenaars's
#' (2002, Table 2) Model 1 with the priors switched off: two associated
#' latent variables with three classes each, system involvement measured by
#' `responsiveness`, `ideologue` and `participation`, protest tolerance by
#' `repression` and `protest`, gives \eqn{L^2} = 146.56 on 126 df
#' ([fit_joint_classes()], `ideologue` entered as a two-category item).
#'
#' @source Hagenaars (2002), Table 1, from the Political Action Study. See
#'   `data-raw/political_action.R`.
#'
#' @references Barnes, S. H., & Kaase, M. (Eds.) (1979). \emph{Political
#'   Action: Mass Participation in Five Western Democracies}. Sage.
#'
#'   Hagenaars, J. A. (2002). Directed loglinear modeling with latent
#'   variables: Causal models for categorical data with nonsystematic and
#'   systematic measurement errors. In J. A. Hagenaars & A. L. McCutcheon
#'   (Eds.), \emph{Applied Latent Class Analysis} (pp. 234-286). Cambridge
#'   University Press.
#'
#' @examples
#' data(political_action)
#' lapply(political_action, table)
"political_action"
