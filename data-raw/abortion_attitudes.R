# Prepare the bundled `abortion_attitudes` dataset: the General Social Survey
# 1978 and 1983 sample analysed by McCutcheon (1987), rebuilt from the GSS
# public microdata and checked cell by cell against the paper's Table 1.
#
# Source: NORC at the University of Chicago, General Social Survey, 1978 and
# 1983 single-year SPSS files, https://gss.norc.org/ (public; no
# registration required). They are downloaded here rather than stored.
#
# McCutcheon's sample rules (pp. 260-262):
#   * abortion is a composite of ABRAPE ("if she became pregnant as the
#     result of rape") and ABANY ("if the woman wants it for any reason"):
#     1 no abortion (no to rape), 2 for rape only, 3 any reason;
#   * respondents approving "any reason" but opposing abortion after rape are
#     inconsistent and dropped (5 in each year);
#   * euthanasia is LETDIE1 (1 allow, 2 disallow); premarital sex is PREMARSX
#     (1 always wrong .. 4 not wrong at all);
#   * cases missing any of the three are dropped.
# Unweighted, all respondents of the two years.

library(haven)

dir <- file.path(tempdir(), "gss")
dir.create(dir, showWarnings = FALSE)
read_year <- function(y) {
  zip <- file.path(dir, sprintf("%d_spss.zip", y))
  if (!file.exists(zip))
    utils::download.file(sprintf("https://gss.norc.org/documents/spss/%d_spss.zip", y),
                         zip, mode = "wb")
  sav <- utils::unzip(zip, exdir = dir)
  d <- read_sav(sav[grepl("[.]sav$", sav)][1])
  names(d) <- tolower(names(d))
  as.data.frame(lapply(d[c("year", "abrape", "abany", "letdie1", "premarsx")],
                       function(z) as.numeric(zap_labels(z))))
}
x <- rbind(read_year(1978), read_year(1983))

both <- !is.na(x$abrape) & !is.na(x$abany)
stopifnot(identical(as.vector(table(x$year[both])), c(1446L, 1464L)))
inconsistent <- both & x$abany == 1 & x$abrape == 2
stopifnot(identical(as.vector(table(x$year[inconsistent])), c(5L, 5L)))

x <- x[stats::complete.cases(x) & !inconsistent, ]
abortion_attitudes <- data.frame(
  year       = factor(x$year, levels = c(1978, 1983)),
  abortion   = as.integer(ifelse(x$abrape == 2, 1, ifelse(x$abany == 2, 2, 3))),
  euthanasia = as.integer(x$letdie1),
  premarital = as.integer(x$premarsx)
)
rownames(abortion_attitudes) <- NULL

# McCutcheon (1987), Table 1: premarital (rows) x abortion (columns), within
# euthanasia allow/disallow, within year.
printed <- c(31,  3, 14,  22, 101, 51,  98, 164, 34, 23,  70, 223,
             91, 24, 15,  32, 124, 38,  52,  49, 18, 16,  31,  49,
             37,  6, 19,  28, 109, 49, 121, 164, 28, 24, 111, 241,
             88, 12, 24,  23,  88, 24,  39,  66, 13, 12,  25,  38)
built <- with(abortion_attitudes, table(premarital, abortion, euthanasia, year))
stopifnot(nrow(abortion_attitudes) == 2762,
          identical(as.vector(built), as.integer(printed)))

save(abortion_attitudes, file = "data/abortion_attitudes.rda", compress = "xz")
