# Prepare the bundled `abortion_1982` dataset: four items on legal abortion
# from the 1982 General Social Survey, as analysed by McCutcheon (2002,
# Table 7), rebuilt from the GSS public microdata.
#
# Source: NORC at the University of Chicago, General Social Survey, 1982
# single-year SPSS file, https://gss.norc.org/ (public; no registration
# required). Downloaded here rather than stored.
#
# Items (1 = yes, legal abortion should be possible, 2 = no in the survey):
#   ABSINGLE  if she is not married and does not want to marry the man
#   ABPOOR    if the family has a very low income and cannot afford more children
#   ABANY     if the woman wants it for any reason
#   ABNOMORE  if she is married and does not want any more children
# All respondents of the year who answered all four items (n = 1,659),
# unweighted.

library(haven)

dir <- file.path(tempdir(), "gss")
dir.create(dir, showWarnings = FALSE)
zip <- file.path(dir, "1982_spss.zip")
if (!file.exists(zip))
  utils::download.file("https://gss.norc.org/documents/spss/1982_spss.zip",
                       zip, mode = "wb")
sav <- utils::unzip(zip, exdir = dir)
d <- read_sav(sav[grepl("[.]sav$", sav)][1])
names(d) <- tolower(names(d))
v <- c("absingle", "abpoor", "abany", "abnomore")
x <- as.data.frame(lapply(d[v], function(z) as.numeric(zap_labels(z))))
x <- x[stats::complete.cases(x) & apply(x, 1, function(r) all(r %in% 1:2)), ]

abortion_1982 <- data.frame(
  single  = as.integer(x$absingle == 1),
  poor    = as.integer(x$abpoor == 1),
  any     = as.integer(x$abany == 1),
  no_more = as.integer(x$abnomore == 1)
)
rownames(abortion_1982) <- NULL

# The table, cells in the order single, poor, any, no_more (1 before 0),
# last index fastest.
expected <- c(567, 11, 62, 32, 17, 10, 22, 38, 16, 13, 42, 62, 9, 11, 28, 719)
built <- with(abortion_1982, table(factor(single, 1:0), factor(poor, 1:0),
                                   factor(any, 1:0), factor(no_more, 1:0)))
stopifnot(nrow(abortion_1982) == 1659,
          identical(as.vector(aperm(built, 4:1)), as.integer(expected)))

save(abortion_1982, file = "data/abortion_1982.rda", compress = "xz")
