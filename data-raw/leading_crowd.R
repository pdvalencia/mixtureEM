# Prepare the bundled `leading_crowd` dataset: Coleman's (1964) two-wave
# panel of high-school boys, as printed in Hagenaars (1988), Table 1 (boys
# only), the same table Goodman (1974a) analysed.
#
# Source table (Hagenaars 1988, Table 1; Coleman 1964, Table 5.12):
#   A  Are you a member of the leading crowd?           (Oct 1957) 1 yes, 2 no
#   B  "If a fellow wants to be a part of the leading crowd around here, he
#      sometimes has to go against his principles."     (Oct 1957) 1 no, 2 yes
#   C  as A                                              (May 1958)
#   D  as B                                              (May 1958)
# Cells in the order A B C D, last index fastest. Note that A and B run in
# opposite directions in the paper; here both are recoded so that 1 = "yes".

counts <- c(458, 140, 110,  49, 171, 182,  56,  87,
            184,  75, 531, 281,  85,  97, 338, 554)
stopifnot(sum(counts) == 3398)

cells <- expand.grid(D = 1:2, C = 1:2, B = 1:2, A = 1:2)[, 4:1]
yes_first  <- function(x) as.integer(x == 1L)   # A, C: 1 = yes
yes_second <- function(x) as.integer(x == 2L)   # B, D: 2 = yes

rows <- rep(seq_len(nrow(cells)), counts)
leading_crowd <- data.frame(
  member_1957     = yes_first(cells$A[rows]),
  principles_1957 = yes_second(cells$B[rows]),
  member_1958     = yes_first(cells$C[rows]),
  principles_1958 = yes_second(cells$D[rows])
)
stopifnot(nrow(leading_crowd) == 3398,
          sum(leading_crowd$member_1957) == sum(counts[1:8]))

save(leading_crowd, file = "data/leading_crowd.rda", compress = "xz")
