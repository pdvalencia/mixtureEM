# Prepare the bundled `house_building` dataset: two waves of a Dutch panel
# study (Hagenaars 1978), as printed in Hagenaars (1988), Table 4.
#
# Source table (Hagenaars 1988, Table 4):
#   A  open question: house building named as an important problem a new
#      government should attend to                     (Nov 1970) 1 yes, 2 no
#   B  coin task: at least two of seven coins given to house building
#                                                       (Nov 1970) 1 yes, 2 no
#   C  as A                                             (Dec 1970)
#   D  as B                                             (Dec 1970)
# Cells in the order A B C D, last index fastest.

counts <- c(193,  44,  26,  34, 103,  77,  15,  58,
             58,  16,  32,  48,  84,  54,  60, 283)
stopifnot(sum(counts) == 1185)

cells <- expand.grid(D = 1:2, C = 1:2, B = 1:2, A = 1:2)[, 4:1]
yes <- function(x) as.integer(x == 1L)

rows <- rep(seq_len(nrow(cells)), counts)
house_building <- data.frame(
  open_nov70  = yes(cells$A[rows]),
  coins_nov70 = yes(cells$B[rows]),
  open_dec70  = yes(cells$C[rows]),
  coins_dec70 = yes(cells$D[rows])
)
stopifnot(nrow(house_building) == 1185)

save(house_building, file = "data/house_building.rda", compress = "xz")
