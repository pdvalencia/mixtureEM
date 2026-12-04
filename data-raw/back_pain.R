# Prepare the bundled `back_pain` dataset: five indicators of graded back
# pain from a mail survey in Luebeck, Germany (Michel et al., 1997), as
# printed by Formann and Kohlmann (2002), Table 3 (observed frequencies,
# 527 respondents aged 25-74 with a current episode of back pain).
#
# Items (1 = present / high, 0 = absent / low), cells in the order I1 .. I5,
# last index fastest:
#   I1 pain intensity high; I2 pain-related disability in daily activities;
#   I3 current episode longer than 3 months; I4 pain in back-related regions
#   (neck, shoulder, hip); I5 pain in other regions (head, face, arms, ...).

counts <- c(38, 18, 44, 74, 5, 6, 11, 28, 10, 10, 5, 36, 2, 3, 0, 15,
            4, 3, 15, 43, 2, 4, 2, 28, 3, 6, 5, 54, 1, 3, 3, 46)
stopifnot(sum(counts) == 527)

cells <- expand.grid(I5 = 0:1, I4 = 0:1, I3 = 0:1, I2 = 0:1, I1 = 0:1)[, 5:1]
rows <- rep(seq_len(nrow(cells)), counts)
back_pain <- data.frame(
  intensity     = cells$I1[rows],
  disability    = cells$I2[rows],
  chronic       = cells$I3[rows],
  back_regions  = cells$I4[rows],
  other_regions = cells$I5[rows]
)
back_pain[] <- lapply(back_pain, as.integer)
# The table's note: item percentages 42.1, 38.3, 30.2, 77.6 and 71.5
stopifnot(nrow(back_pain) == 527,
          identical(round(100 * colMeans(back_pain), 1), c(intensity = 42.1,
            disability = 38.3, chronic = 30.2, back_regions = 77.6, other_regions = 71.5)))

save(back_pain, file = "data/back_pain.rda", compress = "xz")
