# Prepare the bundled `political_action` dataset: five indices of political
# orientation from the United States sample (1974) of the Political Action
# Study (Barnes & Kaase, 1979), as printed by Hagenaars (2002), Table 1.
#
# A system responsiveness, C repression potential, D protest approval, E
# conventional participation: 1 low, 2 medium, 3 high. B ideological level:
# 1 (near) ideologue, 2 non-ideologue. Hagenaars' note: the few missing
# scores were assigned to substantive categories. Cells in the order A B C D
# E, last index fastest. B is recoded to 1 = ideologue, 0 = not.

counts <- c(
   0,  0,  0,  0,  3,  1,  3,  4,  7,  0,  1,  1,  3,  7,  6,  0,  2,  3,
   3,  1,  1,  0,  4,  1,  0,  2,  0,  8,  3,  2, 12, 13,  5, 18, 12, 13,
  24,  5,  3, 19, 15,  9,  3,  7,  8, 32, 14,  8, 25, 16, 10,  3,  4,  1,
   0,  2,  1,  4,  7,  9,  2,  6, 15,  1,  4,  1,  4,  8,  3,  1,  5,  1,
   3,  2,  2,  1,  6,  4,  0,  3,  1,  9,  3,  2, 23, 29, 14, 17, 23, 12,
  20,  5,  2, 38, 31, 17,  9, 15,  7, 57, 41, 20, 38, 29, 24,  6,  3,  4,
   0,  2,  1,  2,  9, 20,  3,  4, 15,  0,  1,  4,  2,  6, 19,  3,  6,  4,
   2,  3,  6,  1,  9, 15,  1,  4,  2,  2,  4,  2, 17, 16, 16,  7, 12, 19,
   7, 10,  5, 15, 30, 31,  6, 16,  9,  8, 19, 15, 21, 27, 26,  5,  7,  2)
stopifnot(length(counts) == 162, sum(counts) == 1437)

cells <- expand.grid(E = 1:3, D = 1:3, C = 1:3, B = 1:2, A = 1:3)[, 5:1]
rows <- rep(seq_len(nrow(cells)), counts)
political_action <- data.frame(
  responsiveness = cells$A[rows],
  ideologue      = 2L - cells$B[rows],
  repression     = cells$C[rows],
  protest        = cells$D[rows],
  participation  = cells$E[rows]
)
political_action[] <- lapply(political_action, as.integer)
stopifnot(nrow(political_action) == 1437)

save(political_action, file = "data/political_action.rda", compress = "xz")
