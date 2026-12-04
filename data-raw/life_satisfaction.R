# Prepare the bundled `life_satisfaction` dataset: general life satisfaction
# in five waves (3-7) of the German Socio-Economic Panel, dichotomised, as
# printed by Langeheine and van de Pol (2002), Table 1 (observed frequencies
# and the male/female split).
#
# Printed coding: 1 = unsatisfied, 2 = satisfied, at t = 1..5. Recoded here
# to 1 = satisfied, 0 = unsatisfied. Cells in the order t1 .. t5, last index
# fastest.

males   <- c(428, 86, 66, 45, 46, 23, 22, 46, 56, 22, 23, 31, 29, 22, 20, 75,
             109, 53, 27, 56, 37, 41, 18, 98, 73, 53, 30, 84, 49, 65, 81, 512)
females <- c(463, 90, 53, 61, 65, 37, 30, 46, 64, 42, 28, 36, 25, 28, 29, 101,
             128, 54, 41, 51, 43, 34, 33, 102, 63, 42, 34, 103, 50, 100, 91, 554)
total   <- c(891, 176, 119, 106, 111, 60, 52, 92, 120, 64, 51, 67, 54, 50, 49, 176,
             237, 107, 68, 107, 80, 75, 51, 200, 136, 95, 64, 187, 99, 165, 172, 1066)
stopifnot(identical(males + females, total), sum(total) == 5147,
          sum(males) == 2426)

cells <- expand.grid(t5 = 0:1, t4 = 0:1, t3 = 0:1, t2 = 0:1, t1 = 0:1)[, 5:1]
names(cells) <- paste0("satisfied_", 1:5)
build <- function(n, sex) {
  rows <- rep(seq_len(nrow(cells)), n)
  data.frame(cells[rows, ], sex = sex, row.names = NULL)
}
life_satisfaction <- rbind(build(males, "male"), build(females, "female"))
life_satisfaction[1:5] <- lapply(life_satisfaction[1:5], as.integer)
life_satisfaction$sex <- factor(life_satisfaction$sex, levels = c("male", "female"))
rownames(life_satisfaction) <- NULL
# Table 2's marginals: 2,238 unsatisfied at wave 1, 2,627 satisfied at wave 4
stopifnot(nrow(life_satisfaction) == 5147,
          sum(life_satisfaction$satisfied_1 == 0) == 2238,
          sum(life_satisfaction$satisfied_4) == 2627)

save(life_satisfaction, file = "data/life_satisfaction.rda", compress = "xz")
