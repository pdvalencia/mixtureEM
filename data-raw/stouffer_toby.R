# Prepare the bundled `stouffer_toby` dataset: Stouffer and Toby's (1951)
# role-conflict items, as printed by Dayton and Macready (2002), Table 1, for
# the three forms of the questionnaire. The Ego column is also Goodman's
# (2002) Table 4 and McCutcheon's (2002) Ego's-dilemma table.
#
# Each of three independent groups of 216 students answered four situations
# (A-D) in one form: Ego faces the dilemma, a stranger (Smith) faces it, or
# Ego's close friend faces it. Response coded 1 = particularistic (favours
# the friend), 0 = universalistic (favours the general obligation).
# Cells in the order A B C D, last index fastest.

counts <- cbind(
  ego    = c(42, 23, 6, 25, 6, 24, 7, 38, 1, 4, 1, 6, 2, 9, 2, 20),
  smith  = c(37, 31, 6, 15, 5, 29, 6, 25, 2, 4, 3, 4, 3, 23, 3, 20),
  friend = c(35, 17, 9, 26, 3, 27, 3, 32, 3, 5, 2, 5, 0, 20, 3, 26)
)
stopifnot(all(colSums(counts) == 216))

cells <- expand.grid(D = 0:1, C = 0:1, B = 0:1, A = 0:1)[, 4:1]
one <- function(v) {
  rows <- rep(seq_len(nrow(cells)), counts[, v])
  data.frame(version = v, cells[rows, ], row.names = NULL)
}
stouffer_toby <- do.call(rbind, lapply(colnames(counts), one))
stouffer_toby$version <- factor(stouffer_toby$version,
                                levels = c("ego", "smith", "friend"))
stouffer_toby[c("A", "B", "C", "D")] <- lapply(stouffer_toby[c("A", "B", "C", "D")],
                                               as.integer)
stouffer_toby <- stouffer_toby[c("A", "B", "C", "D", "version")]
rownames(stouffer_toby) <- NULL
stopifnot(nrow(stouffer_toby) == 648,
          sum(rowSums(stouffer_toby[stouffer_toby$version == "ego", 1:4]) == 0) == 42)

save(stouffer_toby, file = "data/stouffer_toby.rda", compress = "xz")
