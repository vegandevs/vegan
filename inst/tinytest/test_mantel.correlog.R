### Distance classes in mantel.correlog

## Distances equal to the lowest break point belong to the first class,
## whatever the unit of the coordinates.
xy <- expand.grid(x = 1:4, y = 1:4)
d <- dist(c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8, 9, 7, 9, 3))
m <- mantel.correlog(d, XY = xy, nperm = 9)$mantel.res
m8 <- mantel.correlog(d, XY = 8 * xy, nperm = 9)$mantel.res
expect_equal(sum(m8[, "n.dist"]), 16 * 15)
expect_equal(m8[, c("n.dist", "Mantel.cor")], m[, c("n.dist", "Mantel.cor")])
