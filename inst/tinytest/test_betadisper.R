## The coordinatewise median of this triangle is the vertex (0, 0).
## Its spatial median is the interior point where the three rays meet
## at 120 degrees. Doubling the weight of the vertex makes it optimal.
xy <- rbind(c(0, 0), c(1, 0), c(0, 1))
g <- rep(1, 3)
expect_equivalent(as.numeric(vegan:::ordimedian(xy, g)),
                  rep((3 - sqrt(3)) / 6, 2), tolerance = 1e-5)
expect_equivalent(as.numeric(vegan:::ordimedian(xy, g, w = c(2, 1, 1))),
                  c(0, 0))

## Using the triangles' exact spatial medians, four of the twenty
## allocations give an F at least as large as the observed F.
xy <- cbind(c(-4, 1, -2, 3, 1, 7), c(-4, -1, -2, 3, -7, -6))
P <- allPerms(6)
for (units in c(1e-6, 1, 1e6)) {
    m <- betadisper(dist(units * xy), gl(2, 3))
    p <- permutest(m, permutations = P)
    expect_equal(p$tab[1, "Pr(>F)"], 4/20)
}

## Orthogonal real and imaginary axes give one negative PCoA eigenvalue.
x <- c(0, 2, 4, 6, 8)
y <- c(0, 1, 0, 1, 0)
d <- sqrt(dist(x)^2 - dist(y)^2)
group <- factor(c(1, 1, 2, 2, 2))
take <- matrix(c(1, 3, 2, 4, 5), nrow = 1)

## Squared distances from the group means on x minus those on y.
## For the permutation, swap the second and third residual vectors and
## subtract the new group means. A negative squared distance gives zero.
observed <- sqrt(pmax(c(3/4, 3/4, 35/9, -4/9, 35/9), 0))
permuted <- sqrt(pmax(c(35/144, 35/144, -4/81, 275/324, 203/324), 0))
for (bias in c(FALSE, TRUE)) {
    adjust <- if (bias) sqrt(c(2, 2, 3/2, 3/2, 3/2)) else 1
    expect_warning(m <- betadisper(d, group, type = "centroid",
                                   bias.adjust = bias), "negative")
    expect_equivalent(m$distances, observed * adjust)
    p <- permutest(m, permutations = take)
    expect_equivalent(p$perm, anova(lm(I(permuted * adjust) ~ group))[1, "F value"])
}

## Some permutations make all radii equal, giving no group difference.
## Five of the fifteen allocations reach the observed F of four in either unit.
g <- rep(1:2, c(2, 4))
y <- c(3, 1, 3, 3, 3, 2)
P <- allPerms(6)
for (k in c(1, 50)) {
    m <- betadisper(dist(k * y), g)
    p <- permutest(m, permutations = P)
    expect_equivalent(p$statistic, 4)
    expect_equal(p$tab[1, "Pr(>F)"], 5/15)
}

## Constant radii in both groups give zero. Different constants give infinite F.
g <- gl(2, 2)
take <- matrix(c(2, 1, 3, 4), nrow = 1)
for (delta in c(2, 2 + 2e-8, 4)) {
    m <- betadisper(dist(c(0, 2, 10, 10 + delta)), g)
    p <- suppressWarnings(permutest(m, permutations = take, pairwise = TRUE))
    expect_equivalent(unname(p$statistic[1]), if (delta == 2) 0 else Inf)
    expect_equal(p$tab[1, "Pr(>F)"], 1)
}

## If all observations coincide there are no PCoA axes.
for (type in c("median", "centroid")) {
    m <- betadisper(dist(rep(0, 6)), gl(2, 3), type = type)
    p <- permutest(m, permutations = matrix(c(1, 4, 3, 2, 5, 6), 1))
    expect_equivalent(c(p$statistic, p$perm, p$tab[1, "Pr(>F)"]), c(0, 0, 1))
}

## With two groups the permuted pooled t squared is the omnibus F.
y <- c(0, 1, 4, 10, 14, 23)
group <- gl(2, 3)
p <- permutest(betadisper(dist(y), group), pairwise = TRUE,
               permutations = allPerms(6))
expect_equivalent(p$perm[, 2]^2, p$perm[, 1])
expect_equivalent(p$pairwise$permuted, 0.30)
expect_equivalent(p$pairwise$permuted, p$tab[1, "Pr(>F)"])

## Free shuffles in fixed blocks induce free shuffles within the same
## blocks of the selected pair. Exhaustive p is the two-group result.
group <- factor(rep(c("A", "B", "C"), 3))
blocks <- gl(3, 3)
y <- c(0, 10, 11, 1, 14, 32, 4, 23, 38)
keep <- group != "C"
P <- allPerms(9, control = how(blocks = blocks, observed = TRUE))
p <- permutest(betadisper(dist(y), group, type = "centroid"),
               pairwise = TRUE, permutations = P)
pair <- permutest(betadisper(dist(y[keep]), droplevels(group[keep]),
                             type = "centroid"),
                  permutations = allPerms(sum(keep),
                      control = how(blocks = blocks[keep], observed = TRUE)))
expect_true(all(is.finite(p$perm[, "A-B (t)"])))
expect_equivalent(p$pairwise$permuted["A-B"], pair$tab[1, "Pr(>F)"])

## Only cyclic shifts by a multiple of three preserve the A-B subset.
P <- allPerms(9, control = how(within = Within(type = "series"),
                               observed = TRUE))
p <- permutest(betadisper(dist(y), group), pairwise = TRUE, permutations = P)
valid <- apply(P, 1, function(i) all(keep[i[keep]]))
expect_equal(sum(valid), 3L)
expect_equal(is.na(unname(p$perm[, "A-B (t)"])), !valid)

## A supplied matrix needs to preserve the pair. Even a how attribute on
## a plain matrix cannot establish that the exchanges were unrestricted.
y <- c(0, 1, 4, 10, 14, 23, 200, 210, 270)
group <- gl(3, 3, labels = c("A", "B", "C"))
P <- rbind(c(1, 4, 2, 3, 5, 6, 9, 7, 8),
           c(1, 7, 2, 3, 5, 6, 4, 9, 8),
           c(3, 2, 1, 4, 6, 5, 7, 8, 9))
attr(P, "control") <- how()
p <- permutest(betadisper(dist(y), group), pairwise = TRUE, permutations = P)
expect_equivalent(p$perm[1, "A-B (t)"]^2, 25/34)
expect_true(is.na(p$perm[2, "A-B (t)"]))
expect_equivalent(p$pairwise$permuted["A-B"], 2/3)
