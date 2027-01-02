### permutation comparisons for constrained ordination

data(dune, dune.env)

set.seed(4711)
per <- shuffleSet(nrow(dune), 49)

### A one-response RDA comparison reduces to the ordinary partial F test
set.seed(1)
udat <- data.frame(group = factor(rep(LETTERS[1:3], each = 10)),
                   x = rnorm(30))
uy <- with(udat, 2 * (group == "B") + x + rnorm(30))
urda <- rda(uy ~ group + x, data = udat)
ucmp <- ordicomparisons(urda, "group", comparison = "B - A = 0",
                    permutations = 9)
ulm <- lm(uy ~ group + x, data = udat)
expect_equal(ucmp$F, coef(summary(ulm))["groupB", "t value"]^2,
             tolerance = 1e-8,
             info = "one-response RDA comparison matches partial F test")

### The indicator for level B of g and the covariate gB have the same
### column name. Only the indicator changes between A and B.
set.seed(55)
dup.dat <- data.frame(g = factor(rep(LETTERS[1:3], 10)), gB = rnorm(30))
dup.dat$u <- dup.dat$gB
dup.y <- with(dup.dat, 3 * gB + 2 * (g == "C") + rnorm(30))
dup.per <- shuffleSet(30, 99)
dup.ref <- ordicomparisons(rda(dup.y ~ g + u, data = dup.dat), "g", "B - A",
                          permutations = dup.per)
dup.t <- coef(summary(lm(dup.y ~ g + u, data = dup.dat)))["gB", "t value"]
dup.fits <- list(rda(dup.y ~ g + gB, data = dup.dat),
                 rda(dup.y ~ gB + g, data = dup.dat))
dup.L <- list(c(1, 0, 0), c(0, 1, 0))
for (i in seq_along(dup.fits)) {
    fit <- dup.fits[[i]]
    profiles <- ordicontrasts(fit, "g")
    R <- attr(profiles, "profile.matrix")
    expect_identical(colnames(R), colnames(model.matrix(fit)))
    expect_equal(unname(R[2, ] - R[1, ]), dup.L[[i]])
    result <- ordicomparisons(profiles, "B - A", permutations = dup.per)
    expect_equal(result$F, dup.t^2)
    expect_equal(result[["Pr(>F)"]], dup.ref[["Pr(>F)"]])
}

### The same collision can occur in an interaction alone.
dup.dat$z <- rnorm(30)
dup.fit <- rda(dup.y ~ z * g + z:gB, data = dup.dat)
dup.sc <- ordicontrasts(dup.fit, "g", newdata = data.frame(z = 2, gB = 4))
dup.R <- attr(dup.sc, "profile.matrix")
expect_equal(unname(dup.R[, colnames(dup.R) == "z:gB"]),
             cbind(c(0, 2, 0), rep(8, 3)))

### Reorder named columns within a matrix predictor without disturbing
### repeated names in another term. Reject missing or ambiguous columns.
dup.dat$M <- cbind(B = rnorm(30), B = rnorm(30), BX = rnorm(30))
dup.dat$MB <- cbind(Y = rnorm(30), Z = rnorm(30))
dup.fit <- rda(dup.y ~ g + M + MB, data = dup.dat)
dup.nd <- data.frame(M = I(cbind(B = 1:2, B = 3:4, BX = 5:6)),
                     MB = I(cbind(Z = 7:8, Y = 9:10)))
dup.sc <- ordicontrasts(dup.fit, "g", newdata = dup.nd)
expect_equal(unname(attr(dup.sc, "profile.matrix")[1, ]),
             c(0, 0, 1.5, 3.5, 5.5, 9.5, 7.5))
colnames(dup.nd$M) <- c("B", "BX", "B")
expect_error(ordicontrasts(dup.fit, "g", newdata = dup.nd),
             pattern = "cannot match the columns for 'M'")
### Moving column BX of M to column X of MB leaves all names unchanged.
dup.nd <- data.frame(M = I(cbind(B = 1:2, B = 3:4)),
                     MB = I(cbind(X = 5:6, Y = 9:10, Z = 7:8)))
expect_error(ordicontrasts(dup.fit, "g", newdata = dup.nd),
             pattern = "number of columns per term")

### Exact ties must survive a large ratio of fitted to residual inertia.
### The two extreme group allocations each occur (3!)^2 times, including
### the observed ordering. Every permutation within groups is a tie.
tie.dat <- data.frame(g = factor(rep(c("A", "B"), each = 3)))
tie.per <- as.matrix(allPerms(6))
tie.within <- tie.per[rowSums(tie.per[, 1:3] > 3) == 0, , drop = FALSE]
expect_equal(nrow(tie.per), 719L)
expect_equal(nrow(tie.within), 35L)
for (delta in c(200, 500, 1e6)) {
    tie.y <- delta * as.numeric(tie.dat$g) + rep(-1:1, 2)
    tie.D <- dist(tie.y)
    for (tie.fit in list(rda(tie.y ~ g, data = tie.dat),
                         dbrda(tie.D ~ g, data = tie.dat),
                         adonis2(tie.D ~ g, data = tie.dat, return = "model"))) {
        tie.cmp <- ordicomparisons(tie.fit, "g", permutations = tie.per)
        expect_equal(tie.cmp[["Pr(>F)"]], 72/720)
        tie.ano <- anova(tie.fit, permutations = tie.per)
        expect_equal(tie.ano[["Pr(>F)"]][1], 72/720)
        expect_equal(summary(permustats(tie.ano))$p, 72/720)
        tie.restricted <- ordicomparisons(tie.fit, "g", permutations = tie.within)
        expect_equal(tie.restricted[["Pr(>F)"]], 1)
    }
}

### Very small residual chi-square inertia with unequal row masses
tie.Y <- cbind(c(rep(1e6, 3), 99:101), c(99:101, rep(1e6, 3)))
tie.cca <- suppressMessages(cca(tie.Y ~ g, data = tie.dat))
expect_equal(ordicomparisons(tie.cca, "g", permutations = tie.per)[["Pr(>F)"]],
             72/720)

### The residual sum of squares can be tiny relative to the fitted sum
### of squares in a permutation even when the observed F is small.
### Swapping the two observations back gives 1.5e16 between groups
### and 12 within groups, with three residual degrees of freedom.
tie.dat$x <- rep(-1:1, 2)
tie.swap <- c(4L, 2:3, 1L, 5:6)
tie.y <- (1e8 * as.numeric(tie.dat$g) + rep(c(1, -2, 1), 2))[tie.swap]
tie.partial <- rda(tie.y ~ g + Condition(x), data = tie.dat)
tie.tab <- anova(tie.partial, by = "contrast", variable = "g",
                 permutations = rbind(tie.swap, 1:6))
tie.F <- unname(attr(tie.tab, "F.perm")[, 1])
expect_equal(tie.F[1], 1.5e16 / (12 / 3), tolerance = 1e-6)
expect_identical(tie.F[2], tie.tab$F)

### The first permutation is a tie. The second triples residual inertia
### even though its fitted inertia is indistinguishable from the observed.
tie.dat3 <- data.frame(g = factor(rep(LETTERS[1:3], each = 3)))
tie.y3 <- c(1:6, 1e9 + 1:3)
tie.per3 <- rbind(c(3, 2, 1, 6, 5, 4, 9, 8, 7),
                  c(4, 2, 3, 1, 5, 6, 7, 8, 9),
                  c(1, 2, 3, 4, 5, 7, 6, 8, 9))
tie.fit3 <- rda(tie.y3 ~ g, data = tie.dat3)
tie.joint <- ordicomparisons(tie.fit3, "g", joint = TRUE, permutations = tie.per3)
expect_equal(tie.joint[["Pr(>F)"]], 2/4)
tie.test <- permutest(tie.fit3, permutations = tie.per3)
expect_equal(tie.test$den[1:2], c(0.75, 2.25), tolerance = 1e-5)
expect_equal(drop(tie.test$F.perm), 3 * tie.test$num / tie.test$den)
tie.tab <- anova(tie.fit3, by = "contrast", variable = "g", joint = TRUE,
                 permutations = tie.per3)
expect_identical(dim(attr(tie.tab, "F.perm")), c(3L, 1L))
expect_identical(unname(attr(tie.tab, "F.perm")[1, 1]), tie.tab$F)
expect_equal(summary(permustats(tie.tab))$p, 2/4)

### A small fitted axis omitted from the ordination still contributes
### to the observed and permuted test statistics.
tie.multi <- cbind(1e5 * as.numeric(tie.dat3$g) + rep(-1:1, 3),
                   c(1:3, 2:4, 1:3))
tie.db <- dbrda(dist(tie.multi) ~ g, data = tie.dat3)
tie.blocks <- as.matrix(allPerms(9, control = how(blocks = tie.dat3$g)))
expect_true(tie.db$CCA$rank < tie.db$CCA$qrank)
expect_equal(anova(tie.db, permutations = tie.blocks)[["Pr(>F)"]][1], 1)

### The same applies to a small residual axis.
tie.multi <- cbind(500 * as.numeric(tie.dat$g) + rep(-1:1, 2),
                   1e-5 * rep(c(1, -2, 1), 2))
tie.rda <- rda(tie.multi ~ g, data = tie.dat)
expect_equal(tie.rda$CA$rank, 1L)
expect_equal(anova(tie.rda, permutations = tie.per)[["Pr(>F)"]][1], 72/720)

### Permuting within groups leaves both means unchanged. A supplied
### matrix must already respect the restrictions on permutations.
tie.sc <- ordicontrasts(tie.rda, "g")
block <- tie.dat$g
blocked <- how(nperm = 35, blocks = block)
expect_error(ordicomparisons(tie.rda, "g", permutations = tie.per,
                             strata = block), pattern = "strata.*matrix")
expect_error(ordicomparisons(tie.sc, permutations = tie.within,
                             strata = block), pattern = "strata.*matrix")
expect_error(anova(tie.rda, by = "contrast", variable = "g",
                   permutations = tie.per, strata = block), pattern = "strata.*matrix")
expect_error(ordicomparisons(tie.sc, permutations = blocked, strata = block),
             pattern = "strata.*blocks")
expect_error(ordicomparisons(tie.sc, permutations = 35, strata = block[-1]),
             pattern = "one non-missing value")
expect_error(ordicomparisons(tie.sc, permutations = how(blocks = c(1:5, NA))),
             pattern = "one non-missing value")
unused <- factor(block, levels = LETTERS[1:3])
restricted <- suppressMessages(list(
    ordicomparisons(tie.sc, permutations = 35, strata = block),
    ordicomparisons(tie.sc, permutations = how(nperm = 35), strata = unused),
    ordicomparisons(tie.sc, permutations = blocked),
    ordicomparisons(tie.sc, permutations = tie.within)))
for (result in restricted) {
    expect_equal(result$N.Perm, 35L)
    expect_equal(result[["Pr(>F)"]], 1)
}

### A design may contain a matrix of permutations generated earlier.
stored <- how(nperm = 35, all.perms = allPerms(6), make = FALSE)
expect_error(ordicomparisons(tie.sc, permutations = stored, strata = block),
             pattern = "strata.*stored permutations")
conflict <- how(nperm = 35, blocks = block, all.perms = allPerms(6), make = FALSE)
expect_error(ordicomparisons(tie.sc, permutations = conflict),
             pattern = "between blocks")
stored <- how(nperm = 35, blocks = block, make = FALSE,
              all.perms = allPerms(6, control = blocked))
result <- suppressMessages(ordicomparisons(tie.sc, permutations = stored))
expect_equal(result[["Pr(>F)"]], 1)

### Zero permutations give the observed statistics without a p-value.
expect_error(ordicomparisons(tie.sc, permutations = 0.5), pattern = "integer")
expect_error(ordicomparisons(tie.sc, permutations = how(nperm = -1)),
             pattern = "non-negative")
for (design in list(0, how(nperm = 0), tie.per[0, ], how(blocks = 1:6))) {
    observed <- suppressMessages(ordicomparisons(tie.sc, permutations = design,
                                                 adjust = "holm"))
    expect_equal(observed$F, result$F)
    expect_equal(observed$N.Perm, 0L)
    expect_identical(observed[["Pr(>F)"]], NA_real_)
    expect_identical(observed[["Pr(>F).adj"]], NA_real_)
    expect_true(is.null(attr(observed, "rank.loss")))
}
observed.tab <- anova(tie.rda, by = "contrast", variable = "g", permutations = 0)
expect_equal(observed.tab$F, result$F)
expect_identical(observed.tab[["Pr(>F)"]], NA_real_)
expect_match(attr(observed.tab, "heading")[1L], "without permutations")
expect_error(permustats(observed.tab), "no permutation data available")
complete <- suppressMessages(ordicomparisons(tie.sc,
    permutations = how(nperm = 0, complete = TRUE)))
expect_equal(complete$N.Perm, 719L)
expect_equal(complete[["Pr(>F)"]], 72/720)

### Pairwise RDA matches an explicit nested parameterization
mod <- rda(dune ~ Management, data = dune.env)
cmp <- ordicomparisons(mod, "Management", comparison = "HF - BF = 0",
                   permutations = per)

denv <- dune.env
denv$Management_BF_HF <- factor(ifelse(
    denv$Management %in% c("BF", "HF"), "BF_HF",
    as.character(denv$Management)))
denv$BF_vs_HF <- with(denv, ifelse(Management == "BF", -1,
                            ifelse(Management == "HF", 1, 0)))
restricted <- rda(dune ~ Management_BF_HF, data = denv)
full <- rda(dune ~ Management_BF_HF + BF_vs_HF, data = denv)
nested <- anova(restricted, full, permutations = per)
expect_equal(cmp$Inertia, nested[[4L]][2], tolerance = 1e-8,
             info = "comparison inertia matches nested RDA")
expect_equal(cmp$F, nested[[5L]][2], tolerance = 1e-8,
             info = "comparison pseudo-F matches nested RDA")

### Comparisons are invariant to fitted contrast coding
old <- options(contrasts = c("contr.sum", "contr.poly"))
sum.mod <- rda(dune ~ Management, data = dune.env)
options(old)
sum.cmp <- ordicomparisons(sum.mod, "Management", comparison = "HF - BF = 0",
                       permutations = per)
expect_equal(cmp$Inertia, sum.cmp$Inertia, tolerance = 1e-8,
             info = "comparison inertia is coding invariant")
expect_equal(cmp$F, sum.cmp$F, tolerance = 1e-8,
             info = "comparison pseudo-F is coding invariant")

### Profile rows expose the population being compared
profile.mod <- rda(dune ~ Management + A1, data = dune.env)
sc <- ordicontrasts(profile.mod, "Management")
named.sc <- ordicontrasts(profile.mod, variable = "Management")
expect_inherits(sc, "vegan_contrasts")
expect_identical(sc$Profile, named.sc$Profile,
                 info = "named and positional variable arguments agree")
expect_identical(sc$Profile, paste0("b", 1:4))
expect_identical(as.character(sc$Management), levels(dune.env$Management))
expect_true(all(sc$N.reference == nrow(dune)))
expect_false(any(sc$Extrapolated))
expect_identical(attr(sc, "averaged"), "A1")
expect_match(capture.output(print(sc))[4L], "Reference population:")

### Profile identifiers agree with factor-level names
bcmp <- ordicomparisons(sc, comparison = "b2 - b1 = 0", permutations = per)
named.bcmp <- ordicomparisons(profile.mod, "Management",
                          comparison = "HF - BF = 0", permutations = per)
named.arg.bcmp <- ordicomparisons(profile.mod, variable = "Management",
                              comparison = "HF - BF = 0",
                              permutations = per)
expect_equal(named.bcmp$Inertia, bcmp$Inertia, tolerance = 1e-8)
expect_equal(named.bcmp$F, bcmp$F, tolerance = 1e-8)
expect_equal(named.bcmp$F, named.arg.bcmp$F, tolerance = 1e-8)
expect_identical(attr(bcmp, "contrasts"), sc,
                 info = "comparisons retain the profiles defining the test")
expect_identical(rownames(attr(sc, "profile.matrix")), sc$Profile,
                 info = "profile identifiers label the retained design rows")
expect_identical(attr(bcmp, "comparison.matrices")$profiles,
                 attr(sc, "profile.matrix"))
expect_equal(drop(attr(bcmp, "comparison.matrices")$comparisons[[1L]]),
             drop(attr(sc, "profile.matrix")[2L, ] -
                  attr(sc, "profile.matrix")[1L, ]),
             info = "displayed profile rows define the tested difference")

### Explicit and mean-or-mode reference populations
within.sc <- ordicontrasts(profile.mod, "Management",
                                  newdata = data.frame(A1 = 5))
outside.sc <- ordicontrasts(profile.mod, "Management",
                                   newdata = data.frame(A1 = 12.5))
mean.sc <- ordicontrasts(profile.mod, "Management", newdata = "mean")
mean.explicit <- ordicontrasts(profile.mod, "Management",
                                      newdata = data.frame(
                                          A1 = mean(dune.env$A1)))
expect_false(any(within.sc$Extrapolated))
expect_true(all(outside.sc$Extrapolated))
expect_identical(unname(attr(within.sc, "extrapolation")), FALSE)
expect_identical(unname(attr(outside.sc, "extrapolation")), TRUE)

### Extrapolation only concerns fitted numeric predictors
extra.dat <- transform(dune.env, unused = NA_real_, weight = 1)
extra.fit <- rda(dune ~ Management * A1, data = extra.dat)
expect_silent(extra.sc <- ordicontrasts(extra.fit, "Management"))
expect_identical(attr(extra.sc, "extrapolation"), c(A1 = FALSE))
extra.grid <- data.frame(A1 = c(5, 12.5),
                         Moisture = factor(c("1", "4")),
                         unused = c(100, 200), weight = c(2, 3))
expect_silent(extra.by <- ordicontrasts(extra.fit, "Management",
                 by = "Moisture", newdata = extra.grid, wts = "weight"))
expect_identical(extra.by$Extrapolated, rep(c(FALSE, TRUE), each = 4L))
expect_identical(attr(extra.by, "extrapolation"), c(A1 = TRUE))
expect_true(all(mean.sc$N.reference == 1L))
expect_identical(attr(mean.sc, "averaged"), character())
expect_match(attr(mean.sc, "population"), "mean-or-mode reference profile")
expect_equal(attr(mean.sc, "profile.matrix"),
             attr(mean.explicit, "profile.matrix"), tolerance = 1e-8,
             info = "mean profile matches explicit numeric mean")
expect_error(ordicontrasts(mod, "Use"),
             info = "non-model focal variable is rejected")
expect_error(ordicomparisons(sc[1:2, ], permutations = per),
             info = "edited profile table is rejected")

### The name of a wrapper's data argument need not mean the same thing
### in the formula environment. Shifting x leaves its centred values intact.
set.seed(100)
pop <- expand.grid(x = 1:20, g = factor(c("A", "B")))
pop.y <- with(pop, ifelse(g == "B", x - 10.5, 0) + rnorm(40, sd = 2))
pop.alt <- transform(pop, x = x + 10, site = x %% 2, w = x)
pop.wrapper <- function(f, pop) rda(f, data = pop)
pop.wrapped <- pop.wrapper(pop.y ~ g * x, pop.alt)
pop.fit <- rda(pop.y ~ g * x, data = pop.alt)
pop.per <- shuffleSet(40, 99)
pop.ref <- ordicomparisons(pop.fit, "g", permutations = pop.per)
pop.sc <- ordicontrasts(pop.wrapped, "g")
expect_equal(mean(attr(pop.sc, "reference.data")$x), 20.5)
expect_equal(ordicomparisons(pop.sc, permutations = pop.per)$F, pop.ref$F)
expect_identical(attr(pop.sc, "profile.matrix"),
                 attr(ordicontrasts(pop.fit, "g"), "profile.matrix"))
expect_false(any(c("site", "w") %in% names(pop.fit$terminfo$profile.data)))
pop.group <- ordicontrasts(pop.fit, "g", by = "site", wts = "w")
pop.grid <- ordicontrasts(pop.wrapped, "g", by = "site", wts = "w",
                          newdata = pop.alt)
expect_identical(attr(pop.group, "profile.matrix"), attr(pop.grid, "profile.matrix"))
pop.alt$x <- pop.alt$x - 10
expect_equal(ordicomparisons(pop.fit, "g", permutations = pop.per)$F, pop.ref$F)
expect_error(ordicontrasts(pop.fit, "g", by = "site"), pattern = "cannot match")
expect_error(ordicontrasts(pop.fit, "g", wts = "w"), pattern = "cannot match")
rm(pop.alt)
expect_identical(attr(ordicontrasts(pop.fit, "g", newdata = "mean"), "fixed"),
                 "x = 20.5")
expect_true(all(ordicontrasts(pop.fit, "g", newdata = data.frame(x = 10))$Extrapolated))

### A missing predictor must never come from the formula environment.
### Group and weight columns in newdata must not mask external settings.
x <- 10
expect_error(ordicontrasts(pop.fit, "g", newdata = data.frame(z = 1)),
             pattern = "missing predictors in 'newdata': x")
pop$z <- rnorm(40)
k <- 2
pop.scaled <- rda(pop.y ~ g * I(x/k) + Condition(z), data = pop)
pop.nd <- data.frame(x = 1:3, k = 3:5, site = c(1, 1, 2))
pop.w <- ordicontrasts(pop.scaled, "g", newdata = pop.nd, wts = "k")
expect_equal(unname(attr(pop.w, "profile.matrix")[1, "I(x/k)"]),
             weighted.mean(pop.nd$x / k, pop.nd$k))
expect_error(ordicontrasts(pop.scaled, "g", newdata = pop.nd["site"]),
             pattern = "missing predictors in 'newdata': x")
pop.drop <- rda(pop.y ~ . - z, data = pop)
expect_equal(attr(ordicontrasts(pop.drop, "g", newdata = pop.nd), "averaged"), "x")
rm(x, k)

### A directly named external vector is available in the fitted model
### frame. A transformation alone need not preserve its original input.
pop.v <- pop$x
pop.small <- data.frame(g = pop$g, w = pop$x)
pop.bare <- rda(pop.y ~ g * pop.v, data = pop.small)
pop.trans <- rda(pop.y ~ g * scale(pop.v), data = pop.small)
pop.v <- 10
pop.saved <- ordicontrasts(pop.bare, "g", wts = "w")
expect_identical(attr(pop.saved, "reference.data")$pop.v, pop$x)
expect_error(ordicontrasts(pop.trans, "g", newdata = data.frame(pop.v = 20)),
             pattern = "no predictor values were saved")

### Built-in generators, equations, joint tests, and p-value adjustment
pw <- ordicomparisons(mod, "Management", permutations = per, adjust = "holm")
expect_equal(nrow(pw), choose(nlevels(dune.env$Management), 2))
expect_true("Pr(>F).adj" %in% names(pw))
expect_true(all(pw$N.Perm == nrow(per)))
### Supplied permutations must contain each observation exactly once
bad.per <- per
bad.per[1L, 1L] <- bad.per[1L, 2L]
expect_error(ordicomparisons(mod, "Management", permutations = bad.per),
             "must contain each observation once")
expect_inherits(attr(pw, "model"), "rda")

ctrl <- ordicomparisons(mod, "Management", comparison = "trt.vs.ctrl",
                    permutations = per)
ctrl.explicit <- ordicomparisons(mod, "Management", comparison = "trt.vs.ctrl",
                             reference = "BF", permutations = per)
expect_equal(nrow(ctrl), nlevels(dune.env$Management) - 1L)
expect_identical(ctrl$Comparison, ctrl.explicit$Comparison)
expect_equal(ctrl$F, ctrl.explicit$F, tolerance = 1e-8,
             info = "default control is the first fitted factor level")

for (recipe in c("sequential", "consecutive", "reference", "deviation",
                 "effect", "helmert", "poly")) {
    ans <- ordicomparisons(mod, "Management", comparison = recipe,
                       permutations = per)
    expect_true(nrow(ans) >= 3L, info = paste("recipe", recipe, "runs"))
}

custom <- ordicomparisons(mod, "Management",
                      comparison = c("HF - BF = 0",
                                     "(NM + SF) / 2 - BF = 0"),
                      permutations = per)
expect_equal(nrow(custom), 2L)
named <- ordicomparisons(mod, "Management",
                     comparison = c(one = "HF - BF = 0",
                                    two = "NM - BF = 0"),
                     permutations = per)
expect_equal(nrow(named), 2L)
named.list <- ordicomparisons(mod, "Management",
    comparison = list(planned = "sequential", other = "SF - BF"),
    permutations = per)
expect_equal(nrow(named.list), 4L)
expect_true(all(startsWith(named.list$Comparison[1:3], "planned: ")))
expect_identical(named.list$Comparison[4L], "other")
expect_error(ordicomparisons(mod, "Management",
    comparison = c(BF = -1, HF = 1, NM = 0, SF = 0, typo = 1),
    permutations = per), pattern = "match the quantities exactly")
expect_error(ordicomparisons(mod, "Management",
    comparison = "reference", reference = c("BF", "HF"), permutations = per),
    pattern = "must name one")
profile.custom <- ordicomparisons(ordicontrasts(mod, "Management"),
                               comparison = c("b2 - b1 = 0",
                                   "(b3 + b4) / 2 - b1 = 0"),
                               permutations = per)
expect_equal(nrow(profile.custom), 2L)
expect_equal(custom$F, profile.custom$F, tolerance = 1e-8,
             info = "profile and factor-level expressions agree")

general <- ordicomparisons(sc, comparison = "b1 + b2 - b3 - b4 = 0",
                       permutations = per)
expect_equal(nrow(general), 1L)
expect_equal(general$Df, 1L)
joint <- ordicomparisons(mod, "Management", comparison = "trt.vs.ctrl",
                     reference = "BF", joint = TRUE, permutations = per)
expect_equal(nrow(joint), 1L)
expect_equal(joint$Df, 3L)

### A chain of equalities must not become an alternating sum. To test
### equality of all four levels, specify three differences jointly.
for (eq in c("BF = HF = NM = SF", "(BF = HF) - (NM = SF)",
             "BF - HF = 0 = 0", "b1 = b2 = b3 = b4"))
    expect_error(ordicomparisons(sc, eq, joint = TRUE, permutations = per),
                 pattern = "joint = TRUE")
for (eq in c("HF = BF", "HF - BF + 1 = 1", "HF - BF = NM - NM",
             "HF - BF + 1 = 0", "HF - BF = 0 * NM"))
    expect_error(ordicomparisons(mod, "Management", eq, permutations = per),
                 pattern = "zero")
equal <- ordicomparisons(mod, "Management",
    comparison = c("HF - BF", "NM - BF = 0", "(SF - BF) = 0L"),
    joint = TRUE, permutations = per)
expect_equal(equal$Df, 3L)
expect_equal(equal$F, joint$F)
expect_identical(equal[["Pr(>F)"]], joint[["Pr(>F)"]])

### Reading the automatic labels back must recover the same signed
### contrasts. Reversing all the signs would leave F and p unchanged.
helm <- ordicomparisons(mod, "Management", "helmert", permutations = per)
expect_identical(helm$Comparison,
                 c("HF - BF", "2*NM - BF - HF", "3*SF - BF - HF - NM"))
## Rounding the last row to 15 digits makes its weights fail to sum to zero.
label.weights <- rbind(c(-1, -1, 1, 1), c(0.1, 0.2, -0.1, -0.2),
                       (1 + 6e-15) * c(1, 1, -2, 0))
for (spec in list("helmert", "deviation", "poly", label.weights)) {
    generated <- ordicomparisons(mod, "Management", spec, permutations = per)
    parsed <- ordicomparisons(mod, "Management", generated$Comparison,
                              permutations = per)
    expect_equal(attr(parsed, "comparison.matrices")$comparisons,
                 attr(generated, "comparison.matrices")$comparisons,
                 tolerance = 1e-14)
}
zero.row <- ordicomparisons(mod, "Management", rbind(c(0, 0, 0, 0), c(-1, 1, 0, 0)),
                           joint = TRUE, permutations = per)
expect_identical(zero.row$Comparison, "0; HF - BF")

### Equals signs and operators in a level name are part of the name.
for (labs in list(c("A=B", "high dose", "N-M", "10"), c("", "if", "a`b", "="))) {
    label.dat <- dune.env
    levels(label.dat$Management) <- labs
    label.fit <- rda(dune ~ Management, data = label.dat)
    generated <- ordicomparisons(label.fit, "Management", "helmert",
                                 permutations = per)
    parsed <- ordicomparisons(label.fit, "Management",
                              paste(generated$Comparison, "= 0"), permutations = per)
    expect_identical(lapply(attr(parsed, "comparison.matrices")$comparisons, unname),
                     lapply(attr(generated, "comparison.matrices")$comparisons, unname))
    expect_equal(parsed$F, helm$F)
}
expect_error(ordicomparisons(label.fit, "Management", '`if` - `=` = ""',
                             permutations = per), pattern = "zero")

### Interactions, explicit moderator values, and grouped comparisons
set.seed(10)
idat <- expand.grid(trt = factor(c("A", "B", "C")),
                    season = factor(c("spring", "autumn")), rep = 1:4)
Y <- matrix(rpois(nrow(idat) * 5, 5), ncol = 5)
imod <- rda(Y ~ trt * season, data = idat)
iper <- shuffleSet(nrow(idat), 49)
iavg <- ordicomparisons(imod, "trt", permutations = iper)
isc <- ordicontrasts(imod, "trt", by = "season")
wrapped.factor <- rda(Y ~ factor(trt) * season, data = idat)
expect_equal(ordicomparisons(wrapped.factor, "trt", permutations = iper)$F,
             iavg$F)

imean.by <- ordicontrasts(imod, "trt", by = "season",
                                 newdata = "mean")
iat <- ordicomparisons(imod, "trt", newdata = data.frame(
    season = factor(c("spring", "autumn"), levels = levels(idat$season))),
    permutations = iper)
iby <- ordicomparisons(imod, "trt", by = "season", permutations = iper)
iby.sc <- ordicomparisons(isc, comparison = "pairwise", permutations = iper)
idiff <- ordicomparisons(isc, comparison = "(b5 - b4) - (b2 - b1) = 0",
                     permutations = iper)
expect_equal(nrow(iavg), 3L)
expect_equal(nrow(iat), 3L)
expect_equal(nrow(iby), 6L)
expect_true("season" %in% names(iby))
expect_equal(nrow(idiff), 1L)
expect_equal(iby$F, iby.sc$F, tolerance = 1e-8,
             info = "grouped model and profile interfaces agree")
between <- ordicomparisons(isc, "b4 - b1 = 0", permutations = iper)
mixed.spec <- list(within = "pairwise", between = "b4 - b1 = 0")
mixed <- ordicomparisons(isc, mixed.spec, permutations = iper, adjust = "holm")
expect_equal(mixed$F, c(iby.sc$F, between$F))
expect_identical(mixed$season, iby.sc$season[c(seq_len(nrow(iby.sc)), NA_integer_)])
expect_identical(mixed$Comparison,
                 c(paste("within", iby.sc$Comparison, sep = ": "), "between"))
expect_equal(mixed[["Pr(>F).adj"]],
             p.adjust(c(iby.sc[["Pr(>F)"]], between[["Pr(>F)"]]), method = "holm"))
mixed.joint <- ordicomparisons(isc, mixed.spec, permutations = iper, joint = TRUE)
omnibus <- anova(imod, permutations = iper)
expect_equal(mixed.joint$Df, omnibus$Df[1L])
expect_equal(mixed.joint$F, omnibus$F[1L])
mixed.tab <- anova(imod, "trt", mixed.spec, NULL, NULL, "season",
                   by = "contrast", permutations = iper)
expect_equal(mixed.tab$F, mixed$F)
expect_identical(tail(rownames(mixed.tab), 1L), "between")
## In a joint test the label and the rows of the contrast matrix must
## identify each season. The comparison across seasons has no group.
mixed.labels <- c(paste0("within: ", iby$Comparison, " (season = ",
                         iby$season, ")"), "between")
mixed.L <- attr(mixed.joint, "comparison.matrices")$comparisons[[1L]]
expect_identical(rownames(mixed.L), mixed.labels)
expect_identical(mixed.joint$Comparison, paste(mixed.labels, collapse = "; "))
joint.tab <- anova(imod, "trt", mixed.spec, NULL, NULL, "season",
                   by = "contrast", joint = TRUE, adjust = "holm",
                   permutations = iper)
expect_identical(rownames(joint.tab), mixed.joint$Comparison)
expect_identical(colnames(attr(joint.tab, "F.perm")), mixed.joint$Comparison)
expect_identical(joint.tab[["Pr(>F).adj"]], mixed.joint[["Pr(>F)"]])

## In an additive model each treatment contrast is the same in both
## seasons. The last row requests the first contrast by profile number.
add.Y <- Y + 10 * (idat$trt == "B")
add.mod <- rda(add.Y ~ trt + season, data = idat)
add.ref <- ordicomparisons(add.mod, "trt", permutations = iper)
add.spec <- list(within = "pairwise", again = "b2-b1")
add.cmp <- ordicomparisons(add.mod, "trt", add.spec, by = "season",
                           permutations = iper, adjust = "holm")
add.rows <- c(1:3, 1:3, 1L)
add.L <- attr(add.cmp, "comparison.matrices")$comparisons
expect_identical(vegan:::.comparisonIndex(add.L), add.rows)
expect_identical(add.cmp$season, mixed$season)
expect_identical(add.cmp$Comparison,
                 c(paste0("within: ", iby$Comparison), "again"))
expect_equal(add.cmp$F, add.ref$F[add.rows])
expect_equal(add.cmp[["Pr(>F).adj"]],
             p.adjust(add.ref[["Pr(>F)"]][add.rows], "holm"))
interaction.L <- attr(iby, "comparison.matrices")$comparisons
expect_identical(vegan:::.comparisonIndex(interaction.L), seq_len(nrow(iby)))

## Adjacent doubles can have the same decimal representation.
near.L <- list(matrix(c(1, 1), 1), matrix(c(1, 1 + .Machine$double.eps), 1))
expect_identical(vegan:::.comparisonIndex(near.L[c(1, 2, 1)]), c(1L, 2L, 1L))

mixed.nested <- ordicomparisons(isc,
    list(plan = list(within = "pairwise",
                     between = c(b1 = -1, b2 = 0, b3 = 0, b4 = 1, b5 = 0, b6 = 0))),
    permutations = iper)
expect_equal(mixed.nested$F, mixed$F)
expect_identical(mixed.nested$Comparison, paste("plan", mixed$Comparison, sep = ": "))
expect_equal(nrow(isc), 6L)
expect_true(all(isc$N.reference == 12L))
expect_identical(attr(isc, "averaged"), character())
expect_equal(nrow(imean.by), 6L)
expect_true(all(imean.by$N.reference == 1L))
expect_equal(nrow(attr(imean.by, "reference.data")), 2L)

expect_error(ordicontrasts(imod, "trt", by = "season", newdata = data.frame(rep = 1)),
             pattern = "contain all 'by' variables")
expect_error(ordicontrasts(imod, "trt", by = "season",
                           newdata = data.frame(season = c("spring", NA))),
             pattern = "'by' variables must not contain missing values")

## Distinct groups can produce the same label when pasted with dots.
idat.groups <- transform(idat,
    a = ifelse(season == "spring", "x", "x.y"),
    b = ifelse(season == "spring", "y.z", "z"))
imod.groups <- rda(Y ~ trt * season, data = idat.groups)
isc.groups <- ordicontrasts(imod.groups, "trt", by = c("a", "b"))
expect_equal(nrow(isc.groups), 6L)
joint.groups <- ordicomparisons(isc.groups, "B - A", joint = TRUE,
                                permutations = iper)
expect_identical(joint.groups$Comparison,
                 "B - A (a = x, b = y.z); B - A (a = x.y, b = z)")
expect_equal(joint.groups$Df, 2L)
joint.ids <- ordicomparisons(isc.groups, c("b2 - b1", "b5 - b4"),
                             joint = TRUE, permutations = iper)
expect_identical(joint.ids$Comparison, "b2 - b1; b5 - b4")
expect_equal(joint.groups$F, joint.ids$F)

## Model names can also occur in output columns.
idat.names <- transform(idat, Profile = trt, Df = season)
imod.names <- rda(Y ~ Profile * Df, data = idat.names)
isc.names <- ordicontrasts(imod.names, "Profile", by = "Df")
expect_identical(as.character(isc.names$Profile.1), rep(levels(idat$trt), 2L))
iby.names <- ordicomparisons(imod.names, "Profile", by = "Df", permutations = iper)
expect_equal(iby.names$F, iby$F)
expect_identical(iby.names$Df.1, iby$season)

## Keep grouping values separate from the optional adjusted p-values.
idat.adj <- idat
idat.adj[["Pr(>F).adj"]] <- idat$season
for (adj in c("none", "holm")) {
    cmp.adj <- ordicomparisons(imod, "trt", newdata = idat.adj, by = "Pr(>F).adj",
                               adjust = adj, permutations = iper)
    tab.adj <- anova(imod, "trt", "pairwise", NULL, idat.adj, "Pr(>F).adj",
                     by = "contrast", adjust = adj, permutations = iper)
    expect_identical(cmp.adj[["Pr(>F).adj.1"]], iby$season)
    expect_identical(rownames(tab.adj),
                     paste0(iby$Comparison, " (Pr(>F).adj = ", iby$season, ")"))
    expected <- if (adj == "holm") p.adjust(iby[["Pr(>F)"]], "holm") else NULL
    expect_identical(cmp.adj[["Pr(>F).adj"]], expected)
    expect_identical(tab.adj[["Pr(>F).adj"]], expected)
}

ibal <- ordicomparisons(imod, "trt", newdata = "balanced", permutations = iper)
iwgt <- ordicomparisons(imod, "trt", by = "season", wts = seq_len(nrow(idat)),
                    permutations = iper)
fixed <- ordicontrasts(imod, "trt", newdata = data.frame(
    season = factor("spring", levels = levels(idat$season))))
expect_equal(nrow(ibal), 3L)
expect_equal(nrow(iwgt), 6L)
expect_identical(attr(fixed, "fixed"), "season = spring")

## A user column can have the name formerly used for internal indices.
idat.weights <- transform(idat, ..vegan_rowid = rev(seq_len(nrow(idat))))
wts.column <- ordicontrasts(imod, "trt", by = "season",
                          newdata = idat.weights, wts = "..vegan_rowid")
wts.numeric <- ordicontrasts(imod, "trt", by = "season",
                           newdata = idat.weights, wts = idat.weights$..vegan_rowid)
expect_identical(attr(wts.column, "reference.data"), idat.weights)
expect_equal(attr(wts.column, "reference"), attr(wts.numeric, "reference"))

## xlev names the fitted factor expression rather than its raw variable.
idat.term <- transform(idat, habitat = as.character(season))
imod.term <- rda(Y ~ trt * factor(habitat), data = idat.term)
term.cmp <- ordicomparisons(imod.term, "trt",
                          newdata = data.frame(habitat = "spring"),
                          permutations = iper)
expect_equal(term.cmp$F, iby$F[iby$season == "spring"])

### A balanced grid must use the original factor codes, not the numbers
### in the labels. The fitted order also determines the order of groups.
codes.dat <- idat
codes.dat$h <- ordered(as.integer(idat$trt), labels = c("20", "30", "10"))
codes.fit <- rda(Y ~ season * as.numeric(h), data = codes.dat)
codes.grid <- data.frame(h = unique(codes.dat$h))
for (group in list(NULL, "h")) {
    bal <- ordicontrasts(codes.fit, "season", newdata = "balanced", by = group)
    explicit <- ordicontrasts(codes.fit, "season", newdata = codes.grid, by = group)
    expect_identical(attr(bal, "reference.data")$h, codes.grid$h)
    expect_identical(bal$h, explicit$h)
    expect_equal(attr(bal, "profile.matrix"), attr(explicit, "profile.matrix"))
    a <- ordicomparisons(bal, permutations = iper)
    b <- ordicomparisons(explicit, permutations = iper)
    expect_equal(a$F, b$F)
    expect_identical(a[["Pr(>F)"]], b[["Pr(>F)"]])
}

### Removing the first level leaves codes 2 and 3 in the interaction.
### The conditioning factor itself has only two levels after subsetting.
codes.sub <- rda(Y ~ season * I(as.numeric(h) * rep) + Condition(h),
                 data = codes.dat, subset = h != "20")
for (grid in list(NULL, "balanced", "mean", data.frame(h = c("10", "30"), rep = 2.5))) {
    sc.sub <- ordicontrasts(codes.sub, "season", by = "h", newdata = grid)
    expect_identical(sort(unique(as.character(sc.sub$h))), c("10", "30"))
    expect_equal(unname(attr(sc.sub, "profile.matrix")[, "I(as.numeric(h) * rep)"]),
                 ifelse(sc.sub$h == "30", 2, 3) * 2.5)
}

### Relevelling inside the formula gives the same comparisons as doing
### so in the data. A second term can still depend on the original codes.
ref.dat <- transform(idat, trt = relevel(trt, "B"))
ref.fit <- rda(Y ~ trt * season, data = ref.dat)
ref.call <- rda(Y ~ relevel(trt, "B") * season, data = idat)
ref.sc <- ordicontrasts(ref.call, "trt")
expect_identical(as.character(ref.sc$trt), c("B", "A", "C"))
for (recipe in c("reference", "sequential")) {
    a <- ordicomparisons(ref.sc, comparison = recipe, permutations = iper)
    b <- ordicomparisons(ref.fit, "trt", comparison = recipe, permutations = iper)
    expect_identical(a$Comparison, b$Comparison)
    expect_equal(a$F, b$F)
    expect_identical(a[["Pr(>F)"]], b[["Pr(>F)"]])
}
ref.codes <- rda(Y ~ stats::relevel(trt, 2) + as.numeric(trt):rep, data = idat)
ref.at <- ordicontrasts(ref.codes, "trt", newdata = data.frame(rep = 1))
expect_equal(unname(attr(ref.at, "profile.matrix")[, "as.numeric(trt):rep"]),
             c(2, 1, 3))

### The fitted order also resolves ties for the mode. Re-evaluating
### relevel(factor(season), ...) on autumn alone would lose spring.
ref.season <- rda(Y ~ trt * relevel(factor(season), "spring"), data = idat)
season.mode <- ordicontrasts(ref.season, "trt", newdata = "mean")
expect_identical(as.character(attr(season.mode, "reference.data")$season), "spring")
season.bal <- ordicontrasts(ref.season, "trt", newdata = "balanced", by = "season")
expect_identical(as.character(season.bal$season), rep(c("spring", "autumn"), each = 3))

### Only levels retained after subsetting and NA removal can be compared.
ref.sub <- rda(Y ~ factor(trt) * season, data = idat, subset = trt != "C")
expect_identical(levels(ordicontrasts(ref.sub, "trt")$trt), c("A", "B"))
ref.na <- idat
ref.na$rep[ref.na$trt == "B"] <- NA
ref.ord <- rda(Y ~ ordered(trt, levels = c("C", "B", "A")) * rep,
               data = ref.na, na.action = na.omit)
ord.sc <- ordicontrasts(ref.ord, "trt")
expect_true(is.ordered(ord.sc$trt))
expect_identical(levels(ord.sc$trt), c("C", "A"))

### Terms removed from the formula do not determine the reference level.
drop.call <- rda(Y ~ trt + season - relevel(trt, "B") - factor(rep), data = idat)
drop.bare <- rda(Y ~ relevel(trt, "B") + season - trt, data = idat)
expect_identical(levels(ordicontrasts(drop.call, "trt")$trt), c("A", "B", "C"))
expect_identical(levels(ordicontrasts(drop.bare, "trt")$trt), c("B", "A", "C"))

### The same set of labels can refer to different observations.
swapped <- rda(Y ~ factor(trt, labels = c("C", "A", "B")) * season, data = idat)
expect_error(ordicontrasts(swapped, "trt"), pattern = "cannot match 'trt'")
merged <- rda(Y ~ factor(trt, labels = c("A", "A", "C")) * season, data = idat)
expect_error(ordicontrasts(merged, "trt"), pattern = "cannot match 'trt'")
conflict <- rda(Y ~ trt + relevel(trt, "B"):rep + factor(trt):I(rep^2), data = idat)
expect_error(ordicontrasts(conflict, "trt"), pattern = "cannot match 'trt'")
old.ref <- ref.call
attr(old.ref$terminfo$constraint.terms, "factor.terms") <- NULL
expect_error(ordicontrasts(old.ref, "trt"), pattern = "refit the model")

### A mean-or-mode profile uses the modal non-focal factor level
midx <- c(seq_len(nrow(idat)), which(idat$season == "spring")[1:3])
mdat <- idat[midx, , drop = FALSE]
mY <- Y[midx, , drop = FALSE]
mmod <- rda(mY ~ trt * season, data = mdat)
modal.sc <- ordicontrasts(mmod, "trt", newdata = "mean")
modal.explicit <- ordicontrasts(mmod, "trt", newdata = data.frame(
    season = factor("spring", levels = levels(mdat$season))))
expect_identical(as.character(attr(modal.sc, "reference.data")$season),
                 "spring")
expect_equal(attr(modal.sc, "profile.matrix"),
             attr(modal.explicit, "profile.matrix"), tolerance = 1e-8,
             info = "modal factor profile matches explicit profile")
expect_error(ordicontrasts(mmod, "trt", newdata = "median"))

### Reference data reuse the transformations estimated when fitting
set.seed(2026)
tdata <- data.frame(trt = factor(rep(c("A", "B", "C"), each = 20)),
                    x = runif(60, -2, 3),
                    season = factor(rep(c("spring", "autumn"), 30),
                                    levels = c("spring", "autumn")))
tY <- matrix(rnorm(nrow(tdata) * 4), ncol = 4)
tY[, 1] <- tY[, 1] + (tdata$trt == "B") * tdata$x
tY[, 2] <- tY[, 2] + (tdata$trt == "C") * tdata$x^2
tper <- shuffleSet(nrow(tdata), 9)
tgrid <- data.frame(x = c(-1, 0.25, 2),
                    season = factor(c("spring", "autumn", "spring"),
                                    levels = levels(tdata$season)))
tweights <- c(1, 2, 1)

for (transformation in c("poly", "simple", "scale", "numeric", "square")) {
    is.poly <- transformation %in% c("poly", "simple")
    is.scale <- transformation %in% c("scale", "numeric")
    if (is.poly) {
        tbasis <- poly(tdata$x, 2)
        tformula <- if (transformation == "simple")
            tY ~ trt * poly(x, 2, simple = TRUE) + season
        else tY ~ trt * poly(x, 2) + season
    } else if (is.scale) {
        tbasis <- scale(tdata$x)
        tformula <- if (transformation == "numeric")
            tY ~ trt * as.numeric(scale(x)) + season
        else tY ~ trt * scale(x) + season
    } else {
        tbasis <- matrix(tdata$x^2, ncol = 1)
        tformula <- tY ~ trt * I(x^2) + season
    }
    basis.names <- paste0("basis", seq_len(ncol(tbasis)))
    for (j in seq_along(basis.names))
        tdata[[basis.names[j]]] <- tbasis[, j]
    fixed.formula <- reformulate(
        paste0("trt * (", paste(basis.names, collapse = " + "), ") + season"),
        response = "tY")
    transformed.fit <- rda(tformula, data = tdata)
    fixed.fit <- rda(fixed.formula, data = tdata)

    for (population in c("observed", "mean", "balanced", "custom")) {
        if (population == "observed") {
            requested <- fixed.grid <- NULL
            weights <- NULL
        } else {
            if (population == "mean") {
                requested <- "mean"
                values <- data.frame(x = mean(tdata$x),
                                     season = factor("spring",
                                         levels = levels(tdata$season)))
            } else if (population == "balanced") {
                requested <- "balanced"
                values <- data.frame(x = mean(tdata$x),
                                     season = factor(levels(tdata$season),
                                         levels = levels(tdata$season)))
            } else {
                requested <- values <- tgrid
            }
            new.basis <- if (is.poly)
                predict(tbasis, values$x)
            else if (is.scale)
                (matrix(values$x, ncol = 1) - attr(tbasis, "scaled:center")) /
                    attr(tbasis, "scaled:scale")
            else matrix(values$x^2, ncol = 1)
            fixed.grid <- values["season"]
            for (j in seq_along(basis.names))
                fixed.grid[[basis.names[j]]] <- new.basis[, j]
            weights <- if (population == "custom") tweights else NULL
        }
        actual <- ordicomparisons(transformed.fit, "trt",
                     comparison = "B - A = 0", newdata = requested,
                     wts = weights, permutations = tper)
        expected <- ordicomparisons(fixed.fit, "trt",
                       comparison = "B - A = 0", newdata = fixed.grid,
                       wts = weights, permutations = tper)
        expect_equal(actual$Inertia, expected$Inertia, tolerance = 1e-8,
                     info = paste(transformation, population,
                                  "inertia agrees with fixed fitted basis"))
        expect_equal(actual$F, expected$F, tolerance = 1e-8,
                     info = paste(transformation, population,
                                  "F agrees with fixed fitted basis"))
        expect_equal(actual[["Pr(>F)"]], expected[["Pr(>F)"]],
                     info = paste(transformation, population,
                                  "permutations agree with fixed fitted basis"))
    }

    ### Transformations are fitted before subset and missing-data removal
    tmissing <- tdata
    tmissing$season[c(3, 29)] <- NA
    keep <- seq_len(nrow(tmissing)) %% 5 != 0
    selected.fit <- rda(tformula, data = tmissing, subset = keep,
                         na.action = na.omit)
    selected.fixed <- rda(fixed.formula, data = tmissing, subset = keep,
                           na.action = na.omit)
    use <- keep & !is.na(tmissing$season)
    selected.mean <- mean(tmissing$x[use])
    new.basis <- if (is.poly) predict(tbasis, selected.mean)
                 else if (is.scale)
                     matrix((selected.mean - attr(tbasis, "scaled:center")) /
                              attr(tbasis, "scaled:scale"), ncol = 1)
                 else matrix(selected.mean^2, ncol = 1)
    selected.mode <- names(which.max(table(tmissing$season[use])))
    fixed.grid <- data.frame(season = factor(selected.mode,
                                            levels = levels(tdata$season)))
    for (j in seq_along(basis.names))
        fixed.grid[[basis.names[j]]] <- new.basis[, j]
    selected.per <- shuffleSet(sum(use), 9)
    actual <- ordicomparisons(selected.fit, "trt", newdata = "mean",
                 comparison = "B - A = 0", permutations = selected.per)
    expected <- ordicomparisons(selected.fixed, "trt", newdata = fixed.grid,
                   comparison = "B - A = 0", permutations = selected.per)
    expect_equal(actual$Inertia, expected$Inertia, tolerance = 1e-8,
                 info = paste(transformation, "preserves the fitted basis after subset and NA handling"))
    expect_equal(actual$F, expected$F, tolerance = 1e-8)
    expect_equal(actual[["Pr(>F)"]], expected[["Pr(>F)"]])
}

### Wrappers and qualified calls keep the fitted transformation parameters
wrapped.formulas <- list(
    scale = tY ~ trt * I(scale(x, TRUE, TRUE)) + season,
    poly = tY ~ trt * I(poly(x, 2)[, 1]) + season,
    qualified = tY ~ trt * base::scale(x, TRUE, TRUE) + season,
    positional = tY ~ trt * scale(x, TRUE, TRUE) + season)
for (transformation in names(wrapped.formulas)) {
    if (transformation == "poly") {
        tbasis <- poly(tdata$x, 2)
        tdata$fixedbasis <- tbasis[, 1]
        at.mean <- predict(tbasis, mean(tdata$x))[, 1]
    } else {
        tbasis <- scale(tdata$x)
        tdata$fixedbasis <- as.vector(tbasis)
        at.mean <- (mean(tdata$x) - attr(tbasis, "scaled:center")) /
            attr(tbasis, "scaled:scale")
    }
    wrapped.fit <- rda(wrapped.formulas[[transformation]], data = tdata)
    fixed.fit <- rda(tY ~ trt * fixedbasis + season, data = tdata)
    actual <- ordicomparisons(wrapped.fit, "trt", newdata = "mean",
                 comparison = "B - A = 0", permutations = tper)
    expected <- ordicomparisons(fixed.fit, "trt", newdata = data.frame(
                    fixedbasis = as.vector(at.mean),
                    season = factor("spring", levels = levels(tdata$season))),
                    comparison = "B - A = 0", permutations = tper)
    expect_equal(actual$Inertia, expected$Inertia, tolerance = 1e-8,
                 info = paste(transformation, "wrapper retains the fitted basis"))
    expect_equal(actual$F, expected$F, tolerance = 1e-8)
    expect_equal(actual[["Pr(>F)"]], expected[["Pr(>F)"]])
}

### Reuse the evaluated model-frame column for top-level scaling
scale.count <- 0L
count.scale.input <- function(x) {
    scale.count <<- scale.count + 1L
    x
}
counted.fit <- rda(tY ~ trt * scale(count.scale.input(x), FALSE, TRUE) +
                       season, data = tdata)
expect_identical(scale.count, 1L)
uncentred.fit <- rda(tY ~ trt * scale(x, center = FALSE, scale = TRUE) +
                         season, data = tdata)
counted.cmp <- ordicomparisons(counted.fit, "trt", newdata = tgrid,
                               permutations = tper)
uncentred.cmp <- ordicomparisons(uncentred.fit, "trt", newdata = tgrid,
                                 permutations = tper)
expect_equal(counted.cmp$F, uncentred.cmp$F, tolerance = 1e-8)
expect_equal(counted.cmp[["Pr(>F)"]], uncentred.cmp[["Pr(>F)"]])

### Capture nested settings during fitting, without evaluating the input
### again. This also applies when the user requests a plain matrix.
scale.count <- 0L
squared.fit <- rda(tY ~ trt * I(scale(count.scale.input(x))^2), data = tdata)
expect_identical(scale.count, 1L)
simple.fit <- rda(tY ~ trt * I(stats::poly(count.scale.input(x), 2,
                                           simple = TRUE)[, 1]), data = tdata)
expect_identical(scale.count, 2L)

### Looking up a function can run user code too. The temporary fitting
### call should use the function returned by the first lookup.
lookup <- local({
    count <- 0L
    makeActiveBinding("scale", function() {
        count <<- count + 1L
        base::scale
    }, environment())
    fit <- rda(tY ~ trt * I(scale(x)^2), data = tdata)
    fitted.count <- count
    sc <- ordicontrasts(fit, "trt", newdata = tgrid)
    list(fitted = fitted.count, prediction = count - fitted.count, profiles = sc)
})
expect_identical(lookup$fitted, 1L)
expect_identical(lookup$prediction, 1L)
expect_equal(unname(attr(lookup$profiles, "profile.matrix")),
             unname(attr(ordicontrasts(squared.fit, "trt", newdata = tgrid),
                         "profile.matrix")))

### A user function masking scale() can inspect its own call.
masked.name <- local({
    seen <- NULL
    scale <- function(x) {
        seen <<- sys.call()[[1L]]
        x
    }
    rda(tY ~ trt * I(scale(x)^2), data = tdata)
    seen
})
expect_identical(masked.name, quote(scale))

centre.flag <- FALSE
nested.fit <- rda(tY ~ trt * scale(scale(x), center = centre.flag), data = tdata)
polym.fit <- rda(tY ~ trt * polym(x, degree = 2), data = tdata)
for (fit in list(squared.fit, simple.fit, nested.fit, polym.fit)) {
    ## At one observed x, each interaction equals its fitted value for
    ## that treatment. Use the original model matrix as an independent check.
    mm <- model.matrix(delete.response(terms(fit)), tdata)[, -1, drop = FALSE]
    take <- c(1L, 21L, 41L)
    for (j in seq_along(take)) {
        sc1 <- ordicontrasts(fit, "trt", newdata = tdata[take[j], "x", drop = FALSE])
        expect_equal(unname(attr(sc1, "profile.matrix")[j, ]), unname(mm[take[j], ]))
    }
}

### A single value for a second predictor must not be used as the degree.
multi.dat <- transform(tdata, z = sin(x))
multi.fit <- rda(tY ~ trt * poly(x, z, degree = 2), data = multi.dat)
multi.mm <- model.matrix(~ trt * poly(x, z, degree = 2), multi.dat)
multi.sc <- ordicontrasts(multi.fit, "trt", newdata = multi.dat[1, c("x", "z")])
expect_equal(unname(attr(multi.sc, "profile.matrix")[1, ]), unname(multi.mm[1, -1]))

### Capturing fitted transformations must respect unevaluated arguments
ignored <- function(expr) tdata$x
nse.fit <- rda(tY ~ trt * ignored(scale(not.in.data)) + season, data = tdata)
plain.fit <- rda(tY ~ trt * x + season, data = tdata)
expect_equal(eigenvals(nse.fit), eigenvals(plain.fit))

### Unknown wrappers can hide a transformation or ignore an argument.
strip <- function(x) as.numeric(x)
hidden.fit <- rda(tY ~ trt * strip(scale(x)), data = tdata)
expect_error(ordicontrasts(hidden.fit, "trt", newdata = tgrid),
             pattern = "did not save the fitted settings")
first.arg <- function(x, unused) x
lazy.fit <- rda(tY ~ trt * first.arg(x, scale(not.in.data)), data = tdata)
expect_inherits(ordicontrasts(lazy.fit, "trt", newdata = tgrid), "vegan_contrasts")

### A data column named scale does not hide the transformation function
named.data <- tdata
named.data$scale <- seq_len(nrow(named.data))
named.fit <- rda(tY ~ trt * I(scale(x)) + season, data = named.data)
plain.fit <- rda(tY ~ trt * I(scale(x)) + season, data = tdata)
named.profiles <- ordicontrasts(named.fit, "trt", newdata = "mean")
plain.profiles <- ordicontrasts(plain.fit, "trt", newdata = "mean")
expect_equal(attr(named.profiles, "profile.matrix"),
             attr(plain.profiles, "profile.matrix"), tolerance = 1e-8,
             info = "data columns do not hide fitted transformation functions")

### Formula settings are looked up in the formula environment
degree <- 2
degree.fit <- rda(tY ~ trt * poly(x, degree) + season, data = tdata)
literal.fit <- rda(tY ~ trt * poly(x, 2) + season, data = tdata)
for (population in list("mean", "balanced", tgrid)) {
    actual <- ordicontrasts(degree.fit, "trt", newdata = population)
    expected <- ordicontrasts(literal.fit, "trt", newdata = population)
    expect_equal(unname(attr(actual, "profile.matrix")),
                 unname(attr(expected, "profile.matrix")))
}

### A polynomial of a scaled variable retains both fitted transformations
scaled.x <- scale(tdata$x)
nested.basis <- poly(as.numeric(scaled.x), 2)
tdata$nested1 <- nested.basis[, 1]
tdata$nested2 <- nested.basis[, 2]
nested.fit <- rda(tY ~ trt * poly(scale(x), 2) + season, data = tdata)
nested.fixed <- rda(tY ~ trt * (nested1 + nested2) + season, data = tdata)
for (population in c("mean", "custom")) {
    values <- if (population == "mean")
        data.frame(x = mean(tdata$x),
                   season = factor("spring", levels = levels(tdata$season)))
    else tgrid
    scaled.values <- (values$x - attr(scaled.x, "scaled:center")) /
        attr(scaled.x, "scaled:scale")
    new.basis <- predict(nested.basis, scaled.values)
    fixed.grid <- data.frame(season = values$season,
                             nested1 = new.basis[, 1],
                             nested2 = new.basis[, 2])
    actual <- ordicomparisons(nested.fit, "trt",
                 newdata = if (population == "mean") "mean" else values,
                 comparison = "B - A = 0", permutations = tper)
    expected <- ordicomparisons(nested.fixed, "trt", newdata = fixed.grid,
                   comparison = "B - A = 0", permutations = tper)
    expect_equal(actual$Inertia, expected$Inertia, tolerance = 1e-8,
                 info = paste("polynomial of scaled x", population,
                              "retains both fitted transformations"))
    expect_equal(actual$F, expected$F, tolerance = 1e-8)
    expect_equal(actual[["Pr(>F)"]], expected[["Pr(>F)"]])
}

### Reconstructing the call alone cannot reliably recover the fitted data.
old.data <- profile.mod
old.data$terminfo$profile.data <- NULL
expect_error(ordicontrasts(old.data, "Management"), pattern = "no saved predictors")

### A simple fit with saved predictors needs no transformation settings.
old.simple <- profile.mod
old.simple$terminfo$constraint.terms <- NULL
old.simple.cmp <- ordicomparisons(old.simple, "Management",
                     comparison = "HF - BF = 0", permutations = per)
expect_equal(old.simple.cmp$Inertia, named.bcmp$Inertia, tolerance = 1e-8)
expect_equal(old.simple.cmp$F, named.bcmp$F, tolerance = 1e-8,
             info = "untransformed fits can use saved predictors and factor coding")
old.simple$terminfo$contrasts <- NULL
expect_error(ordicomparisons(old.simple, "Management", permutations = per),
             pattern = "refit the model to retain its factor contrast coding")
old.transformed <- wrapped.fit
old.transformed$terminfo$constraint.terms <- NULL
expect_error(ordicomparisons(old.transformed, "trt", newdata = "mean",
                            permutations = tper),
             pattern = "refit the model",
             info = "older transformed fits must be refitted to retain their basis")

### Conditions and CCA use weighted chi-square geometry
### Aliased conditioning columns can move behind the constraints in the QR
pivot.fit <- suppressMessages(rda(dune ~ Management +
    Condition(A1 + I(2 * A1)), data = dune.env))
pivot.ref <- rda(dune ~ Management + Condition(A1), data = dune.env)
pivot.sc <- ordicontrasts(pivot.fit, "Management")
pivot.ref.sc <- ordicontrasts(pivot.ref, "Management")
expect_identical(attr(pivot.sc, "profile.matrix"),
                 attr(pivot.ref.sc, "profile.matrix"))
pivot.cmp <- ordicomparisons(pivot.sc, permutations = per)
pivot.ref.cmp <- ordicomparisons(pivot.ref.sc, permutations = per)
expect_equal(pivot.cmp$F, pivot.ref.cmp$F, tolerance = 1e-8)
expect_equal(pivot.cmp[["Pr(>F)"]], pivot.ref.cmp[["Pr(>F)"]])

ccamod <- cca(dune ~ Management + Condition(Moisture), data = dune.env)
ccacmp <- ordicomparisons(ccamod, "Management", permutations = per)
expect_equal(nrow(ccacmp), 6L)
expect_true(all(is.finite(ccacmp$F)))
cca.restricted <- cca(dune ~ Management_BF_HF + Condition(Moisture), data = denv)
cca.full <- cca(dune ~ Management_BF_HF + BF_vs_HF + Condition(Moisture),
                data = denv)
cca.nested <- anova(cca.restricted, cca.full, permutations = per)
expect_equal(ccacmp$Inertia[1], cca.nested[[4L]][2], tolerance = 1e-8,
             info = "comparison inertia agrees with explicit nested partial CCA")
expect_equal(ccacmp$F[1], cca.nested[[5L]][2], tolerance = 1e-8,
             info = "comparison F agrees with explicit nested partial CCA")
old <- options(contrasts = c("contr.sum", "contr.poly"))
cca.sum <- cca(dune ~ Management + Condition(Moisture), data = dune.env)
options(old)
cca.sum.cmp <- ordicomparisons(cca.sum, "Management", permutations = per)
expect_equal(ccacmp$Inertia, cca.sum.cmp$Inertia, tolerance = 1e-8,
             info = "partial CCA comparison inertia is coding invariant")
expect_equal(ccacmp$F, cca.sum.cmp$F, tolerance = 1e-8,
             info = "partial CCA comparison F is coding invariant")

### adonis2 forwards positional distance arguments
adonis.positional <- adonis2(dune ~ Management, dune.env, per, "bray",
                            FALSE, FALSE, NULL, 1L, na.fail, NULL, TRUE)
adonis.named <- adonis2(dune ~ Management, dune.env, permutations = per,
                       binary = TRUE)
expect_equal(adonis.positional$R2, adonis.named$R2)

### Euclidean dbRDA and retained adonis2 fits agree with RDA
dbmod <- dbrda(dune ~ Management, data = dune.env, distance = "euclidean")
dbcmp <- ordicomparisons(dbmod, "Management", comparison = "HF - BF = 0",
                     permutations = per)
afit <- adonis2(dune ~ Management, data = dune.env, method = "euclidean",
                return = "model")
acmp <- ordicomparisons(afit, "Management", comparison = "HF - BF = 0",
                    permutations = per)
expect_inherits(afit, "adonis2_fit")
expect_equal(cmp$F, dbcmp$F, tolerance = 1e-8,
             info = "Euclidean dbRDA agrees with RDA")
expect_equal(cmp$F, acmp$F, tolerance = 1e-8,
             info = "retained adonis2 fit agrees with RDA")

### Partial capscale fits RDA on the principal coordinates with positive eigenvalues
cap <- capscale(dune ~ Management + Condition(A1), data = dune.env,
                distance = "bray")
coords <- wcmdscale(vegdist(dune, "bray"), eig = TRUE)$points
cap.rda <- rda(coords ~ Management + Condition(A1), data = dune.env)
cap.cmp <- ordicomparisons(cap, "Management", permutations = per)
cap.ref <- ordicomparisons(cap.rda, "Management", permutations = per)
expect_equal(cap.cmp$R2, cap.ref$R2)
expect_equal(cap.cmp$F, cap.ref$F)
expect_equal(cap.cmp[["Pr(>F)"]], cap.ref[["Pr(>F)"]])
expect_equal(RsquareAdj(cap), RsquareAdj(cap.rda))
cap.joint <- ordicomparisons(cap, "Management", joint = TRUE, permutations = per)
expect_equal(cap.joint$R2, RsquareAdj(cap)$r.squared)

### ANOVA bridge
atab <- anova(mod, by = "contrast", variable = "Management",
              comparison = "reference", reference = "BF",
              permutations = per)
expect_inherits(atab, "anova.cca")
expect_equal(nrow(atab), 3L)
atab.adj <- anova(mod, by = "contrast", variable = "Management", adjust = "holm",
                  permutations = per)
expect_equal(atab.adj[["Pr(>F).adj"]], pw[["Pr(>F).adj"]])
expect_match(paste(capture.output(print(atab.adj)), collapse = "\n"), "Pr(>F).adj",
             fixed = TRUE)
atab.grouped <- anova(imod, "trt", "pairwise", NULL, NULL, "season",
                     by = "contrast", permutations = iper)
expect_equal(atab.grouped$F, iby$F)
expect_true(all(endsWith(rownames(atab.grouped), paste0("(season = ", iby$season, ")"))))
## BF and HF have different sample sizes. Remove the pooled group
## mean from the contrast before permuting the conditioning variables.
denv$hf <- residuals(lm(BF_vs_HF ~ Management_BF_HF, data = denv))
partial.hf <- rda(dune ~ hf + Condition(Management_BF_HF), data = denv)
expect_equal(attr(atab, "F.perm")[, 1L],
             drop(permutest(partial.hf, permutations = per)$F.perm))
## Compare every permutation with an explicit partial model. The latter
## permutes the response, conditioning variables and CCA weights together.
hf.per <- rbind(seq_len(nrow(dune)), per, per[1, ])
for (fun in list(rda, cca, dbrda, capscale)) {
    hf.w <- if (identical(fun, cca)) rowSums(dune) else rep(1, nrow(dune))
    denv$hf <- residuals(lm(BF_vs_HF ~ Management_BF_HF + A1, data = denv,
                            weights = hf.w))
    hf.fit <- fun(dune ~ Management + Condition(A1), data = denv,
                  distance = "bray")
    hf.ref <- fun(dune ~ hf + Condition(Management_BF_HF + A1), data = denv,
                  distance = "bray")
    hf.tab <- anova(hf.fit, by = "contrast", variable = "Management",
                    comparison = "HF - BF", permutations = hf.per)
    expect_equal(attr(hf.tab, "F.perm")[, 1L],
                 drop(permutest(hf.ref, permutations = hf.per)$F.perm))
}
expect_true(is.null(attr(pw, "F.perm")))
for (tab in list(atab, atab.adj, atab.grouped, mixed.tab)) {
    stats <- permustats(tab)
    expect_identical(ncol(stats$permutations), nrow(tab))
    expect_identical(colnames(stats$permutations), rownames(tab))
    expect_identical(names(stats$statistic), rownames(tab))
    expect_equal(unname(stats$statistic), tab$F)
    expect_equal(summary(stats)$p, tab[["Pr(>F)"]])
}
expect_error(anova(mod, by = "contrast", variable = "Management",
                   test = "parametric"),
             info = "contrast bridge rejects parametric F test")
expect_error(anova(mod, by = "contrast", variable = "Management",
                   permustat = "modified-F", groups = dune.env$Management),
             pattern = "contrast comparisons require",
             info = "modified-F is not silently ignored by contrast bridge")
expect_error(anova(mod, by = "contrast", variable = "Management", model = "full"),
             pattern = "reduced")
expect_error(anova(mod, by = "contrast", variable = "Management", first = TRUE,
                   permutations = per), pattern = "first")
expect_error(anova(mod, by = "contrast", variable = "Management", cutoff = 0.1,
                   permutations = per), pattern = "cutoff")
expect_error(anova(mod, by = "contrast", variable = "Management", scope = ~ A1,
                   permutations = per), pattern = "scope")
expect_error(anova(mod, by = "contrast", variable = "Management",
                   groups = stop("evaluated"), permutations = per), pattern = "groups")

### A different value of A1 changes the comparison in an interaction.
### It must be supplied when constructing the profiles.
arg.fit <- rda(dune ~ Management * A1, data = dune.env)
arg.sc <- ordicontrasts(arg.fit, "Management")
arg.at <- data.frame(A1 = 11)
arg.new <- ordicontrasts(arg.fit, "Management", newdata = arg.at)
arg.cmp <- ordicomparisons(arg.fit, "Management", "NM - HF",
                           newdata = arg.at, permutations = per)
arg.tab <- anova(arg.fit, by = "contrast", variable = "Management",
                 comparison = "NM - HF", newdata = arg.at, permutations = per)
expect_equal(ordicomparisons(arg.new, "NM - HF", permutations = per)$F, arg.cmp$F)
expect_equal(arg.tab$F, arg.cmp$F)
expect_false(isTRUE(all.equal(ordicomparisons(arg.sc, "NM - HF",
                                               permutations = per)$F, arg.cmp$F)))
expect_error(ordicomparisons(arg.sc, "NM - HF", newdata = arg.at, permutations = per),
             pattern = "newdata.*ordicontrasts")
expect_error(ordicomparisons(arg.sc, "NM - HF", by = "A1", wts = stop("evaluated"),
                             permutations = per), pattern = "by.*wts.*ordicontrasts")
expect_error(ordicomparisons(arg.sc, variable = "Management", permutations = per),
             pattern = "variable.*ordicontrasts")

### Report named and unnamed extras without evaluating them.
expect_error(ordicontrasts(mod, "Management", newdta = stop("evaluated")),
             pattern = "newdta")
expect_error(ordicontrasts(mod, "Management", NULL, NULL, NULL, stop("evaluated")),
             pattern = "unnamed")
expect_error(ordicomparisons(mod, "Management", model = "full", test = "parametric",
                             permustat = "modified-F", permutations = per),
             pattern = "model.*test.*permustat")
expect_error(ordicomparisons(sc, permutations = per, permustat = "modified-F"),
             pattern = "permustat")
for (bad in list(0, 1L, 2, "TRUE", NA, logical(), c(TRUE, FALSE), matrix(TRUE)))
    expect_error(ordicomparisons(sc, joint = bad, permutations = per),
                 pattern = "'joint' must be TRUE or FALSE")
expect_error(ordicomparisons(mod, "Management", joint = 2, permutations = per),
             pattern = "'joint' must be TRUE or FALSE")

### Retained fits preserve the upstream modified-F omnibus calculation
modified.table <- adonis2(dune ~ Management, data = dune.env,
                          method = "euclidean", permutations = per,
                          permustat = "modified-F")
modified.retained <- anova(afit, permutations = per,
                           permustat = "modified-F",
                           groups = dune.env$Management)
expect_equal(modified.table$F[1], modified.retained$F[1], tolerance = 1e-8)
expect_equal(modified.table[["Pr(>F)"]][1],
             modified.retained[["Pr(>F)"]][1])

### Invalid and unsafe comparisons are rejected
for (recipe in c("revpairwise", "revsequential", "revreference")) {
    expect_error(ordicomparisons(mod, "Management", comparison = recipe,
                             permutations = per),
                 info = paste("obsolete recipe", recipe, "is rejected"))
}
expect_error(ordicomparisons(mod, "Management", comparison = "HF / BF = 0",
                         permutations = per),
             info = "division by a profile is rejected")
expect_error(ordicomparisons(mod, "Management",
                         comparison = "system('false') = 0",
                         permutations = per),
             info = "function calls in expressions are rejected")
expect_error(ordicomparisons(mod, "Management", comparison = "HF - BF = 1",
                         permutations = per),
             info = "nonzero null is rejected")

### Predictor units do not change the fitted space of a comparison
set.seed(71)
units.dat <- data.frame(g = factor(rep(LETTERS[1:3], each = 8)),
                        x = rnorm(24), z = rnorm(24))
units.y <- with(units.dat, rnorm(24) + as.integer(g) + x + 2*z + (g == "B")*z)
units.per <- shuffleSet(nrow(units.dat), 19)
units.mod <- rda(units.y ~ g * (x + z), data = units.dat)
units.large <- transform(units.dat, x = 1e8*x, z = 1e8*z)
units.large.mod <- rda(units.y ~ g * (x + z), data = units.large)
units.cmp <- ordicomparisons(units.mod, "g", comparison = "B - A = 0",
                             permutations = units.per)
units.large.cmp <- ordicomparisons(units.large.mod, "g",
                                   comparison = "B - A = 0",
                                   permutations = units.per)
units.lm <- lm(units.y ~ g * (x + z), data = units.dat)
units.profiles <- model.matrix(delete.response(terms(units.lm)),
    data.frame(g = factor(c("A", "B"), levels = levels(units.dat$g)),
               x = mean(units.dat$x), z = mean(units.dat$z)))
units.L <- units.profiles[2L, ] - units.profiles[1L, ]
units.Q <- qr(units.lm)
units.U <- backsolve(qr.R(units.Q), units.L[units.Q$pivot], transpose = TRUE)
units.F <- drop(units.L %*% coef(units.lm))^2 /
    (sum(units.U^2) * sigma(units.lm)^2)
expect_equal(units.large.cmp$F, units.F, tolerance = 1e-8)
expect_equal(units.large.cmp$Inertia, units.cmp$Inertia, tolerance = 1e-8)
expect_equal(units.large.cmp[["Pr(>F)"]], units.cmp[["Pr(>F)"]])

### The same permutations give the same result under equivalent coding
set.seed(71)
coding.per <- shuffleSet(nrow(dune), 199)
coding.cmp <- ordicomparisons(mod, "Management", permutations = coding.per)
for (coding in c("contr.sum", "contr.helmert")) {
    old <- options(contrasts = c(coding, "contr.poly"))
    coding.mod <- rda(dune ~ Management, data = dune.env)
    options(old)
    coding.alt <- ordicomparisons(coding.mod, "Management",
                                   permutations = coding.per)
    expect_equal(coding.alt$F, coding.cmp$F, tolerance = 1e-8)
    expect_equal(coding.alt[["Pr(>F)"]], coding.cmp[["Pr(>F)"]])
}
expect_equal(cca.sum.cmp[["Pr(>F)"]], ccacmp[["Pr(>F)"]],
             info = "partial CCA p-values are invariant to coding")

### After the first two habitat swaps, both treatment differences are
### confounded with other effects. The last swap mixes treatments in
### the first habitat, where the difference remains estimable.
set.seed(9)
swap.dat <- expand.grid(replicate = seq_len(5), g = factor(c("A", "B")),
                        habitat = factor(1:2))
swap.y <- rnorm(nrow(swap.dat)) + with(swap.dat, 0.3*(g == "B" & habitat == 1))
swap.per <- rbind(c(11:20, 1:10), c(11:20, 10:1), c(12:20, 11, 1:10))
swap.mod <- rda(swap.y ~ g * habitat, data = swap.dat)
expect_warning(swap.cmp <- ordicomparisons(swap.mod, "g", by = "habitat",
               permutations = swap.per, adjust = "holm"),
               pattern = "row 1.*could not separate.*2 of 3.*row 2.*3 of 3.*NA")
expect_true(all(swap.cmp$F > 0))
expect_equal(attr(swap.cmp, "rank.loss")[, "complete"], c(2L, 3L))
expect_equal(swap.cmp$N.Perm, c(3L, 3L))
expect_equal(swap.cmp[["Pr(>F)"]], c(1/4, NA_real_))
expect_equal(swap.cmp[["Pr(>F).adj"]], c(1/2, NA_real_))
expect_warning(swap.all <- ordicomparisons(swap.mod, "g", by = "habitat",
               permutations = swap.per[1:2, ]), pattern = "2 of 2.*NA")
expect_true(all(is.na(swap.all[["Pr(>F)"]])))
expect_equal(swap.all$F, swap.cmp$F)
### The two comparisons are confounded in different permutations.
expect_warning(swap.each <- ordicomparisons(swap.mod, "g", by = "habitat",
               permutations = rbind(swap.per[3, ], c(11:20, 2:10, 1))),
               pattern = "For each comparison.*1 of 2")
expect_true(all(is.finite(swap.each[["Pr(>F)"]])))
expect_warning(swap.tab <- anova(swap.mod, "g", "pairwise", NULL, NULL,
               "habitat", by = "contrast", permutations = swap.per,
               parallel = 2), pattern = "2 of 3.*3 of 3")
expect_equal(swap.tab[["Pr(>F)"]], swap.cmp[["Pr(>F)"]])
expect_identical(attr(swap.tab, "rank.loss"), attr(swap.cmp, "rank.loss"))
swap.stats <- permustats(swap.tab)
expect_equal(swap.stats$permutations[, 2L], numeric(3))
expect_identical(summary(swap.stats)$p, swap.tab[["Pr(>F)"]])
expect_true(is.na(summary(swap.stats)$z[2L]))
expect_identical(summary(c(swap.stats, swap.stats))$p, c(1/7, NA_real_))

## A repeated comparison must retain its permutation column and rank loss.
swap.spec <- list(one = "B-A", two = "b2-b1")
expect_warning(swap.repeat <- anova(swap.mod, "g", swap.spec, NULL, NULL,
               "habitat", by = "contrast", permutations = swap.per, adjust = "holm"),
               pattern = "rows 1, 3.*2 of 3.*row 2.*3 of 3")
swap.rows <- c(1, 2, 1)
expect_identical(rownames(swap.repeat),
                 c("one (habitat = 1)", "one (habitat = 2)", "two"))
expect_identical(attr(swap.repeat, "rank.loss"),
                 attr(swap.tab, "rank.loss")[swap.rows, ])
expect_equal(unname(attr(swap.repeat, "F.perm")),
             unname(swap.stats$permutations[, swap.rows]))
expect_identical(swap.repeat[["Pr(>F).adj"]], c(3/4, NA_real_, 3/4))

### In the first two permutations the two tested columns become
### collinear, though neither column is zero. The third is a tie.
loss.dat <- data.frame(g = factor(rep(LETTERS[1:4], each = 2)))
loss.y <- c(1:6, 9:10)
loss.mod <- rda(loss.y ~ g, data = loss.dat)
loss.per <- rbind(c(1:2, 5:8, 3:4), c(1:2, 7:8, 3:6), c(2, 1, 3:8))
for (spec in list(c("B-A", "D-C"), c("B-A+D-C", "B-A-(D-C)"))) {
    expect_warning(loss.joint <- ordicomparisons(loss.mod, "g", spec,
                   joint = TRUE, permutations = loss.per),
                   pattern = "fewer independent contrasts.*2 of 3")
    expect_equal(loss.joint$Df, 2L)
    expect_equal(loss.joint[["Pr(>F)"]], 2/4)
    expect_equal(attr(loss.joint, "rank.loss")[1, ], c(complete = 0L, partial = 2L))
}
expect_warning(loss.part <- ordicomparisons(loss.mod, "g", c("B-A", "D-C"),
               joint = TRUE, permutations = loss.per[1:2, ]),
               pattern = "fewer independent contrasts.*2 of 2")
expect_equal(loss.part[["Pr(>F)"]], 1/3)

### Degrees of freedom describe the design even when axes are filtered
zero.dat <- data.frame(g = factor(rep(LETTERS[1:3], each = 4)))
zero.y <- rep(c(-2, -1, 1, 2), 3) + rep(c(0, 0, 5), each = 4)
zero.per <- shuffleSet(nrow(zero.dat), 19)
zero.mod <- rda(zero.y ~ g, data = zero.dat)
expect_silent(zero.cmp <- ordicomparisons(zero.mod, "g", comparison = "B - A = 0",
                                          permutations = zero.per))
expect_true(is.null(attr(zero.cmp, "rank.loss")))
expect_equal(zero.cmp$Df, 1)
expect_equal(zero.cmp$F, 0, tolerance = 1e-12)
expect_equal(zero.cmp[["Pr(>F)"]], 1)
exact.y <- rep(c(-2, 1, 3), each = 4)
exact.mod <- suppressMessages(rda(exact.y ~ g, data = zero.dat))
expect_error(ordicomparisons(exact.mod, "g", permutations = zero.per),
             pattern = "zero or non-finite residual inertia")
small.y <- 1e-8 * units.y
small.mod <- suppressMessages(rda(small.y ~ g * (x + z), data = units.dat))
small.cmp <- ordicomparisons(small.mod, "g", comparison = "B - A = 0",
                             permutations = units.per)
expect_equal(small.cmp$F, units.cmp$F, tolerance = 1e-8)
expect_equal(small.cmp[["Pr(>F)"]], units.cmp[["Pr(>F)"]])

### Negative conditioning inertia still requires a partial permutation test
set.seed(26)
signed.dat <- data.frame(g = factor(rep(c("A", "B"), each = 6)),
                         x = rep(c(-1, 1), 6))
signed.n <- nrow(signed.dat)
signed.g <- as.numeric(signed.dat$g) - 1.5
signed.x <- signed.dat$x
signed.G <- diag(signed.n) - 1/signed.n -
    1.25 * tcrossprod(signed.x) / drop(crossprod(signed.x)) +
    0.2 * tcrossprod(signed.g) / drop(crossprod(signed.g))
signed.D <- as.dist(sqrt(outer(diag(signed.G), diag(signed.G), "+") -
                         2*signed.G))
signed.per <- shuffleSet(signed.n, 99)
signed.mod <- dbrda(signed.D ~ g + x, data = signed.dat)
signed.partial <- dbrda(signed.D ~ g + Condition(x), data = signed.dat)
signed.retained <- adonis2(signed.D ~ g + Condition(x), data = signed.dat,
                           return = "model")
signed.res <- function(Q, G) qr.resid(Q, t(qr.resid(Q, G)))
signed.E <- signed.res(qr(matrix(signed.x)), signed.G)
signed.F <- apply(signed.per, 1L, function(i) {
    x <- qr.resid(qr(matrix(signed.x[i])), signed.g)
    E <- signed.E[i, i]
    if (sum(x^2) < .Machine$double.eps)
        return(0)
    Q <- qr(matrix(x))
    inertia <- sum(diag(qr.fitted(Q, E)))
    residual <- sum(diag(signed.res(Q, E)))
    (signed.n - 3) * inertia / residual
})
signed.p <- (1 + sum(signed.F >= 1.2 - sqrt(.Machine$double.eps))) /
    (1 + nrow(signed.per))
for (signed.fit in list(signed.mod, signed.partial, signed.retained)) {
    signed.cmp <- ordicomparisons(signed.fit, "g", permutations = signed.per)
    expect_equal(signed.cmp$R2, 1.2 / sum(diag(signed.G)))
    expect_equal(signed.cmp$F, 1.2, tolerance = 1e-8)
    expect_equal(signed.cmp[["Pr(>F)"]], signed.p)
    signed.tab <- anova(signed.fit, by = "contrast", variable = "g",
                        permutations = signed.per)
    expect_equal(attr(signed.tab, "F.perm")[, 1L], signed.F)
}

### capscale uses the positive eigenvalues (1.2 and nine 1s), omitting -0.25
signed.cap <- capscale(signed.D ~ g, data = signed.dat)
signed.cmp <- ordicomparisons(signed.cap, "g", permutations = signed.per)
expect_equal(signed.cmp$R2, 1.2 / 10.2)
expect_equal(signed.cmp$R2, RsquareAdj(signed.cap)$r.squared)

### Equivalent weight scales, finite weights and a strictly zero null
for (weight.scale in c(1e-12, 1e250)) {
    weight.cmp <- ordicomparisons(units.mod, "g",
        comparison = weight.scale * c(-1, 1, 0), permutations = units.per)
    expect_equal(weight.cmp$F, units.cmp$F, tolerance = 1e-8)
    expect_equal(weight.cmp[["Pr(>F)"]], units.cmp[["Pr(>F)"]])
}
expect_error(ordicomparisons(units.mod, "g", comparison = c(-Inf, Inf, 0),
                             permutations = units.per), pattern = "finite")
expect_error(ordicomparisons(units.mod, "g", comparison = "B - A = 1e-10",
                             permutations = units.per), pattern = "zero")
expect_error(ordicomparisons(units.mod, "g", comparison = c(0, 1e-12, 0),
                             permutations = units.per), pattern = "sum to zero")
weight.sc <- ordicontrasts(units.mod, "g")
heavy.sc <- ordicontrasts(units.mod, "g", wts = rep(1e308, nrow(units.dat)))
expect_equal(attr(heavy.sc, "profile.matrix"), attr(weight.sc, "profile.matrix"))
expect_error(ordicontrasts(units.mod, "g", wts = c(Inf, rep(1, 23))),
             pattern = "finite")

### In a model with slopes only, both groups have the same fitted
### response at x = 0. Averaging over a centred x gives the same test.
set.seed(498)
centre.dat <- data.frame(g = factor(rep(c("A", "B"), 15)),
                         x = sample(-15:14) + 0.5, site = rep(1:2, each = 15))
centre.y <- with(centre.dat, x * (g == "B") + rnorm(30))
centre.fit <- rda(centre.y ~ g:x, data = centre.dat)
centre.per <- shuffleSet(nrow(centre.dat), 19)
for (grid in list(NULL, "mean", "balanced", data.frame(x = 0),
                  data.frame(x = c(1e6, rep(1, 1000), -1001000)))) {
    expect_error(ordicomparisons(centre.fit, "g", newdata = grid,
                 permutations = centre.per), pattern = "rank zero")
}
centred <- transform(centre.dat, x = as.numeric(scale(rnorm(30), scale = FALSE)))
centred.fit <- rda(centre.y ~ g:x, data = centred)
for (grid in list(NULL, "mean", "balanced"))
    expect_error(ordicomparisons(centred.fit, "g", newdata = grid,
                 permutations = centre.per), pattern = "rank zero")
set.seed(80)
scale.dat <- transform(centre.dat, x = rnorm(30))
for (scale.fit in list(rda(centre.y ~ g:scale(x), data = scale.dat),
                       rda(centre.y ~ g:as.numeric(scale(x)), data = scale.dat),
                       rda(centre.y ~ g:poly(scale(x), 1), data = scale.dat),
                       rda(centre.y ~ g:poly(x, 1, simple = TRUE), data = scale.dat)))
    for (grid in list(NULL, "mean", "balanced"))
        expect_error(ordicomparisons(scale.fit, "g", newdata = grid,
                     permutations = centre.per), pattern = "rank zero")

### An additive model has the same B - A difference in both groups.
### Different group sizes must not introduce an interaction.
set.seed(20)
add.dat <- data.frame(g = factor(rep(c("A", "B"), length.out = 601)),
                      h = factor(rep(1:2, c(300, 301))))
add.y <- 3 * as.numeric(add.dat$g) + rnorm(nrow(add.dat))
add.fit <- rda(add.y ~ g + h, data = add.dat)
add.per <- shuffleSet(nrow(add.dat), 19)
add.sc <- ordicontrasts(add.fit, "g", by = "h")
expect_identical(unname(attr(add.sc, "profile.matrix")),
                 cbind(c(0, 1, 0, 1), c(0, 0, 1, 1)))
add.did <- "(b4 - b3) - (b2 - b1)"
expect_error(ordicomparisons(add.sc, add.did, permutations = add.per),
             pattern = "rank zero")
add.single <- ordicomparisons(add.sc, "b3 - b1", permutations = add.per)
add.joint <- ordicomparisons(add.sc, c("b3 - b1", add.did), joint = TRUE,
                             permutations = add.per)
expect_equal(add.joint$Df, 1L)
expect_equal(add.joint$F, add.single$F)
expect_equal(add.joint[["Pr(>F)"]], add.single[["Pr(>F)"]])

### Both weighted means equal z. The rounding error comes from averaging
### -5 and 1 with weights 1 and 5, well before subtracting the profiles.
z <- 2^-20
grid <- data.frame(site = c(1, 1, 1, 2), x = c(-5, 1, 7*z, z),
                   w = c(1, 5, 1, 1))
weighted.sc <- ordicontrasts(centre.fit, "g", by = "site",
                             newdata = grid, wts = "w")
old.sc <- weighted.sc
attr(old.sc, "reference") <- lapply(attr(old.sc, "reference"), function(x) {
    x$error <- NULL
    x
})
expect_error(ordicomparisons(old.sc, "b3 - b1", permutations = centre.per),
             pattern = "recreate the profiles")
expect_error(ordicomparisons(weighted.sc, "b3 - b1", permutations = centre.per),
             pattern = "rank zero")
weighted.joint <- ordicomparisons(weighted.sc, c("b3 - b1", "b2 - b1"),
                                  joint = TRUE, permutations = centre.per)
expect_equal(weighted.joint$Df, 1L)
expect_equal(weighted.joint$F, ordicomparisons(centre.fit, "g",
             newdata = data.frame(x = 1), permutations = centre.per)$F)

### A genuine difference in x tests the slope for A at any scale.
slope <- function(grid)
    ordicomparisons(centre.fit, "g", "b3 - b1", by = "site",
                    newdata = grid, wts = "w", permutations = centre.per)
grid$x[4] <- z + 2^-38
slope.ref <- slope(data.frame(site = 1:2, x = 0:1, w = 1))
expect_equal(slope(grid)$F, slope.ref$F)
for (x in list(c(0, 1e-30), c(1, 1 + .Machine$double.eps), c(1e15, 1e15 + 1))) {
    fixed <- data.frame(site = rep(1:2, each = 3), x = rep(x, each = 3),
                        w = c(1, 2, 1))
    expect_equal(slope(fixed)$F, slope.ref$F)
}

### Shared covariate offsets cancel before applying comparison weights
set.seed(19)
offset.dat <- transform(units.dat, x = sample(-12:11))
offset.y <- with(offset.dat, 2*as.integer(g) + 0.1*x + rnorm(nrow(offset.dat)))
offset.mod <- rda(offset.y ~ g + x, data = offset.dat)
offset.large <- transform(offset.dat, x = x + 1e15)
offset.large.mod <- rda(offset.y ~ g + x, data = offset.large)
offset.cmp <- ordicomparisons(offset.mod, "g", comparison = "deviation",
                              permutations = units.per)
offset.large.cmp <- ordicomparisons(offset.large.mod, "g",
    comparison = "deviation", permutations = units.per)
expect_equal(offset.large.cmp$F, offset.cmp$F, tolerance = 1e-8)
expect_equal(offset.large.cmp[["Pr(>F)"]], offset.cmp[["Pr(>F)"]])

### Retained partial adonis2 fits support printing and model frame recovery
partial.afit <- adonis2(dune ~ Management + Condition(A1), data = dune.env,
                         return = "model")
partial.dbfit <- dbrda(dune ~ Management + Condition(A1), data = dune.env,
                       distance = "bray")
expect_true(any(grepl("Retained adonis2 model", capture.output(partial.afit))))
expect_identical(model.frame(partial.afit), model.frame(partial.dbfit))
expect_equal(partial.afit$pCCA$tot.chi, partial.dbfit$pCCA$tot.chi)
expect_equal(partial.afit$tot.chi, partial.afit$pCCA$tot.chi +
             partial.afit$CCA$tot.chi + partial.afit$CA$tot.chi)

### Distinguish level names from profile identifiers
id.dat <- dune.env
levels(id.dat$Management) <- c("b3", "HF", "b1", ".b1")
id.fit <- rda(dune ~ Management, data = id.dat)
id.profiles <- ordicontrasts(id.fit, "Management")
expect_identical(id.profiles$Profile, c(".b1.1", "b2", ".b3", "b4"))
id.levels <- ordicomparisons(id.fit, "Management", "HF - b3 = 0",
                             permutations = per)
id.rows <- ordicomparisons(id.profiles, "b2 - .b1.1 = 0", permutations = per)
expect_equal(id.levels$F, cmp$F)
expect_equal(id.rows$F, id.levels$F)
expect_equal(ordicomparisons(id.profiles, ".b1 - b1 = 0",
                              permutations = per)$F,
             ordicomparisons(id.profiles, "b4 - .b3 = 0",
                              permutations = per)$F)
