### Retained PERMANOVA models
data(dune, dune.env)
set.seed(128)
per <- shuffleSet(nrow(dune), 19)
fit <- adonis2(dune ~ Management, data = dune.env, return = "model")

### Reading a formula or preparing a call must not re-evaluate the response.
local.fit <- local({
    Y <- dune
    env <- dune.env
    adonis2(Y ~ Management, data = env, return = "model")
})
expect_inherits(formula(local.fit), "formula")
expect_identical(formula(local.fit), formula(terms(local.fit)))
call <- update(local.fit, . ~ . + A1, evaluate = FALSE)
expect_identical(deparse(call$formula), "Y ~ Management + A1")
larger <- update(local.fit, . ~ . + A1)
expect_inherits(larger, "adonis2_fit")
expect_equal(df.residual(larger), df.residual(local.fit) - 1)
nested <- anova(local.fit, larger, permutations = per)
expect_match(attr(nested, "heading")[2L], "SumOfSqs is squared Bray distance")

### A positional argument to vegdist must keep its position on update.
binary <- suppressWarnings(adonis2(dune ~ Management, dune.env, per, "bray",
    FALSE, FALSE, NULL, 1L, na.fail, NULL, TRUE, return = "model"))
updated <- suppressWarnings(update(binary, . ~ . + A1))
named <- adonis2(dune ~ Management + A1, data = dune.env, binary = TRUE,
                 return = "model")
expect_equal(updated$Ybar, named$Ybar)
expect_equal(as.matrix(update(fit, return = "anova", permutations = per)),
             as.matrix(adonis2(dune ~ Management, data = dune.env, permutations = per)))

### Test settings in the call must not affect the fit or a later test.
expect_warning(saved <- adonis2(dune ~ Management, data = dune.env,
    permutations = stop("evaluated"), strata = dune.env$Management,
    permustat = "modified-F", groups = stop("evaluated"), return = "model"),
    pattern = "permutations.*strata.*permustat.*groups")
ordinary <- anova(saved, permutations = per)
expect_equal(as.matrix(ordinary), as.matrix(anova(fit, permutations = per)))
heading <- attr(ordinary, "heading")
expect_match(heading[1L], "Ordinary pseudo-F")
expect_match(heading[1L], "Permutation: free")
expect_false(any(grepl("strata|modified-F|groups", heading)))
expect_match(heading[2L], "SumOfSqs is squared Bray distance")
expect_true("strata" %in% names(getCall(saved)))
modified <- anova(fit, permutations = per, permustat = "modified-F",
                  groups = dune.env$Management)
expect_match(attr(modified, "heading")[1L], "Modified pseudo-F")
pt <- permutest(saved, permutations = per, permustat = "modified-F",
                groups = dune.env$Management)
expect_identical(pt$testcall, formula(saved))
expect_identical(pt$inertia, saved$inertia)
restricted <- how(nperm = 19, blocks = dune.env$Use)
cmp <- anova(saved, by = "contrast", variable = "Management",
             permutations = restricted)
expect_match(attr(cmp, "heading")[1L], "Ordinary pseudo-F")
expect_match(attr(cmp, "heading")[1L], "Blocks:.*Use")
expect_false(any(grepl("modified-F", attr(cmp, "heading"))))

### Report the number used when sampling from an enumerated set.
small <- data.frame(g = factor(rep(1:2, each = 3)))
small.fit <- adonis2(dist(1:6) ~ g, data = small, return = "model")
tab <- suppressMessages(anova(small.fit, permutations = 9, strata = small$g))
expect_match(attr(tab, "heading")[1L], "Number of permutations: 9")
expect_equal(nrow(attr(tab, "F.perm")), 9L)

### Distance projections require the working matrix, not axis scores.
expect_true(is.null(fit$CA$u))
expect_equal(nobs(fit), nrow(dune))
expect_equal(RsquareAdj(fit), RsquareAdj(dbrda(dune ~ Management,
    data = dune.env, distance = "bray")))
env <- dune.env
env$A1[c(3, 10)] <- NA
for (root in c(FALSE, TRUE)) {
    partial <- adonis2(dune ~ Management + A1 + Condition(Moisture),
        data = env, na.action = na.exclude, sqrt.dist = root,
        add = TRUE, return = "model")
    db <- dbrda(dune ~ Management + A1 + Condition(Moisture),
        data = env, na.action = na.exclude, sqrt.dist = root,
        add = TRUE, distance = "bray")
    expect_equal(nobs(partial), 18L)
    expect_equal(df.residual(partial), 10L)
    expect_equal(RsquareAdj(partial), RsquareAdj(db))
    expect_equal(fitted(partial), fitted(db))
    expect_equal(residuals(partial), residuals(db))
    expect_equal(predict(partial), fitted(partial))
    expect_equal(predict(partial, type = "working"), fitted(db, type = "working"))
    expect_identical(partial$inertia, db$inertia)
    P <- shuffleSet(nobs(partial), 19)
    for (by in list(NULL, "terms", "margin", "onedf")) {
        tab <- anova(partial, by = by, permutations = P)
        expect_equal(as.matrix(tab), as.matrix(anova(db, by = by, permutations = P)))
    }
}
empty <- adonis2(dune ~ Management + Condition(Management), data = dune.env,
                 return = "model")
expect_equal(anova(empty, permutations = per)$Df, c(0, 16))
expect_equal(RsquareAdj(empty)$adj.r.squared, 0)

### No axes were calculated. Do not return placeholder scores or tests.
expect_error(scores(fit, display = "sites", choices = 1, scaling = 0), "dbrda")
expect_error(eigenvals(fit), "dbrda")
expect_error(coef(fit), "dbrda")
expect_error(intersetcor(fit), "dbrda")
expect_error(spenvcor(fit), "dbrda")
expect_error(SSD(fit, type = "canoco"), "dbrda")
expect_error(sigma(fit, type = "canoco"), "dbrda")
expect_error(predict(fit, type = "wa", model = "CA"), "dbrda")
expect_error(predict(fit, newdata = dune.env), "dbrda")
expect_error(predict(fit, rank = 1), "dbrda")
expect_error(anova(fit, by = "axis", permutations = per), "dbrda")
expect_error(anova(fit, first = TRUE, permutations = per), "dbrda")
expect_error(anova(fit, by = "terms", first = TRUE, permutations = per), "dbrda")
expect_error(permutest(fit, first = TRUE, permutations = per), "dbrda")
