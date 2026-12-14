## tests for permutation procedures
##
## The following functions use permute package via getPermuteMatrix
## for significance tests: adonis2, anosim, anova.cca, CCorA, envfit
## (factorfit, vectorfit), mantel, mantel.partial, mrpp, mso,
## ordiareatest, permutest.betadisper, permutest.cca, protest, simper.
## These use getPermuteMatrix to shuffle data: poolaccum, renyiaccum,
## specaccum, tsallisaccum. RsquareAdj.cca uses permutation to
## estimate R2 under random variation, and varpart passes permutations
## to RsquareAdj.cca.

## Permutations must be given in integer values, because they can be
## *truncated* to integers.

expect_error(vegan:::getPermuteMatrix(matrix(sqrt(1:20)^2, 1)),
             "must be strictly integer")

## (almost) tied permutation values should support null hypothesis. If
## all values are tied, should have P=1.
data(dune, dune.env, package = "vegan")

p <- vegan:::getPermuteMatrix(9, nrow(dune), strata=dune.env$Management)

expect_equal(adonis2(dune ~ Management, dune.env,
                     permutations=p)$`Pr(>F)`[1], 1)
expect_equal(anosim(dune, dune.env$Management, permutations=p)$signif, 1)
expect_equal(anova(cca(dune ~ Management, dune.env),
                   permutations=p)$`Pr(>F)`[1], 1)
expect_equal(CCorA(dune[, 1:15],
                   model.matrix(~ Management, dune.env)[,-1],
                   permutations=p)$p.perm, 1)
conf <- matrix(runif(2*nrow(dune)), ncol=2) # bogus "ordination"
expect_equivalent(factorfit(conf, dune.env$Management, permutations=p)$pvals, 1)
expect_equal(vectorfit(conf, as.numeric(dune.env$Management),
                       permutations=p)$pvals, 1)
## mantel[.partial] permutes the first matrix
expect_equal(mantel(vegdist(dune), dist(as.numeric(dune.env$Management)),
                    permutations=p)$signif, 1)
expect_equal(mantel.partial(dist(as.numeric(dune.env$Management)), vegdist(dune), dist(conf), permutations=p)$signif, 1)
expect_equal(mrpp(vegdist(dune), dune.env$Management, permutations=p)$Pvalue, 1)
expect_equal(mso(cca(dune), dist(as.numeric(dune.env$Management)),
                 permutations=p)$vario$CA.signif, rep(1, 4))
expect_equivalent(ordiareatest(conf, dune.env$Management, kind="se",
                               permutations=p)$pvalues, rep(1, 4))
## Within-group shuffles preserve the omnibus F and all pairwise t statistics.
m <- permutest(betadisper(vegdist(dune), dune.env$Management),
                       pairwise = TRUE, permutations=p)
expect_equal(m$tab[1, "Pr(>F)"], 1)
expect_equal(unname(m$pairwise$permuted), rep(1, 6))
## permutest.cca calculates P-value only in print()
expect_equal(summary(permustats(permutest(rda(dune ~ Management, dune.env),
                                          permutations=p)))$p, 1)
LC <- scores(rda(dune ~ Management, dune.env), display="lc")
expect_equal(protest(conf, LC, permutations=p)$signif, 1)
## simper OK after 2b01150d2 -- fixed in 2.8.0: issue #817
d40 <- dune[, colSums(dune) > 40]
m <- simper(d40, dune.env$Management, permutations = p)
pvals <- sapply(m, function(x) x$p)
expect_equal(unname(pvals), matrix(1, nrow(pvals), ncol(pvals)))

## RsquareAdj.cca: uses permutation to estimate R2 of random data
expect_equal(RsquareAdj(cca(dune ~ Management, dune.env),
                        permutations = p)$adj.r.squared, 0)
