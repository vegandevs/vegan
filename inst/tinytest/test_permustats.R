### permustats cases
data(dune, dune.env)
data(mite, mite.env, mite.xy)
data(sipoo)

## anosim
perm <- shuffleSet(nrow(dune), 49)
m <- anosim(dune, dune.env$Management, permutations = perm)
expect_silent(p <- permustats(m))
expect_equivalent(summary(p)[c("statistic","p")],
                  m[c("statistic","signif")])
## c-method
m1 <- anosim(dune, dune.env$Management, permutations = perm[1:25,])
m2 <- anosim(dune, dune.env$Management, permutations = perm[26:49,])
expect_equal(c(permustats(m1), permustats(m2)),
             permustats(m))

## anova.cca & permutest.cca
perm <- shuffleSet(nrow(dune), 49)
m <- cca(dune ~ A1 + Moisture, dune.env)
ano <- anova(m, permutations = perm)
expect_silent(p <- permustats(ano))
expect_equivalent(unlist(summary(p)["statistic"]), ano[1,"F"])
expect_equivalent(unlist(summary(p)["p"]), ano[1,"Pr(>F)"])
ano <- anova(m, by = "onedf", permutations = perm)
expect_silent(p <- permustats(ano))
expect_equivalent(unlist(summary(p)["statistic"]),
                  ano[seq_len(m$CCA$rank),"F"])
expect_equivalent(unlist(summary(p)["p"]),
                  ano[seq_len(m$CCA$rank),"Pr(>F)"])
## density, qqnorm & boxplot: numerical tests
expect_error(density(p), "more than one statistic")
expect_silent(density(p, which=2))
expect_error(qqnorm(p), "more than one statistic")
expect_silent(qq <- qqnorm(p, observed=FALSE, which=2))
expect_equal(qq$y, sort(p$permutations[,2]))
expect_silent(bp <- boxplot(p, range = 0))
## boxplot centres so that statistic==0
expect_equal(sweep(bp$stats, 2, p$statistic, "+"),
             apply(p$permutations, 2, fivenum))
## c-method
an1 <- anova(m, by="onedf", permutations = perm[1:24,])
an2 <- anova(m, by="onedf", permutations = perm[25:49,])
expect_equal(c(permustats(an1), permustats(an2)),
             permustats(ano))
## permutest.cca
ano <- permutest(m, by="term")
expect_silent(p <- permustats(ano))
## P-value is only evaluated within print.permustest.cca
expect_equivalent(unlist(summary(p)$statistic), ano$F.0)

## oecosimu family
nqsw <- nullmodel(sipoo, "quasiswap")
mods <- simulate(nqsw, 49)
expect_silent(oe <- oecosimu(mods, nestedn0))
expect_silent(p <- permustats(oe))
expect_equivalent(summary(p)[c("statistic", "p")],
                  oe$oecosimu[c("statistic", "pval")])
## subsetting simmat fails mods[,,1:10] returns 3D array, but drops
## class and other simmat attributes - therefore no c() tests here.

## permutest.betadisper
d <- vegdist(dune)
m <- betadisper(d, dune.env$Management, bias.adjust = TRUE)
expect_silent(p <- permutest(m, permutations = 99))
expect_silent(sum <- summary(permustats(p)))
expect_equivalent(unlist(sum[c("statistic", "p")]),
                  p$tab[1,c("F","Pr(>F)")])

## Permute signed deviations in one dimension and recompute distances.
## The second ordering only reorders observations within each group.
y <- c(0, 1, 4, 10, 14, 23)
group <- gl(2, 3)
idx <- rbind(c(1, 4, 2, 3, 5, 6), c(3, 2, 1, 6, 5, 4))
expected <- c(centroid = 25/46, median = 25/34)
for (type in names(expected)) {
    m <- betadisper(dist(y), group, type = type)
    p <- permutest(m, permutations = idx)
    expect_equivalent(p$perm, c(expected[type], p$statistic))
}

## The six cyclic shifts give two F statistics as large as the observed F.
## Count the identity once whether permute includes it in the set or not.
m <- betadisper(dist(y), group, type = "centroid")
design <- how(within = Within(type = "series"), complete = TRUE)
ref <- permutest(m, permutations = design, pairwise = TRUE)
expect_equal(ref$tab[1, "Pr(>F)"], 2/6)
expect_equivalent(summary(permustats(ref))$p[2], ref$pairwise$permuted)
## Saved results from the scalar-distance test had their own t
## distribution. Their summaries retain the original two-tailed count.
old <- ref
old$pairwise$nperm <- NULL
old$perm[, 2] <- c(-100, 100, -100, 100, -100)
expect_equal(summary(permustats(old))$p[2], 5/6)
setObserved(design) <- TRUE
for (perms in list(design, allPerms(length(y), control = design))) {
    p <- permutest(m, permutations = perms, pairwise = TRUE)
    expect_equal(nrow(p$perm), 6L)
    expect_equal(p$tab[1, "Pr(>F)"], ref$tab[1, "Pr(>F)"])
    expect_equal(p$pairwise$permuted, ref$pairwise$permuted)
    expect_equal(permustats(p), permustats(ref))
}

## shuffleSet can sample from an enumeration that includes the identity.
## A sampled set still uses the Monte Carlo correction.
setComplete(design) <- FALSE
sampled <- shuffleSet(length(y), nset = 3, control = design)
p <- permutest(m, permutations = sampled)
expect_equivalent(p$tab[1, "Pr(>F)"],
                  (sum(p$perm >= p$statistic - sqrt(.Machine$double.eps)) + 1) / 4)

## For three groups, each supplied permutation can exchange one pair
## while leaving the third group fixed. Here no draw exchanges 1 and 3.
m <- betadisper(dist(c(y, 20, 22, 32)), gl(3, 3))
idx <- matrix(rep(seq_len(9), 3), nrow = 3, byrow = TRUE)
idx[1, c(1, 4)] <- c(4, 1)
idx[2, c(2, 5)] <- c(5, 2)
idx[3, c(4, 7)] <- c(7, 4)
p <- permutest(m, permutations = idx, pairwise = TRUE)
ps <- permustats(p)
expect_silent(s <- summary(ps))
expect_equivalent(s$p[-1], p$pairwise$permuted)
ab <- p$perm[1:2, 2]
expect_equivalent(s$means[2], mean(ab))
expect_equivalent(summary(ps, alternative = "less")$p[2],
                  (1 + sum(ab <= p$statistic[2] + sqrt(.Machine$double.eps))) / 3)
expect_equivalent(density(ps, which = 2)$y, density(c(p$statistic[2], ab))$y)
expect_equivalent(qqnorm(ps, which = 2, observed = FALSE, plot.it = FALSE)$y,
                  sort(ab))
parts <- lapply(list(1:2, 3), function(i)
    permustats(permutest(m, permutations = idx[i, , drop = FALSE], pairwise = TRUE)))
expect_equal(do.call(c, parts), ps)

## protest
mod1 <- cca(dune ~ Moisture + Management, dune.env)
mod2 <- cca(dune ~ A1 + Moisture + Management + Use, dune.env)
m <- protest(mod1, mod2, permutations = 99)
expect_silent(sum <- summary(permustats(m)))
expect_equivalent(sum[c("statistic", "p")], m[c("t0","signif")])

## the following methods use summary.permustats as summary

## mantel & mantel.partial
dis <- vegdist(sqrt(mite), "hellinger")
gdis <- vegdist(mite.xy, "euclid")
edis <- vegdist(mite.env[,1:2], "euclid")
m <- mantel(dis, edis, permutations = 99)
expect_silent(sum <- summary(m))
expect_equivalent(sum[c("statistic","p")], m[c("statistic","signif")])
m <- mantel.partial(dis, edis, gdis, permutations = 99)
expect_silent(sum <- summary(m))
expect_equivalent(sum[c("statistic","p")], m[c("statistic","signif")])

## mrpp
m <- mrpp(dune, dune.env$Management, weight.type = 3, permutations = 99)
expect_silent(p <- summary(m))
expect_equivalent(p[c("statistic", "p")], m[c("delta","Pvalue")])

## ordiareatest needs plot on which area is evaluated
mod <- cca(dune)
plot(mod, display="sites")
m <- ordiareatest(mod, dune.env$Management, area = "ellipse", permutations = 99)
expect_silent(sum <- summary(m))
expect_equivalent(sum[c("statistic", "p")], m[c("areas","pvalues")])

## the following methods return no permutation data

if (packageVersion("vegan") >= "2.8") {
## parameteric anova.cca
mod <- rda(dune ~ Management + Moisture, dune.env)
ano <- anova(mod, by="margin", test = "parametric")
expect_error(permustats(ano), "no permutation data available")
}

## CCorA
m <- CCorA(mite, mite.env, permutations = 9)
expect_error(permustats(m), "no permutation data available")

## envfit, vectorfit, factorfit
ef <- envfit(mod ~ Moisture + A1, dune.env)
expect_error(permustats(ef), "no permutation data available")
expect_error(permustats(ef$vectors), "no permutation data available")
expect_error(permustats(ef$factors), "no permutation data available")

## mso
mod <- cca(mite ~ Topo + Shrub + WatrCont, mite.env)
expect_silent(m <- mso(mod, mite.xy, permutations = 19))
expect_error(permustats(m), "no permutation data available")
