### Diversity indices for communities with known species proportions

counts <- rbind(even = c(2, 2, 0), single = c(0, 0, 6),
                uneven = c(1, 0, 3))

## Shannon entropy in bits is 1 for two equally common species, 0 for
## one species, and 2 - 3/4 log2(3) for proportions 1/4 and 3/4.
shannon <- c(even = 1, single = 0, uneven = 2 - 3/4 * log2(3))
expect_equal(diversity(counts, base = 2), shannon)
expect_equal(diversity(t(counts), MARGIN = 2, base = 2), shannon)

## Two independent draws have different species with probability
## 1/2, 0, and 3/8, respectively.
expect_equal(diversity(counts, "simpson"),
             c(even = 1/2, single = 0, uneven = 3/8))
expect_equal(diversity(counts, "invsimpson"),
             c(even = 2, single = 1, uneven = 8/5))

expect_error(diversity(c(1, -1)), "input data must be non-negative")

## single vector gives the same result as the matrix/data.frame
expect_equal(diversity(counts[3,,drop=TRUE]), unname(diversity(counts)[3]))

## Cross-checks
data(mite, mite.env)
x <- as.matrix(mite)[1:12,] # matrix is faster than data.frame

## check groups argument (names attr differs)
expect_equivalent(diversity(mite, groups=mite.env$Shrub),
    diversity(aggregate(mite, list(mite.env$Shrub), FUN=sum)[,-1]))
expect_equivalent(specnumber(mite, groups=mite.env$Shrub),
    specnumber(aggregate(mite, list(mite.env$Shrub), FUN=sum)[,-1]))

## check against Rényi entropy
expect_equal(log(specnumber(x)), unclass(renyi(x, scale=0)))
expect_equal(diversity(x), unclass(renyi(x, scale=1)))
expect_equal(log(diversity(x, "invsimpson")),
             unclass(renyi(x, scale=2)))
## ... and Tsallis entropy
expect_equal(specnumber(x) - 1, unclass(tsallis(x, scale=0)))
expect_equal(diversity(x), unclass(tsallis(x, scale=1)))
expect_equal(diversity(x, "simpson"), unclass(tsallis(x, scale=2)))

## Unbiased Simpson
expect_silent(usimp <- simpson.unb(x))
expect_true(all(usimp > diversity(x, "simpson")))
## check against Hurlbert's direct formula
tot <- rowSums(x)
expect_equal(rowSums(x/tot*(tot-x)/(tot-1)), usimp)
## Sums of expected sampling probability rarefied to 2 minus 1
expect_equal(rowSums(drarefy(x, 2)) - 1, usimp)

## diversity methods should work with vectors and drop 1-col/row data
## to vector, and give only one index value -- issue raised with PR
## #825.
k <- 3L
rmat <- mite[k,, drop=FALSE] # 1-row data.frame
cmat <- mite[,k, drop=FALSE] # 1-col data.frame
expect_equivalent(diversity(rmat), diversity(mite)[k])
expect_equivalent(diversity(cmat), diversity(mite, MARGIN=2)[k])
expect_equivalent(simpson.unb(rmat), rarefy(rmat, 2) - 1)
expect_equivalent(simpson.unb(cmat), rarefy(cmat, 2) - 1)
expect_equal(simpson.unb(rmat), rarefy(mite, 2)[k] - 1)
expect_equal(simpson.unb(cmat), rarefy(mite, 2, MARGIN=2)[k] - 1)
expect_equal(fisher.alpha(rmat), fisher.alpha(mite)[k])
expect_equal(fisher.alpha(cmat), fisher.alpha(mite, MARGIN=2)[k])
expect_equivalent(diversity(rmat), renyi(rmat)["1"])
expect_equivalent(diversity(cmat), renyi(cmat)["1"])
expect_equivalent(diversity(rmat), tsallis(rmat)["1"])
expect_equivalent(diversity(cmat), tsallis(cmat)["1"])
expect_equivalent(specnumber(rmat), specnumber(mite)[k])
## failed in 2.8.0: returned vector of 0/1 of length nrow(cmat)
expect_equivalent(specnumber(cmat), specnumber(mite, MARGIN=2)[k])
## rarefaction methods
expect_length(rarefy(rmat, 2), 1)
expect_length(rarefy(cmat, 2), 1)
expect_equivalent(sum(drarefy(rmat, 2)), rarefy(rmat, 2))
## rarecurve: see issue raised in PR #826
expect_warning(rar <- rarecurve(rmat, sample=50, step=20),
               "not evaluated at sample")
expect_equivalent(drop(rarefy(rmat, sample = attr(rar[[1]], "Subsample"))),
                  rar[[1]])
## rarecurve failed with column-matrix and plain vector in 2.8.0
expect_silent(rarecurve(cmat))
expect_silent(rarecurve(drop(rmat)))
expect_length(rareslope(rmat, 1), 1)
## failed in 2.8.0
expect_length(rareslope(cmat, 1), 1)

## fisher.alpha failed with extreme communities like one hugely
## abundant species or species singletons (one individual each). The
## results are meaningless, though, but will be calculated: issue #588
expect_silent(fisher.alpha(1e10)) # one species, very abundant, 1e11 fails
expect_warning(fisher.alpha(rep(1, 100)), "alpha arbitrarily high")
