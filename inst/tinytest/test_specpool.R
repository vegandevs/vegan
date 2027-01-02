### Extrapolated richness in specpool

data(dune)

## The standard error of the first-order jackknife comes from the
## species richness when each site is left out in turn.
n <- nrow(dune)
S <- sapply(seq_len(n), function(i) sum(colSums(dune[-i, ]) > 0))
expect_equal(specpool(dune)$jack1.se,
             sqrt((n - 1) / n * sum((S - mean(S))^2)))

## no variation if every site has the same number of unique species
expect_equal(specpool(cbind(1, diag(5)))$jack1.se, 0)
