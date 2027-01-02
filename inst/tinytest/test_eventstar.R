## Estar is the evenness at qstar: number of species, not of individuals
data(mite)
x <- mite[1:5,]
es <- eventstar(x)
expect_equal(es$Estar, sapply(1:5, function(i)
    unname(tsallis(x[i,], scales = es$qstar[i], norm = TRUE))))
expect_equal(eventstar(decostand(x, "total")), es, tolerance = 1e-4)
