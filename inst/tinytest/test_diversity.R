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
