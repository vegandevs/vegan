# Extrapolated Species Richness in a Species Pool

The functions estimate the extrapolated species richness in a species
pool, or the number of unobserved species. Function `specpool` is based
on incidences in sample sites, and gives a single estimate for a
collection of sample sites (matrix). Function `estimateR` is based on
abundances (counts) on single sample site.

## Usage

``` r
specpool(x, pool, smallsample = TRUE)
estimateR(x, ...)
specpool2vect(X, index = c("jack1","jack2", "chao", "boot","Species"))
poolaccum(x, permutations = 100, minsize = 3)
estaccumR(x, permutations = 100, parallel = getOption("mc.cores"))
# S3 method for class 'poolaccum'
summary(object, display, alpha = 0.05, ...)
# S3 method for class 'poolaccum'
plot(x, ...)
```

## Arguments

- x:

  Data frame or matrix with species data or the analysis result for the
  `plot` function.

- pool:

  A vector giving a classification for pooling the sites in the species
  data. If missing, all sites are pooled together.

- smallsample:

  Use small sample correction \\(N-1)/N\\, where \\N\\ is the number of
  sites within the `pool`.

- X, object:

  A `specpool` result object.

- index:

  The selected index of extrapolated richness.

- permutations:

  Usually an integer giving the number permutations, but can also be a
  list of control values for the permutations as returned by the
  function
  [`how`](https://gavinsimpson.github.io/permute/reference/how.html), or
  a permutation matrix where each row gives the permuted indices.

- minsize:

  Smallest number of sampling units reported.

- parallel:

  Number of parallel processes or a predefined socket cluster. With
  `parallel = 1` uses ordinary, non-parallel processing. The parallel
  processing is done with parallel package.

- display:

  Indices to be displayed.

- alpha:

  Level of quantiles shown. This proportion will be left outside
  symmetric limits.

- ...:

  Other parameters (not used).

## Details

Many species will always remain unseen or undetected in a collection of
sample plots. The function uses some popular ways of estimating the
number of these unseen species and adding them to the observed species
richness (Palmer 1990, Colwell & Coddington 1994).

The incidence-based estimates in `specpool` use the frequencies of
species in a collection of sites. In the following, \\S_P\\ is the
extrapolated richness in a pool, \\S_0\\ is the observed number of
species in the collection, \\a_1\\ and \\a_2\\ are the number of species
occurring only in one or only in two sites in the collection, \\p_i\\ is
the frequency of species \\i\\, and \\N\\ is the number of sites in the
collection. The variants of extrapolated richness in `specpool` are:

|  |  |
|----|----|
| Chao | \\S_P = S_0 + \frac{a_1^2}{2 a_2}\frac{N-1}{N}\\ |
| Chao bias-corrected | \\S_P = S_0 + \frac{a_1(a_1-1)}{2(a_2+1)} \frac{N-1}{N}\\ |
| First order jackknife | \\S_P = S_0 + a_1 \frac{N-1}{N}\\ |
| Second order jackknife | \\S_P = S_0 + a_1 \frac{2N - 3}{N} - a_2 \frac{(N-2)^2}{N (N-1)}\\ |
| Bootstrap | \\S_P = S_0 + \sum\_{i=1}^{S_0} (1 - p_i)^N\\ |

`specpool` normally uses basic Chao equation, but when there are no
doubletons (\\a2=0\\) it switches to bias-corrected version. In that
case the Chao equation simplifies to \\S_0 + \frac{1}{2} a_1 (a_1-1)
\frac{N-1}{N}\\.

The abundance-based estimates in `estimateR` use counts (numbers of
individuals) of species in a single site. If called for a matrix or data
frame, the function will give separate estimates for each site. The two
variants of extrapolated richness in `estimateR` are bias-corrected Chao
and ACE (O'Hara 2005, Chiu et al. 2014). The Chao estimate is similar as
the bias corrected one above, but \\a_i\\ refers to the number of
species with abundance \\i\\ instead of number of sites, and the
small-sample correction is not used. The ACE estimate is defined as:

|  |  |
|----|----|
| ACE | \\S_P = S\_{abund} + \frac{S\_{rare}}{C\_{ace}}+ \frac{a_1}{C\_{ace}} \gamma^2\_{ace}\\ |
| where | \\C\_{ace} = 1 - \frac{a_1}{N\_{rare}}\\ |
|  | \\\gamma^2\_{ace} = \max \left\[ \frac{S\_{rare} \sum\_{i=1}^{10} i(i-1)a_i}{C\_{ace} N\_{rare} (N\_{rare} - 1)}-1, 0 \right\]\\ |

Here \\a_i\\ refers to number of species with abundance \\i\\ and
\\S\_{rare}\\ is the number of rare species, \\S\_{abund}\\ is the
number of abundant species, with an arbitrary threshold of abundance 10
for rare species, and \\N\_{rare}\\ is the number of individuals in rare
species.

Functions estimate the standard errors of the estimates. These only
concern the number of added species, and assume that there is no
variance in the observed richness. The equations of standard errors are
too complicated to be reproduced in this help page, but they can be
studied in the R source code of the function and are discussed in the
[`vignette`](https://rdrr.io/r/utils/vignette.html) that can be read
with the `browseVignettes("vegan")`. The standard error are based on the
following sources: Chiu et al. (2014) for the Chao estimates and Smith
and van Belle (1984) for the first-order Jackknife and the bootstrap
(second-order jackknife is still missing). For the variance estimator of
\\S\_{ace}\\ see O'Hara (2005).

Functions `poolaccum` and `estaccumR` are similar to
[`specaccum`](https://vegandevs.github.io/vegan/reference/specaccum.md),
but estimate extrapolated richness indices of `specpool` or `estimateR`
in addition to number of species for random ordering of sampling units.
Function `specpool` uses presence data and `estaccumR` count data. The
functions share `summary` and `plot` methods. The `summary` returns
quantile envelopes of permutations corresponding the given level of
`alpha` and standard deviation of permutations for each sample size.
NB., these are not based on standard deviations estimated within
`specpool` or `estimateR`, but they are based on permutations.

The `plot` function for accumulation models works both with `poolaccum`
and `estaccumR`. It draws the mean of accumulations against the number
of sites. [ggvegan](https://CRAN.R-project.org/package=ggvegan) provides
function `autoplot` that can also show the empirical confidence
intervals of accumulations.

## Value

Function `specpool` returns a data frame with entries for observed
richness and each of the indices for each class in `pool` vector. The
utility function `specpool2vect` maps the pooled values into a vector
giving the value of selected `index` for each original site. Function
`estimateR` returns the estimates and their standard errors for each
site. Functions `poolaccum` and `estimateR` return matrices of
permutation results for each richness estimator, the vector of sample
sizes and a table of `means` of permutations for each estimator.

## References

Chao, A. (1987). Estimating the population size for capture-recapture
data with unequal catchability. *Biometrics* 43, 783–791.

Chiu, C.H., Wang, Y.T., Walther, B.A. & Chao, A. (2014). Improved
nonparametric lower bound of species richness via a modified Good-Turing
frequency formula. *Biometrics* 70, 671–682.

Colwell, R.K. & Coddington, J.A. (1994). Estimating terrestrial
biodiversity through extrapolation. *Phil. Trans. Roy. Soc. London* B
345, 101–118.

O'Hara, R.B. (2005). Species richness estimators: how many species can
dance on the head of a pin? *J. Anim. Ecol.* 74, 375–386.

Palmer, M.W. (1990). The estimation of species richness by
extrapolation. *Ecology* 71, 1195–1198.

Smith, E.P & van Belle, G. (1984). Nonparametric estimation of species
richness. *Biometrics* 40, 119–129.

## Author

Bob O'Hara (`estimateR`) and Jari Oksanen.

## Note

The functions are based on assumption that there is a species pool: The
community is closed so that there is a fixed pool size \\S_P\\. In
general, the functions give only the lower limit of species richness:
the real richness is \\S \>= S_P\\, and there is a consistent bias in
the estimates. Even the bias-correction in Chao only reduces the bias,
but does not remove it completely (Chiu et al. 2014).

Optional small sample correction was added to `specpool` in vegan 2.2-0.
It was not used in the older literature (Chao 1987), but it is
recommended recently (Chiu et al. 2014).

## See also

[`veiledspec`](https://vegandevs.github.io/vegan/reference/fisherfit.md),
[`diversity`](https://vegandevs.github.io/vegan/reference/diversity.md),
[`beals`](https://vegandevs.github.io/vegan/reference/beals.md),
[`specaccum`](https://vegandevs.github.io/vegan/reference/specaccum.md).

## Examples

``` r
data(dune)
data(dune.env)
pool <- with(dune.env, specpool(dune, Management))
pool
#>    Species     chao   chao.se    jack1 jack1.se    jack2     boot  boot.se n
#> BF      16 17.19048 1.5895675 19.33333 2.211083 19.83333 17.74074 1.646379 3
#> HF      21 21.51429 0.9511693 23.40000 1.876166 22.05000 22.56864 1.821518 5
#> NM      21 22.87500 2.1582871 26.00000 3.291403 25.73333 23.77696 2.300982 6
#> SF      21 29.88889 8.6447967 27.66667 3.496029 31.40000 23.99496 1.850288 6
op <- par(mfrow=c(1,2))
boxplot(specnumber(dune) ~ Management, data = dune.env,
        col = "hotpink", border = "cyan3")
boxplot(specnumber(dune)/specpool2vect(pool) ~ Management,
        data = dune.env, col = "hotpink", border = "cyan3")

par(op)
data(BCI)
## Accumulation model
pool <- poolaccum(BCI)
summary(pool, display = "chao")
#> $chao
#>        N     Chao     2.5%    97.5%   Std.Dev
#>  [1,]  3 164.0527 142.6165 183.4843 10.180055
#>  [2,]  4 175.9238 158.3218 200.0450 11.149368
#>  [3,]  5 182.9916 163.5882 208.3321 11.561505
#>  [4,]  6 191.1367 167.1878 220.7179 13.303700
#>  [5,]  7 195.2765 174.7566 221.7431 12.155817
#>  [6,]  8 198.8927 179.1358 223.2097 12.200910
#>  [7,]  9 203.5074 184.3797 223.5691 11.569760
#>  [8,] 10 206.4628 185.7847 229.7953 12.230786
#>  [9,] 11 209.6791 189.8527 237.5973 12.667581
#> [10,] 12 212.1359 190.9754 238.9508 13.006710
#> [11,] 13 214.0261 191.8361 237.7313 12.842748
#> [12,] 14 217.4660 193.9525 243.4215 12.738876
#> [13,] 15 218.6869 196.8422 245.1601 13.355126
#> [14,] 16 220.5198 199.8438 245.7974 13.154216
#> [15,] 17 222.4017 200.5971 256.8167 14.345243
#> [16,] 18 224.0894 203.2940 254.7447 13.787432
#> [17,] 19 224.9973 204.4078 255.1069 13.970230
#> [18,] 20 226.5162 207.1870 252.1606 13.199327
#> [19,] 21 227.7849 209.0870 254.2530 13.435645
#> [20,] 22 229.1512 209.6936 258.9449 14.135329
#> [21,] 23 231.6023 210.8196 265.8754 13.946026
#> [22,] 24 233.5448 212.5615 266.3611 14.743467
#> [23,] 25 234.3506 215.8265 270.3553 14.186505
#> [24,] 26 235.3881 217.1392 269.8725 13.430964
#> [25,] 27 236.0416 216.0479 264.0451 12.708035
#> [26,] 28 236.4194 217.1728 265.5917 12.727277
#> [27,] 29 235.5981 217.4166 255.6603  9.539182
#> [28,] 30 237.0123 217.8531 257.8386 10.696534
#> [29,] 31 237.7519 221.0929 260.3183 10.735358
#> [30,] 32 236.8551 222.8128 258.2527  9.582626
#> [31,] 33 236.8410 222.7189 258.0801  9.513394
#> [32,] 34 237.1978 222.5209 260.5276  9.760405
#> [33,] 35 237.1710 224.4248 261.6758  8.905096
#> [34,] 36 237.6026 223.8997 266.5205 10.084805
#> [35,] 37 237.7033 225.1848 264.3466 10.699729
#> [36,] 38 237.6140 225.8369 256.8580  8.246896
#> [37,] 39 237.6824 226.2564 253.6449  7.534236
#> [38,] 40 237.7363 226.6202 253.5181  7.608143
#> [39,] 41 238.0341 226.5110 256.1970  7.391526
#> [40,] 42 238.3389 227.3738 252.1870  7.006650
#> [41,] 43 238.3494 228.2779 252.4420  6.771167
#> [42,] 44 238.3315 227.0276 253.5390  6.462863
#> [43,] 45 237.9699 230.0099 250.2272  5.696012
#> [44,] 46 237.5652 229.4505 247.6987  4.467367
#> [45,] 47 237.3579 231.8090 248.7099  4.260025
#> [46,] 48 236.9375 232.3132 245.8564  3.199475
#> [47,] 49 236.5885 233.7959 245.4082  2.401868
#> [48,] 50 236.3732 236.3732 236.3732  0.000000
#> 
#> attr(,"class")
#> [1] "summary.poolaccum"
plot(pool)  ## use ggvegan::autoplot to show CI envelope

## Quantitative model
estimateR(BCI[1:5,])
#>                   1          2          3          4          5
#> S.obs     93.000000  84.000000  90.000000  94.000000 101.000000
#> S.chao1  117.473684 117.214286 141.230769 111.550000 136.000000
#> se.chao1  11.583785  15.918953  23.001405   8.919663  15.467344
#> S.ACE    122.848959 117.317307 134.669844 118.729941 137.114088
#> se.ACE     5.736054   5.571998   6.191618   5.367571   5.848474
```
