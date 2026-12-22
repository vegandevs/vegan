# Permutation test of multivariate homogeneity of groups dispersions (variances)

Implements a permutation-based test of multivariate homogeneity of group
dispersions (variances) for the results of a call to
[`betadisper`](https://vegandevs.github.io/vegan/reference/betadisper.md).

## Usage

``` r
# S3 method for class 'betadisper'
permutest(x, pairwise = FALSE,
          permutations = 999,
          parallel = getOption("mc.cores"),
          ...)
```

## Arguments

- x:

  an object of class `"betadisper"`, the result of a call to
  `betadisper`.

- pairwise:

  logical; perform pairwise comparisons of group means?

- permutations:

  a list of control values for the permutations as returned by the
  function
  [`how`](https://gavinsimpson.github.io/permute/reference/how.html), or
  the number of permutations required, or a permutation matrix where
  each row gives the permuted indices. With complete enumeration,
  `observed = TRUE` in
  [`how`](https://gavinsimpson.github.io/permute/reference/how.html)
  includes the original ordering. Its statistic is counted once in the
  permutation p-values. Omit the identity row from an exhaustive plain
  matrix because the method adds the observed statistic when the matrix
  lacks the enumeration information supplied by permute.

- parallel:

  Number of parallel processes or a predefined socket cluster. With
  `parallel = 1` uses ordinary, non-parallel processing.

- ...:

  Arguments passed to other methods.

## Details

To test if one or more groups is more variable than the others, ANOVA of
the distances to group centroids can be performed and parametric theory
used to interpret the significance of F. An alternative is to use a
permutation test. For the overall F test, each observation is centred on
its group centroid or spatial median in principal coordinate space. The
centred observations are permuted among groups and the group centres,
distances and F statistic are recalculated for each permutation.

If every distance is equal to numerical precision, the groups have equal
mean distances and the permutation statistic is set to zero. If
within-group variation is zero and the means differ, the F statistic is
infinite. These conventions apply to the observed and permuted data.

With `pairwise = TRUE`, each pair is tested using only its own centred
observations. For each permutation the two centres and distances are
recalculated and the absolute pooled t statistic is compared with its
observed value. With two groups the squared t statistic equals the
omnibus F statistic. The output also gives the classical two-sided
t-test p-value.

For free permutations, including free permutations within fixed blocks
or plots, removing observations outside the pair from each permutation
cycle gives a free permutation of that pair within the same
restrictions. For other designs and for plain permutation matrices, only
rows that map the pair onto itself are used. The number of usable
permutations can therefore differ between pairs. A sampled set with no
usable row gives `NA` for that comparison. For a test of a particular
pair, a design defined on that pair can also be supplied to its
two-group analysis.

Tukey's Honest Significant Differences can be calculated between groups,
via
[`TukeyHSD.betadisper`](https://vegandevs.github.io/vegan/reference/betadisper.md).

## Value

`permutest.betadisper` returns a list of class `"permutest.betadisper"`
with the following components:

- tab:

  the ANOVA table which is an object inheriting from class
  `"data.frame"`.

- pairwise:

  a list with components `observed` and `permuted` containing the
  parametric and permutation p-values for pairwise comparisons of group
  mean distances, and `nperm` giving the number of usable permutation
  rows for each comparison.

- groups:

  character; the levels of the grouping factor.

- observed.index:

  the row of the permutation statistics corresponding to the original
  ordering, when explicitly included in the enumeration.

- control:

  a list, the result of a call to
  [`how`](https://gavinsimpson.github.io/permute/reference/how.html).

## References

Anderson, M.J. (2006) Distance-based tests for homogeneity of
multivariate dispersions. *Biometrics* **62(1)**, 245–253.

Anderson, M.J., Ellingsen, K.E. & McArdle, B.H. (2006) Multivariate
dispersion as a measure of beta diversity. *Ecology Letters* **9(6)**,
683–693.

## Author

Gavin L. Simpson

## See also

For the main fitting function see
[`betadisper`](https://vegandevs.github.io/vegan/reference/betadisper.md).
For an alternative approach to determining which groups are more
variable, see
[`TukeyHSD.betadisper`](https://vegandevs.github.io/vegan/reference/betadisper.md).

## Examples

``` r
data(varespec)

## Bray-Curtis distances between samples
dis <- vegdist(varespec)

## First 16 sites grazed, remaining 8 sites ungrazed
groups <- factor(c(rep(1,16), rep(2,8)), labels = c("grazed","ungrazed"))

## Calculate multivariate dispersions
mod <- betadisper(dis, groups)
mod
#> 
#>  Homogeneity of multivariate dispersions
#>  squared Bray distance
#> 
#> Call: betadisper(d = dis, group = groups)
#> 
#> No. of Positive Eigenvalues: 15
#> No. of Negative Eigenvalues: 8
#> 
#> Average distance to median:
#>   grazed ungrazed 
#>   0.3926   0.2706 
#> 
#> Eigenvalues for PCoA axes:
#> (Showing 8 of 23 eigenvalues)
#>  PCoA1  PCoA2  PCoA3  PCoA4  PCoA5  PCoA6  PCoA7  PCoA8 
#> 1.7552 1.1334 0.4429 0.3698 0.2454 0.1961 0.1751 0.1284 

## Perform test
anova(mod)
#> Analysis of Variance Table
#> 
#> Response: Distances
#>           Df  Sum Sq  Mean Sq F value  Pr(>F)  
#> Groups     1 0.07931 0.079307  4.6157 0.04295 *
#> Residuals 22 0.37801 0.017182                  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

## Permutation test for F
pmod <- permutest(mod, permutations = 99, pairwise = TRUE)

## Tukey's Honest Significant Differences
(mod.HSD <- TukeyHSD(mod))
#>   Tukey multiple comparisons of means
#>     95% family-wise confidence level
#> 
#> Fit: aov(formula = distances ~ group, data = df)
#> 
#> $group
#>                       diff        lwr          upr     p adj
#> ungrazed-grazed -0.1219429 -0.2396551 -0.004230784 0.0429478
#> 
plot(mod.HSD)
```
