# Species Accumulation Curves

Function `specaccum` finds species accumulation curves or the number of
species for a certain number of sampled sites or individuals.

## Usage

``` r
specaccum(comm, method = "exact", permutations = 100,
          conditioned =TRUE, gamma = "jack1",  w = NULL, subset, ...)
# S3 method for class 'specaccum'
plot(x, add = FALSE, random = FALSE, ci = 2, 
    ci.type = c("bar", "line", "polygon"), col = par("fg"), lty = 1,
    ci.col = col, ci.lty = 1, ci.length = 0, xlab, ylab = x$method, ylim,
    xvar = c("sites", "individuals", "effort"), ...)
# S3 method for class 'specaccum'
boxplot(x, add = FALSE, ...)
fitspecaccum(object, model, method = "random", ...)
# S3 method for class 'fitspecaccum'
plot(x, col = par("fg"), lty = 1, xlab = "Sites", 
    ylab = x$method, ...) 
# S3 method for class 'specaccum'
predict(object, newdata, interpolation = c("linear", "spline"), ...)
# S3 method for class 'fitspecaccum'
predict(object, newdata, ...)
specslope(object, at)
```

## Arguments

- comm:

  Community data set.

- method:

  Species accumulation method (partial match). Method `"collector"` adds
  sites in the order they happen to be in the data, `"random"` adds
  sites in random order, `"exact"` finds the expected (mean) species
  richness, `"coleman"` finds the expected richness following Coleman et
  al. 1982, and `"rarefaction"` finds the mean when accumulating
  individuals instead of sites.

- permutations:

  Number of permutations with `method = "random"`. Usually an integer
  giving the number permutations, but can also be a list of control
  values for the permutations as returned by the function
  [`how`](https://gavinsimpson.github.io/permute/reference/how.html), or
  a permutation matrix where each row gives the permuted indices.

- conditioned:

  Estimation of standard deviation is conditional on the empirical
  dataset for the exact SAC

- gamma:

  Method for estimating the total extrapolated number of species in the
  survey area by function
  [`specpool`](https://vegandevs.github.io/vegan/reference/specpool.md)

- w:

  Weights giving the sampling effort.

- subset:

  logical expression indicating sites (rows) to keep: missing values are
  taken as `FALSE`.

- x:

  A `specaccum` result object

- add:

  Add to an existing graph.

- random:

  Draw each random simulation separately instead of drawing their
  average and confidence intervals.

- ci:

  Multiplier used to get confidence intervals from standard deviation
  (standard error of the estimate). Value `ci = 0` suppresses drawing
  confidence intervals.

- ci.type:

  Type of confidence intervals in the graph: `"bar"` draws vertical
  bars, `"line"` draws lines, and `"polygon"` draws a shaded area.

- col:

  Colour for drawing lines.

- lty:

  line type (see [`par`](https://rdrr.io/r/graphics/par.html)).

- ci.col:

  Colour for drawing lines or filling the `"polygon"`.

- ci.lty:

  Line type for confidence intervals or border of the `"polygon"`.

- ci.length:

  Length of horizontal bars (in inches) at the end of vertical bars with
  `ci.type = "bar"`.

- xlab,ylab:

  Labels for `x` (defaults `xvar`) and `y` axis.

- ylim:

  the y limits of the plot.

- xvar:

  Variable used for the horizontal axis: `"individuals"` can be used
  only with `method = "rarefaction"`.

- object:

  Either a community data set or fitted `specaccum` model.

- model:

  Nonlinear regression model
  ([`nls`](https://rdrr.io/r/stats/nls.html)). See Details.

- newdata:

  Optional data used in prediction interpreted as number of sampling
  units (sites). If missing, fitted values are returned.

- interpolation:

  Interpolation method used with `newdata`.

- at:

  Number of plots where the slope is evaluated. Can be a real number.

- ...:

  Other parameters to functions.

## Details

Species accumulation curves (SAC) are used to compare diversity
properties of community data sets using different accumulator functions.
The classic method is `"random"` which finds the mean SAC and its
standard deviation from random permutations of the data, or subsampling
without replacement (Gotelli & Colwell 2001). The `"exact"` method finds
the expected SAC using sample-based rarefaction method that has been
independently developed numerous times (Chiarucci et al. 2008) and it is
often known as Mao Tau estimate (Colwell et al. 2012). The unconditional
standard deviation for the exact SAC represents a moment-based
estimation that is not conditioned on the empirical data set (sd for all
samples \> 0). The unconditional standard deviation is based on an
estimation of the extrapolated number of species in the survey area
(a.k.a. gamma diversity), as estimated by function
[`specpool`](https://vegandevs.github.io/vegan/reference/specpool.md).
The conditional standard deviation that was developed by Jari Oksanen
(not published, sd=0 for all samples). Method `"coleman"` finds the
expected SAC and its standard deviation following Coleman et al. (1982).
All these methods are based on sampling sites without replacement. In
contrast, the `method = "rarefaction"` finds the expected species
richness and its standard deviation by sampling individuals instead of
sites. It achieves this by applying function
[`rarefy`](https://vegandevs.github.io/vegan/reference/rarefy.md) with
number of individuals corresponding to average number of individuals per
site.

Methods `"random"` and `"collector"` can take weights (`w`) that give
the sampling effort for each site. The weights `w` do not influence the
order the sites are accumulated, but only the value of the sampling
effort so that not all sites are equal. The summary results are
expressed against sites even when the accumulation uses weights (methods
`"random"`, `"collector"`), or is based on individuals
(`"rarefaction"`). The actual sampling effort is given as item `Effort`
or `Individuals` in the printed result. For weighted `"random"` method
the effort refers to the average effort per site, or sum of weights per
number of sites. With weighted `method = "random"`, the averaged species
richness is found from linear interpolation of single random
permutations. Therefore at least the first value (and often several
first) have `NA` richness, because these values cannot be interpolated
in all cases but should be extrapolated. The `plot` function defaults to
display the results as scaled to sites, but this can be changed
selecting `xvar = "effort"` (weighted methods) or `xvar = "individuals"`
(with `method = "rarefaction"`).

The `summary` and `boxplot` methods are available for
`method = "random"`.

Function `predict` for `specaccum` can return the values corresponding
to `newdata`. With `method` `"exact"`, `"rarefaction"` and `"coleman"`
the function uses analytic equations for interpolated non-integer
values, and for other methods linear
([`approx`](https://rdrr.io/r/stats/approxfun.html)) or spline
([`spline`](https://rdrr.io/r/stats/splinefun.html)) interpolation. If
`newdata` is not given, the function returns the values corresponding to
the data. NB., the fitted values with `method="rarefaction"` are based
on rounded integer counts, but `predict` can use fractional non-integer
counts with `newdata` and give slightly different results.

Function `fitspecaccum` fits a nonlinear
([`nls`](https://rdrr.io/r/stats/nls.html)) self-starting species
accumulation model. The input `object` can be a result of `specaccum` or
a community in data frame. In the latter case the function first fits a
`specaccum` model and then proceeds with fitting the nonlinear model.
The function can apply a limited set of nonlinear regression models
suggested for species-area relationship (Dengler 2009). All these are
[`selfStart`](https://rdrr.io/r/stats/selfStart.html) models. The
permissible alternatives are `"arrhenius"`
([`SSarrhenius`](https://vegandevs.github.io/vegan/reference/SSarrhenius.md)),
`"gleason"`
([`SSgleason`](https://vegandevs.github.io/vegan/reference/SSarrhenius.md)),
`"gitay"`
([`SSgitay`](https://vegandevs.github.io/vegan/reference/SSarrhenius.md)),
`"lomolino"`
([`SSlomolino`](https://vegandevs.github.io/vegan/reference/SSarrhenius.md))
of vegan package. In addition the following standard R models are
available: `"asymp"`
([`SSasymp`](https://rdrr.io/r/stats/SSasymp.html)), `"gompertz"`
([`SSgompertz`](https://rdrr.io/r/stats/SSgompertz.html)),
`"michaelis-menten"`
([`SSmicmen`](https://rdrr.io/r/stats/SSmicmen.html)), `"logis"`
([`SSlogis`](https://rdrr.io/r/stats/SSlogis.html)), `"weibull"`
([`SSweibull`](https://rdrr.io/r/stats/SSweibull.html)). See these
functions for model specification and details.

When weights `w` were used the fit is based on accumulated effort and in
`model = "rarefaction"` on accumulated number of individuals. The `plot`
is still based on sites, unless other alternative is selected with
`xvar`.

Function `predict` for `fitspecaccum` uses
[`predict.nls`](https://rdrr.io/r/stats/predict.nls.html), and you can
pass all arguments to that function. In addition, `fitted`, `residuals`,
`nobs`, `coef`, `AIC`, `logLik` and `deviance` work on the result
object.

Function `specslope` evaluates the derivative of the species
accumulation curve at given number of sample plots, and gives the rate
of increase in the number of species. The function works with
`specaccum` result object when this is based on analytic models
`"exact"`, `"rarefaction"` or `"coleman"`, and with non-linear
regression results of `fitspecaccum`.

Nonlinear regression may fail for any reason, and some of the
`fitspecaccum` models are fragile and may not succeed.

## Value

Function `specaccum` returns an object of class `"specaccum"`, and
`fitspecaccum` a model of class `"fitspecaccum"` that adds a few items
to the `"specaccum"` (see the end of the list below):

- call :

  Function call.

- method:

  Accumulator method.

- sites:

  Number of sites. For `method = "rarefaction"` this is the number of
  sites corresponding to a certain number of individuals and generally
  not an integer, and the average number of individuals is also returned
  in item `individuals`.

- effort:

  Average sum of weights corresponding to the number of sites when model
  was fitted with argument `w`

- richness:

  The number of species corresponding to number of sites. With
  `method = "collector"` this is the observed richness, for other
  methods the average or expected richness.

- sd:

  The standard deviation of SAC (or its standard error). This is `NULL`
  in `method = "collector"`, and it is estimated from permutations in
  `method = "random"`, and from analytic equations in other methods.

- perm:

  Permutation results with `method = "random"` and `NULL` in other
  cases. Each column in `perm` holds one permutation.

- weights:

  Matrix of accumulated weights corresponding to the columns of the
  `perm` matrix when model was fitted with argument `w`.

- fitted, residuals, coefficients:

  Only in `fitspecacum`: fitted values, residuals and nonlinear model
  coefficients. For `method = "random"` these are matrices with a column
  for each random accumulation.

- models:

  Only in `fitspecaccum`: list of fitted
  [`nls`](https://rdrr.io/r/stats/nls.html) models (see Examples on
  accessing these models).

## References

Chiarucci, A., Bacaro, G., Rocchini, D. & Fattorini, L. (2008).
Discovering and rediscovering the sample-based rarefaction formula in
the ecological literature. *Commun. Ecol.* 9: 121–123.

Coleman, B.D, Mares, M.A., Willis, M.R. & Hsieh, Y. (1982). Randomness,
area and species richness. *Ecology* 63: 1121–1133.

Colwell, R.K., Chao, A., Gotelli, N.J., Lin, S.Y., Mao, C.X., Chazdon,
R.L. & Longino, J.T. (2012). Models and estimators linking
individual-based and sample-based rarefaction, extrapolation and
comparison of assemblages. *J. Plant Ecol.* 5: 3–21.

Dengler, J. (2009). Which function describes the species-area
relationship best? A review and empirical evaluation. *Journal of
Biogeography* 36, 728–744.

Gotelli, N.J. & Colwell, R.K. (2001). Quantifying biodiversity:
procedures and pitfalls in measurement and comparison of species
richness. *Ecol. Lett.* 4, 379–391.

## Author

Roeland Kindt <r.kindt@cgiar.org> and Jari Oksanen.

## Note

The SAC with `method = "exact"` was developed by Roeland Kindt, and its
standard deviation by Jari Oksanen (both are unpublished). The
`method = "coleman"` underestimates the SAC because it does not handle
properly sampling without replacement. Further, its standard deviation
does not take into account species correlations, and is generally too
low.

## See also

[`rarefy`](https://vegandevs.github.io/vegan/reference/rarefy.md) and
[`rrarefy`](https://vegandevs.github.io/vegan/reference/rarefy.md) are
related individual based models. Other accumulation models are
[`poolaccum`](https://vegandevs.github.io/vegan/reference/specpool.md)
for extrapolated richness, and
[`renyiaccum`](https://vegandevs.github.io/vegan/reference/renyi.md) and
[`tsallisaccum`](https://vegandevs.github.io/vegan/reference/tsallis.md)
for diversity indices. Underlying graphical functions are
[`boxplot`](https://rdrr.io/r/graphics/boxplot.html),
[`matlines`](https://rdrr.io/r/graphics/matplot.html),
[`segments`](https://rdrr.io/r/graphics/segments.html) and
[`polygon`](https://rdrr.io/r/graphics/polygon.html).

## Examples

``` r
data(BCI)
sp1 <- specaccum(BCI)
#> Warning: the standard deviation is zero
sp2 <- specaccum(BCI, "random")
sp2
#> Species Accumulation Curve
#> Accumulation method: random, with 100 permutations
#> Call: specaccum(comm = BCI, method = "random") 
#> 
#>                                                                              
#> Sites     1.00000   2.00000   3.00000   4.00000   5.00000   6.00000   7.00000
#> Richness 90.55000 122.45000 140.20000 151.25000 159.78000 166.13000 171.57000
#> sd        6.45634   7.03293   5.69955   5.54754   5.15924   5.11811   4.75937
#>                                                                               
#> Sites      8.00000   9.00000  10.00000  11.00000  12.00000  13.00000  14.00000
#> Richness 175.85000 179.62000 182.81000 185.66000 188.06000 190.35000 192.09000
#> sd         4.76811   4.40106   4.28456   4.14198   4.06219   3.87526   3.98759
#>                                                                              
#> Sites     15.0000  16.00000  17.00000  18.00000  19.00000  20.00000  21.00000
#> Richness 194.1600 195.71000 197.53000 198.87000 200.40000 201.76000 203.16000
#> sd         3.7409   3.82257   3.83881   3.86294   3.85075   3.62126   3.53259
#>                                                                              
#> Sites     22.00000  23.00000  24.00000  25.00000  26.0000  27.00000  28.00000
#> Richness 204.41000 205.87000 207.07000 208.19000 209.1800 210.24000 211.16000
#> sd         3.50208   3.64222   3.67974   3.42214   3.2918   3.15306   3.10334
#>                                                                             
#> Sites     29.00000  30.00000  31.0000  32.00000  33.00000  34.0000  35.00000
#> Richness 212.09000 212.89000 213.7300 214.54000 215.36000 216.0100 216.65000
#> sd         3.01878   2.84585   2.9877   2.88997   2.79798   2.7725   2.49191
#>                                                                               
#> Sites     36.00000  37.00000  38.00000  39.00000  40.00000  41.00000  42.00000
#> Richness 217.51000 218.17000 218.92000 219.62000 220.24000 220.79000 221.41000
#> sd         2.45153   2.32272   2.13049   2.12146   2.07009   1.97098   1.75289
#>                                                                               
#> Sites     43.00000  44.00000  45.00000  46.00000  47.00000  48.00000  49.00000
#> Richness 221.89000 222.42000 222.81000 223.25000 223.78000 224.19000 224.56000
#> sd         1.74017   1.54515   1.51554   1.26631   1.07853   0.97125   0.76963
#>             
#> Sites     50
#> Richness 225
#> sd         0
summary(sp2)
#>  1 sites          2 sites         3 sites         4 sites        
#>  Min.   : 77.00   Min.   :106.0   Min.   :125.0   Min.   :136.0  
#>  1st Qu.: 86.00   1st Qu.:117.0   1st Qu.:136.0   1st Qu.:147.0  
#>  Median : 91.00   Median :123.0   Median :140.0   Median :151.0  
#>  Mean   : 90.55   Mean   :122.5   Mean   :140.2   Mean   :151.2  
#>  3rd Qu.: 93.25   3rd Qu.:127.0   3rd Qu.:143.0   3rd Qu.:156.0  
#>  Max.   :109.00   Max.   :140.0   Max.   :157.0   Max.   :164.0  
#>  5 sites         6 sites         7 sites         8 sites        
#>  Min.   :147.0   Min.   :154.0   Min.   :159.0   Min.   :163.0  
#>  1st Qu.:157.0   1st Qu.:163.0   1st Qu.:169.0   1st Qu.:173.0  
#>  Median :160.0   Median :166.0   Median :172.0   Median :176.0  
#>  Mean   :159.8   Mean   :166.1   Mean   :171.6   Mean   :175.8  
#>  3rd Qu.:163.0   3rd Qu.:169.2   3rd Qu.:175.0   3rd Qu.:179.0  
#>  Max.   :172.0   Max.   :177.0   Max.   :181.0   Max.   :186.0  
#>  9 sites         10 sites        11 sites        12 sites       
#>  Min.   :165.0   Min.   :169.0   Min.   :173.0   Min.   :179.0  
#>  1st Qu.:176.0   1st Qu.:180.0   1st Qu.:183.8   1st Qu.:185.8  
#>  Median :180.0   Median :183.0   Median :185.5   Median :188.0  
#>  Mean   :179.6   Mean   :182.8   Mean   :185.7   Mean   :188.1  
#>  3rd Qu.:183.0   3rd Qu.:186.0   3rd Qu.:189.0   3rd Qu.:191.0  
#>  Max.   :189.0   Max.   :192.0   Max.   :195.0   Max.   :196.0  
#>  13 sites        14 sites        15 sites        16 sites       
#>  Min.   :182.0   Min.   :183.0   Min.   :186.0   Min.   :186.0  
#>  1st Qu.:188.0   1st Qu.:190.0   1st Qu.:192.0   1st Qu.:193.0  
#>  Median :190.0   Median :192.0   Median :194.0   Median :196.0  
#>  Mean   :190.3   Mean   :192.1   Mean   :194.2   Mean   :195.7  
#>  3rd Qu.:193.0   3rd Qu.:195.0   3rd Qu.:197.0   3rd Qu.:198.2  
#>  Max.   :199.0   Max.   :203.0   Max.   :204.0   Max.   :206.0  
#>  17 sites        18 sites        19 sites        20 sites       
#>  Min.   :190.0   Min.   :190.0   Min.   :190.0   Min.   :192.0  
#>  1st Qu.:195.0   1st Qu.:196.8   1st Qu.:198.0   1st Qu.:199.8  
#>  Median :198.0   Median :200.0   Median :201.0   Median :202.0  
#>  Mean   :197.5   Mean   :198.9   Mean   :200.4   Mean   :201.8  
#>  3rd Qu.:200.0   3rd Qu.:201.0   3rd Qu.:203.0   3rd Qu.:204.0  
#>  Max.   :208.0   Max.   :210.0   Max.   :211.0   Max.   :212.0  
#>  21 sites        22 sites        23 sites        24 sites       
#>  Min.   :192.0   Min.   :195.0   Min.   :197.0   Min.   :198.0  
#>  1st Qu.:201.0   1st Qu.:202.0   1st Qu.:204.0   1st Qu.:205.0  
#>  Median :203.0   Median :205.0   Median :206.0   Median :206.5  
#>  Mean   :203.2   Mean   :204.4   Mean   :205.9   Mean   :207.1  
#>  3rd Qu.:205.0   3rd Qu.:206.0   3rd Qu.:208.0   3rd Qu.:209.0  
#>  Max.   :212.0   Max.   :213.0   Max.   :215.0   Max.   :215.0  
#>  25 sites        26 sites        27 sites        28 sites       
#>  Min.   :200.0   Min.   :201.0   Min.   :202.0   Min.   :203.0  
#>  1st Qu.:206.0   1st Qu.:207.0   1st Qu.:208.0   1st Qu.:209.0  
#>  Median :208.0   Median :209.0   Median :210.0   Median :211.0  
#>  Mean   :208.2   Mean   :209.2   Mean   :210.2   Mean   :211.2  
#>  3rd Qu.:210.0   3rd Qu.:211.2   3rd Qu.:212.0   3rd Qu.:213.0  
#>  Max.   :216.0   Max.   :216.0   Max.   :218.0   Max.   :218.0  
#>  29 sites        30 sites        31 sites        32 sites       
#>  Min.   :204.0   Min.   :205.0   Min.   :205.0   Min.   :205.0  
#>  1st Qu.:210.0   1st Qu.:211.0   1st Qu.:212.0   1st Qu.:213.0  
#>  Median :212.0   Median :213.0   Median :214.0   Median :214.0  
#>  Mean   :212.1   Mean   :212.9   Mean   :213.7   Mean   :214.5  
#>  3rd Qu.:214.0   3rd Qu.:215.0   3rd Qu.:215.2   3rd Qu.:216.0  
#>  Max.   :218.0   Max.   :219.0   Max.   :220.0   Max.   :221.0  
#>  33 sites        34 sites      35 sites        36 sites        37 sites       
#>  Min.   :207.0   Min.   :209   Min.   :209.0   Min.   :210.0   Min.   :212.0  
#>  1st Qu.:214.0   1st Qu.:214   1st Qu.:215.0   1st Qu.:216.0   1st Qu.:216.8  
#>  Median :215.0   Median :216   Median :216.5   Median :217.0   Median :218.0  
#>  Mean   :215.4   Mean   :216   Mean   :216.7   Mean   :217.5   Mean   :218.2  
#>  3rd Qu.:217.0   3rd Qu.:218   3rd Qu.:219.0   3rd Qu.:219.0   3rd Qu.:220.0  
#>  Max.   :221.0   Max.   :222   Max.   :222.0   Max.   :222.0   Max.   :223.0  
#>  38 sites        39 sites        40 sites        41 sites       
#>  Min.   :214.0   Min.   :214.0   Min.   :215.0   Min.   :215.0  
#>  1st Qu.:217.8   1st Qu.:218.0   1st Qu.:219.0   1st Qu.:220.0  
#>  Median :219.0   Median :220.0   Median :221.0   Median :221.0  
#>  Mean   :218.9   Mean   :219.6   Mean   :220.2   Mean   :220.8  
#>  3rd Qu.:220.0   3rd Qu.:221.0   3rd Qu.:222.0   3rd Qu.:222.0  
#>  Max.   :223.0   Max.   :224.0   Max.   :224.0   Max.   :224.0  
#>  42 sites        43 sites        44 sites        45 sites       
#>  Min.   :216.0   Min.   :217.0   Min.   :218.0   Min.   :218.0  
#>  1st Qu.:220.0   1st Qu.:221.0   1st Qu.:222.0   1st Qu.:222.0  
#>  Median :222.0   Median :222.0   Median :223.0   Median :223.0  
#>  Mean   :221.4   Mean   :221.9   Mean   :222.4   Mean   :222.8  
#>  3rd Qu.:223.0   3rd Qu.:223.0   3rd Qu.:224.0   3rd Qu.:224.0  
#>  Max.   :224.0   Max.   :225.0   Max.   :225.0   Max.   :225.0  
#>  46 sites        47 sites        48 sites        49 sites        50 sites     
#>  Min.   :219.0   Min.   :220.0   Min.   :220.0   Min.   :222.0   Min.   :225  
#>  1st Qu.:222.0   1st Qu.:223.0   1st Qu.:224.0   1st Qu.:224.0   1st Qu.:225  
#>  Median :224.0   Median :224.0   Median :224.0   Median :225.0   Median :225  
#>  Mean   :223.2   Mean   :223.8   Mean   :224.2   Mean   :224.6   Mean   :225  
#>  3rd Qu.:224.0   3rd Qu.:225.0   3rd Qu.:225.0   3rd Qu.:225.0   3rd Qu.:225  
#>  Max.   :225.0   Max.   :225.0   Max.   :225.0   Max.   :225.0   Max.   :225  
plot(sp1, ci.type="poly", col="blue", lwd=2, ci.lty=0, ci.col="lightblue")
boxplot(sp2, col="yellow", add=TRUE, pch="+")

## Fit Lomolino model to the exact accumulation
mod1 <- fitspecaccum(sp1, "lomolino")
coef(mod1)
#>       Asym       xmid      slope 
#> 258.440682   2.442061   1.858694 
fitted(mod1)
#>  [1]  94.34749 121.23271 137.45031 148.83053 157.45735 164.31866 169.95946
#>  [8] 174.71115 178.78954 182.34254 185.47566 188.26658 190.77402 193.04337
#> [15] 195.11033 197.00350 198.74606 200.35705 201.85227 203.24499 204.54643
#> [22] 205.76612 206.91229 207.99203 209.01150 209.97609 210.89054 211.75903
#> [29] 212.58527 213.37256 214.12386 214.84180 215.52877 216.18692 216.81820
#> [36] 217.42437 218.00703 218.56767 219.10762 219.62811 220.13027 220.61514
#> [43] 221.08369 221.53679 221.97528 222.39991 222.81138 223.21037 223.59747
#> [50] 223.97327
plot(sp1)
## Add Lomolino model using argument 'add'
plot(mod1, add = TRUE, col=2, lwd=2)

## Fit Arrhenius models to all random accumulations
mods <- fitspecaccum(sp2, "arrh")
plot(mods, col="hotpink")
boxplot(sp2, col = "yellow", border = "blue", lty=1, cex=0.3, add= TRUE)

## Use nls() methods to the list of models
sapply(mods$models, AIC)
#>   [1] 309.8763 354.4239 319.2724 344.4317 341.1997 348.4169 351.9985 295.8989
#>   [9] 348.8609 323.6839 349.3955 346.8906 338.1247 310.1118 359.1077 359.0185
#>  [17] 334.4276 334.4161 288.2350 343.7168 325.8868 313.7966 302.9384 327.8317
#>  [25] 336.3292 350.3587 347.1046 323.5709 328.4897 324.7533 367.8376 366.6377
#>  [33] 330.3733 344.4964 317.0599 332.9111 338.8435 292.4496 284.8278 319.2445
#>  [41] 284.3322 337.7032 320.9373 364.4464 341.6031 333.9312 338.1766 332.0981
#>  [49] 341.1620 335.0312 299.9064 338.4619 343.1116 352.6244 346.6910 337.4880
#>  [57] 300.9702 323.4892 319.6225 315.4261 340.1498 344.0549 328.8252 344.2390
#>  [65] 335.9124 344.2043 353.0725 333.4820 341.7437 323.8532 324.8939 304.4682
#>  [73] 333.2427 328.2316 308.6654 315.2912 347.7755 311.4988 346.5819 322.1570
#>  [81] 322.4045 306.2576 337.1680 343.7890 337.9857 312.5112 340.9378 335.3350
#>  [89] 326.8000 334.5977 333.8067 313.4317 353.6854 309.4682 362.4430 288.6931
#>  [97] 297.0822 333.6010 333.0423 312.0498
```
