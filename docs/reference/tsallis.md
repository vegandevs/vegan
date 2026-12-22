# Tsallis Diversity and Corresponding Accumulation Curves

Function `tsallis` find Tsallis diversities with any scale or the
corresponding evenness measures. Function `tsallisaccum` finds these
statistics with accumulating sites.

## Usage

``` r
tsallis(x, scales = seq(0, 2, 0.2), norm = FALSE, hill = FALSE)
tsallisaccum(x, scales = seq(0, 2, 0.2), permutations = 100, 
   raw = FALSE, subset, ...)
# S3 method for class 'tsallisaccum'
persp(x, theta = 220, phi = 15, col = heat.colors(100), zlim, ...)
```

## Arguments

- x:

  Community data matrix or plotting object.

- scales:

  Scales of Tsallis diversity.

- norm:

  Logical, if `TRUE` diversity values are normalized by their maximum
  (diversity value at equiprobability conditions).

- hill:

  Calculate Hill numbers.

- permutations:

  Usually an integer giving the number permutations, but can also be a
  list of control values for the permutations as returned by the
  function
  [`how`](https://gavinsimpson.github.io/permute/reference/how.html), or
  a permutation matrix where each row gives the permuted indices.

- raw:

  If `FALSE` then return summary statistics of permutations, and if TRUE
  then returns the individual permutations.

- subset:

  logical expression indicating sites (rows) to keep: missing values are
  taken as `FALSE`.

- theta, phi:

  angles defining the viewing direction. `theta` gives the azimuthal
  direction and `phi` the colatitude.

- col:

  Colours used for surface.

- zlim:

  Limits of vertical axis.

- ...:

  Other arguments which are passed to `tsallis` and to graphical
  functions.

## Details

The Tsallis diversity (also equivalent to Patil and Taillie diversity)
is a one-parametric generalised entropy function, defined as:

\$\$H_q = \frac{1}{q-1} (1-\sum\_{i=1}^S p_i^q)\$\$

where \\q\\ is a scale parameter, \\S\\ the number of species in the
sample (Tsallis 1988, Tothmeresz 1995). This diversity is concave for
all \\q\>0\\, but non-additive (Keylock 2005). For \\q=0\\ it gives the
number of species minus one, as \\q\\ tends to 1 this gives Shannon
diversity, for \\q=2\\ this gives the Simpson index (see function
[`diversity`](https://vegandevs.github.io/vegan/reference/diversity.md)).

If `norm = TRUE`, `tsallis` gives values normalized by the maximum:

\$\$H_q(max) = \frac{S^{1-q}-1}{1-q}\$\$

where \\S\\ is the number of species. As \\q\\ tends to 1, maximum is
defined as \\ln(S)\\.

If `hill = TRUE`, `tsallis` gives Hill numbers (numbers equivalents, see
Jost 2007):

\$\$D_q = (1-(q-1) H)^{1/(1-q)}\$\$

Details on plotting methods and accumulating values can be found on the
help pages of the functions
[`renyi`](https://vegandevs.github.io/vegan/reference/renyi.md) and
[`renyiaccum`](https://vegandevs.github.io/vegan/reference/renyi.md).

## Value

Function `tsallis` returns a data frame of selected indices, or a vector
if only one index is requested. Function `tsallisaccum` with argument
`raw = FALSE` returns a three-dimensional array, where the first
dimension are the accumulated sites, second dimension are the diversity
scales, and third dimension are the summary statistics `mean`, `stdev`,
`min`, `max`, `Qnt 0.025` and `Qnt 0.975`. With argument `raw = TRUE`
the statistics on the third dimension are replaced with individual
permutation results.

## References

Tsallis, C. (1988) Possible generalization of Boltzmann-Gibbs
statistics. *J. Stat. Phis.* 52, 479–487.

Tothmeresz, B. (1995) Comparison of different methods for diversity
ordering. *Journal of Vegetation Science* **6**, 283–290.

Patil, G. P. and Taillie, C. (1982) Diversity as a concept and its
measurement. *J. Am. Stat. Ass.* **77**, 548–567.

Keylock, C. J. (2005) Simpson diversity and the Shannon-Wiener index as
special cases of a generalized entropy. *Oikos* **109**, 203–207.

Jost, L (2007) Partitioning diversity into independent alpha and beta
components. *Ecology* **88**, 2427–2439.

## Author

Péter Sólymos, <solymos@ualberta.ca>, based on the code of Roeland Kindt
and Jari Oksanen written for `renyi`

## See also

Accumulation routines are based on functions
[`renyi`](https://vegandevs.github.io/vegan/reference/renyi.md) and
[`renyiaccum`](https://vegandevs.github.io/vegan/reference/renyi.md),
and can be plotted with functions
[`plot.renyi`](https://vegandevs.github.io/vegan/reference/renyi.md) and
[`plot.renyiaccum`](https://vegandevs.github.io/vegan/reference/renyi.md).
Alternative plots are provided by
[ggvegan](https://CRAN.R-project.org/package=ggvegan). An object of
class `tsallisaccum` can be displayed with dynamic 3D function
`rgl.renyiaccum` in the vegan3d package. See also settings for
[`persp`](https://rdrr.io/r/graphics/persp.html).

## Examples

``` r
data(BCI)
i <- sample(nrow(BCI), 12)
x1 <- tsallis(BCI[i,])
x1
#>      0      0.2      0.4       0.6      0.8        1      1.2      1.4      1.6
#> 12  83 37.71285 18.51298  9.908623 5.800306 3.698414 2.543635 1.863626 1.436691
#> 13  92 41.98171 20.60707 10.962969 6.342501 3.982373 2.694847 1.945425 1.481616
#> 5  100 44.20598 21.17686 11.081257 6.350040 3.969940 2.683412 1.937940 1.477217
#> 6   84 38.12708 18.76185 10.079558 5.917679 3.776575 2.594218 1.895693 1.456750
#> 49  90 40.07436 19.37264 10.256218 5.958648 3.778851 2.587992 1.889436 1.452206
#> 22  90 40.16368 19.41416 10.256297 5.939677 3.755413 2.566788 1.872586 1.439722
#> 32  87 39.46244 19.31897 10.289732 5.982060 3.784873 2.584344 1.882462 1.445176
#> 17  92 40.88788 19.62643 10.291830 5.926929 3.736897 2.553271 1.864739 1.435868
#> 23  98 44.40473 21.59625 11.375711 6.520517 4.062575 2.732882 1.964464 1.491646
#> 41 101 45.01956 21.66615 11.353495 6.499317 4.052495 2.729799 1.964435 1.492566
#> 45  80 35.98439 17.64135  9.493581 5.607534 3.609518 2.502487 1.844372 1.427545
#> 31  76 35.26124 17.71995  9.696240 5.776095 3.724967 2.576328 1.890329 1.455856
#>         1.8         2
#> 12 1.152998 0.9550599
#> 13 1.178033 0.9692075
#> 5  1.175553 0.9678267
#> 6  1.165447 0.9627557
#> 49 1.162505 0.9609552
#> 22 1.153640 0.9548316
#> 32 1.156659 0.9565267
#> 17 1.152122 0.9545126
#> 23 1.183553 0.9723529
#> 41 1.184546 0.9731442
#> 45 1.148577 0.9528853
#> 31 1.165972 0.9635807
plot(x1)

diversity(BCI[i,],"simpson") == x1[["2"]]
#>   12   13    5    6   49   22   32   17   23   41   45   31 
#> TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE 
x2 <- tsallis(BCI[i,], norm=TRUE)
x2
#>    0       0.2       0.4       0.6       0.8         1       1.2       1.4
#> 12 1 0.8971858 0.8367628 0.8114291 0.8136186 0.8347024 0.8655269 0.8980648
#> 13 1 0.9185048 0.8723405 0.8549707 0.8595970 0.8786069 0.9042012 0.9298883
#> 5  1 0.9038026 0.8502581 0.8308757 0.8372445 0.8602030 0.8904867 0.9204832
#> 6  1 0.8982417 0.8415624 0.8207355 0.8267494 0.8500724 0.8812777 0.9126352
#> 49 1 0.8925852 0.8316222 0.8082153 0.8134945 0.8377231 0.8709199 0.9046665
#> 22 1 0.8945746 0.8334045 0.8082215 0.8109045 0.8325271 0.8637842 0.8965990
#> 32 1 0.9035303 0.8473994 0.8239937 0.8259777 0.8453403 0.8737041 0.9037309
#> 17 1 0.8945733 0.8308281 0.8026305 0.8032747 0.8244489 0.8566981 0.8913214
#> 23 1 0.9228895 0.8782744 0.8611017 0.8654544 0.8841064 0.9093061 0.9344888
#> 41 1 0.9130269 0.8644349 0.8473152 0.8541311 0.8762204 0.9047063 0.9323803
#> 45 1 0.8821127 0.8163126 0.7912066 0.7963976 0.8213811 0.8559075 0.8914611
#> 31 1 0.9012670 0.8472634 0.8281644 0.8347227 0.8575355 0.8875792 0.9175864
#>          1.6       1.8         2
#> 12 0.9269514 0.9498277 0.9665666
#> 13 0.9516896 0.9681999 0.9797424
#> 5  0.9456409 0.9644767 0.9775050
#> 6  0.9393927 0.9598144 0.9742171
#> 49 0.9336632 0.9558968 0.9716325
#> 22 0.9256369 0.9486075 0.9654409
#> 32 0.9304962 0.9518103 0.9675213
#> 17 0.9223038 0.9469046 0.9648877
#> 23 0.9556498 0.9714412 0.9822749
#> 41 0.9550896 0.9716606 0.9827793
#> 45 0.9225835 0.9470176 0.9647964
#> 31 0.9431243 0.9625793 0.9762594
plot(x2)

mod1 <- tsallisaccum(BCI)
persp(mod1)

plot(mod1)

mod2 <- tsallisaccum(BCI, norm=TRUE)
persp(mod2, theta=100, phi=30)
```
