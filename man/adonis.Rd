\encoding{UTF-8}
\name{adonis}
\alias{adonis2}

\title{Permutational Multivariate Analysis of Variance Using Distance
  Matrices}

\description{Analysis of variance using distance matrices --- for
  partitioning distance matrices among sources of variation and fitting
  linear models (e.g., factors, polynomial regression) to distance 
  matrices; uses a permutation test with pseudo-\eqn{F} ratios.}

\usage{
adonis2(formula, data, permutations = 999, method = "bray",
    sqrt.dist = FALSE, add = FALSE, by = NULL,
    parallel = getOption("mc.cores"), na.action = na.fail,
    strata = NULL, ..., permustat = c("pseudo-F", "modified-F"),
    groups = NULL, return = c("anova", "model"))
}

\arguments{

  \item{formula}{Model formula. The function can be called only with the
    formula interface. Most usual features of \code{\link{formula}}
    hold, especially as defined in \code{\link{cca}} and
    \code{\link{rda}}. The LHS must be either a community data matrix or
    a dissimilarity matrix, e.g., from \code{\link{vegdist}} or
    \code{\link{dist}}.  If the LHS is a data matrix, function
    \code{\link{vegdist}} will be used to find the dissimilarities. The
    RHS defines the independent variables. These can be continuous
    variables or factors, they can be transformed within the formula,
    and they can have interactions as in a typical
    \code{\link{formula}}. The RHS can have a special term
    \code{Condition} that defines variables to be \dQuote{partialled out}
    before constraints, just like in \code{\link{dbrda}} or
    \code{\link{cca}}. This allows the use of partial `adonis2`.}

  \item{data}{ the data frame for the independent variables, with rows
    in the same order as the community data matrix or dissimilarity
    matrix named on the LHS of \code{formula}.}
  \item{permutations}{a list of control values for the permutations
    as returned by the function \code{\link[permute]{how}}, or the
    number of permutations required, or a permutation matrix where each
    row gives the permuted indices.}
  \item{method}{ the name of any method used in \code{\link{vegdist}} to
    calculate pairwise distances if the left hand side of the
    \code{formula} was a data frame or a matrix. }
  \item{sqrt.dist}{Take square root of dissimilarities. This often
    euclidifies dissimilarities.}
  \item{add}{Add a constant to the non-diagonal dissimilarities such
    that all eigenvalues are non-negative in the underlying Principal
    Co-ordinates Analysis (see \code{\link{wcmdscale}} for
    details). Choice \code{"lingoes"} (or \code{TRUE}) use the
    recommended method of Legendre & Anderson (1999: \dQuote{method
    1}) and \code{"cailliez"} uses their \dQuote{method 2}.}
  \item{by}{\code{by = NULL} will assess the overall significance of all
    terms together, \code{by = "terms"} will assess significance for each
    term (sequentially from first to last), setting \code{by = "margin"}
    will assess the marginal effects of the terms (each marginal term
    analysed in a model with all other variables), \code{by = "onedf"}
    will analyse one-degree-of-freedom contrasts sequentially. The
    argument is passed on to \code{\link{anova.cca}}.}
  \item{parallel}{Number of parallel processes or a predefined socket
    cluster.  With \code{parallel = 1} uses ordinary, non-parallel
    processing. The parallel processing is done with \pkg{parallel}
    package.}
  \item{na.action}{Handling of missing values on the right-hand-side
    of the formula (see \code{\link{na.fail}} for explanation and
    alternatives). Missing values are not allowed on the
    left-hand-side. NB, argument \code{subset} is not implemented.}

  \item{strata}{Groups within which to constrain permutations. The
    traditional non-movable strata are set as Blocks in the
    \CRANpkg{permute} package, but some more flexible alternatives may
    be more appropriate.}

  \item{permustat}{The permutation statistic. The default
    \code{"pseudo-F"} retains the ordinary pseudo-\eqn{F} test.
    \code{"modified-F"} compares groups while allowing their
    within-group variation (dispersion) to differ. The argument name must be
    supplied in full.}

  \item{groups}{A factor identifying the groups to compare when
    \code{permustat = "modified-F"}. For a formula containing a single
    factor, that factor is used automatically. For a model with several
    factors and all their interactions, supply a factor identifying each
    combination of factor levels, for example \code{interaction(A, B)}
    for the model \code{Y ~ A * B}. See Details for the supported models.}
  \item{return}{Return the usual permutation ANOVA table, or retain the
    fitted distance model with \code{return = "model"} to run tests
    later with \code{\link{anova.cca}} or \code{\link{ordicomparisons}}.}

  \item{\dots}{Other arguments passed to \code{\link{vegdist}}.}
}

\details{

\code{adonis2} is a function for the analysis and partitioning sums of
squares using dissimilarities. The function is based on the principles
of McArdle & Anderson (2001) and can perform sequential, marginal and
overall tests. The function also allows using additive constants or
squareroot of dissimilarities to avoid negative eigenvalues, but can
also handle semimetric indices (such as Bray-Curtis) that produce
negative eigenvalues. The \code{adonis2} tests are identical to
\code{\link{anova.cca}} of \code{\link{dbrda}}. With Euclidean
distances, the tests are also identical to \code{\link{anova.cca}} of
\code{\link{rda}}.

With \code{return = "model"}, \code{adonis2} fits the model without
running a permutation test. It warns if you supply \code{permutations},
\code{by}, \code{parallel}, \code{strata}, \code{permustat} or
\code{groups}. These arguments do not set defaults for later tests.
Specify the permutation design each time you run a test. For example,
to restrict permutations to plots within sites, use
\code{anova(fit, permutations = how(blocks = site))}.
For a modified pseudo-\eqn{F} test, specify both
\code{permustat = "modified-F"} and \code{groups} in \code{anova},
even for a single factor. Comparisons with \code{ordicomparisons}
always use the ordinary pseudo-\eqn{F} statistic.

With \code{permustat = "modified-F"}, the modified pseudo-\eqn{F}
statistic of Anderson et al. (2017) compares all groups in a one-way
analysis, allowing their within-group variation to differ. A model
containing several factors and all their interactions can also be used
for an overall test, treating each combination of factor levels as a
group. For example, \code{Y ~ A * B} with
\code{groups = interaction(A, B)} gives the same overall test as a
one-way analysis using the combined grouping factor. Supply this factor
in \code{groups}; it does not need to be added to the model formula.
All factors are treated as fixed. Separate tests of individual factors
or interactions are not currently supported.

There must be at least two groups and at least two observations in every
group. The modified test does not support continuous predictors, models
that omit interactions between factors, \code{Condition} terms,
\code{by} tests, or \code{model = "full"} permutations. Tests for mixed
or random-factor models would require further development.
The modified test is not available for \code{cca} or \code{capscale}.
Chi-square dissimilarities can instead be supplied explicitly to
\code{adonis2} or \code{dbrda} when those dissimilarities are appropriate
for the analysis.

The modified test uses the same between-group and within-group sums of
squares as the ordinary pseudo-\eqn{F} test. Instead of pooling
within-group variation across all observations, it estimates variation
separately for each group and combines these estimates using weights
based on group sizes. The test statistic is recalculated for every
permutation.

The residual degrees of freedom reported for the modified test use the
Brown--Forsythe/Satterthwaite approximation and may be non-integer.
The residual and total sums of squares, and hence \eqn{R^2}, retain
their usual definitions.

For a one-way model with a single response variable (and Euclidean
distances for distance-based analyses), \code{permustat = "modified-F"}
reduces to the Brown--Forsythe statistic for testing equality of group
means under unequal variances. This differs from Welch's test used by
\code{\link[stats]{oneway.test}} with \code{var.equal = FALSE}.
With two groups, the modified statistic equals the square of Welch's
\eqn{t} statistic from \code{\link[stats]{t.test}}, and its effective
denominator degrees of freedom agree with those of Welch's test.
With three or more groups, the statistics and denominator degrees of
freedom generally differ because the Brown--Forsythe and Welch methods
use different variance weighting and degrees-of-freedom approximations.
The univariate Brown--Forsythe statistic and denominator degrees of
freedom can be compared with \code{onewaytests::bf.test()}, described by
Dag et al. (2018).

The function partitions sums of squares of a multivariate data set,
and they are directly analogous to MANOVA (multivariate analysis of
variance). McArdle and Anderson (2001) and Anderson (2001) refer to
the method as \dQuote{permutational MANOVA} (formerly
\dQuote{nonparametric MANOVA}). Further, as the inputs are linear
predictors, and a response matrix of an arbitrary number of columns,
they are a robust alternative to both parametric MANOVA and to
ordination methods for describing how variation is attributed to
different experimental treatments or uncontrolled covariates. The
method is also analogous to distance-based redundancy analysis and
algorithmically similar to \code{\link{dbrda}} (Legendre and Anderson
1999), and provides an alternative to AMOVA (nested analysis of
molecular variance, Excoffier, Smouse, and Quattro, 1992; \code{amova}
in the \pkg{ade4} package) for both crossed and nested factors.

}

\value{

  With \code{return = "anova"}, the function returns an
  \code{\link{anova.cca}} result object with a
  new column for partial \eqn{R^2}{R-squared}: This is the proportion
  of sum of squares from the total, and in marginal models
  (\code{by = "margin"}) the \eqn{R^2}{R-squared} terms do not add up to
  1.

  With \code{return = "model"}, the function returns an object of
  class \code{"adonis2_fit"} that inherits from \code{"dbrda"},
  \code{"rda"}, and \code{"cca"}. You can extract the fitted formula,
  update the model, calculate \code{\link{RsquareAdj}} and obtain
  fitted and residual dissimilarities with \code{fitted} and
  \code{residuals}. With non-Euclidean dissimilarities, some squared
  distances can be negative. Taking their square roots gives \code{NaN}.
  Use \code{type = "working"} to extract the corresponding centred
  matrices.

  A retained model has no ordination scores or eigenvalues. Use
  \code{\link{dbrda}} if you need to plot the ordination, predict
  scores, or test individual axes.

}

\note{Anderson (2001, Fig. 4) warns that the method may confound
  location and dispersion effects: significant differences may be caused
  by different within-group variation (dispersion) instead of different
  mean values of the groups (see Warton et al. 2012 for a general
  analysis). However, it seems that \code{adonis2} is less sensitive to
  dispersion effects than some of its alternatives (\code{\link{anosim}},
  \code{\link{mrpp}}). Function \code{\link{betadisper}} is a sister
  function to \code{adonis2} to study the differences in dispersion
  within the same geometric framework.
}

\references{
Anderson, M.J. 2001. A new method for non-parametric multivariate
analysis of variance. \emph{Austral Ecology}, \strong{26}: 32--46.

Anderson, M.J., Walsh, D.C.I., Clarke, K.R., Gorley, R.N. and Guerra-
Castro, E. 2017. Some solutions to the multivariate Behrens--Fisher
problem for dissimilarity-based analyses. \emph{Australian & New Zealand
Journal of Statistics}, \strong{59}: 57--79.

Dag, O., Dolgun, A. and Konar, N.M. (2018). onewaytests: An R Package
for One-Way Tests in Independent Groups Designs. \emph{The R Journal},
\strong{10}(1): 175--199.
\url{https://journal.r-project.org/articles/RJ-2018-022/}.

Excoffier, L., P.E. Smouse, and J.M. Quattro. 1992. Analysis of
molecular variance inferred from metric distances among DNA haplotypes:
Application to human mitochondrial DNA restriction data. \emph{Genetics},
\strong{131}:479--491.

Legendre, P. and M.J. Anderson. 1999. Distance-based redundancy
analysis: Testing multispecies responses in multifactorial ecological
experiments. \emph{Ecological Monographs}, \strong{69}:1--24.

McArdle, B.H.  and M.J. Anderson. 2001. Fitting multivariate models to
community data: A comment on distance-based redundancy
analysis. \emph{Ecology}, \strong{82}: 290--297.

Warton, D.I., Wright, T.W., Wang, Y. 2012. Distance-based multivariate
analyses confound location and dispersion effects. \emph{Methods in
Ecology and Evolution}, 3, 89--101.
}

\author{Martin Henry H. Stevens and Jari Oksanen.}

\seealso{ \code{\link{ordicomparisons}}, \code{\link{mrpp}}, \code{\link{anosim}},
  \code{\link{mantel}}, \code{\link{varpart}}. }
\examples{
data(dune)
data(dune.env)
## default is overall (omnibus) test
adonis2(dune ~ Management*A1, data = dune.env)
## sequential tests
adonis2(dune ~ Management*A1, data = dune.env, by = "terms")
## Published omnibus test allowing heterogeneous dispersions
data("norwegianShelf")
take23 <- norwegianShelf$area \%in\% c("2", "3")
shelf23 <- 1L * (norwegianShelf$comm[take23, , drop = FALSE] > 0L)
area23 <- droplevels(norwegianShelf$area[take23])
shelf.perms <- rbind(rev(seq_len(nrow(shelf23))),
                     c(2:nrow(shelf23), 1))
adonis2(shelf23 ~ area23, method = "jaccard", binary = TRUE,
        permutations = shelf.perms, permustat = "modified-F")

### Example of use with strata, for nested (e.g., block) designs.
dat <- expand.grid(rep=gl(2,1), NO3=factor(c(0,10)),field=gl(3,1) )
dat
Agropyron <- with(dat, as.numeric(field) + as.numeric(NO3)+2) +rnorm(12)/2
Schizachyrium <- with(dat, as.numeric(field) - as.numeric(NO3)+2) +rnorm(12)/2
total <- Agropyron + Schizachyrium
Y <- data.frame(Agropyron, Schizachyrium)
mod <- metaMDS(Y, trace = FALSE)
plot(mod)
### Ellipsoid hulls show treatment
with(dat, ordiellipse(mod, NO3, kind = "ehull", label = TRUE))
### Spider shows fields
with(dat, ordispider(mod, field, lty=3, col="red", label = TRUE))

### Incorrect (no strata)
adonis2(Y ~ NO3, data = dat, permutations = 199)
## Correct with strata
with(dat, adonis2(Y ~ NO3, data = dat, permutations = 199, strata = field))

## Retain the fitted distance model for post-fit comparisons
afit <- adonis2(dune ~ Management, data = dune.env, return = "model")
ordicomparisons(afit, "Management", comparison = "reference",
            reference = "BF", permutations = 99)
}

\keyword{multivariate }
\keyword{nonparametric }
