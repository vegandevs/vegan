\name{permutest.betadisper}
\alias{permutest.betadisper}

\title{Permutation test of multivariate homogeneity of groups dispersions
  (variances)}
\description{
  Implements a permutation-based test of multivariate homogeneity of
  group dispersions (variances) for the results of a call to
  \code{\link{betadisper}}.
}
\usage{
\method{permutest}{betadisper}(x, pairwise = FALSE,
          permutations = 999,
          parallel = getOption("mc.cores"),
          \dots)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{an object of class \code{"betadisper"}, the result of a
    call to \code{betadisper}.}
  \item{pairwise}{logical; perform pairwise comparisons of group means?}
  \item{permutations}{a list of control values for the permutations
    as returned by the function \code{\link[permute]{how}}, or the
    number of permutations required, or a permutation matrix where each
    row gives the permuted indices. With complete enumeration,
    \code{observed = TRUE} in \code{\link[permute]{how}} includes the
    original ordering. Its statistic is counted once in the permutation
    p-values. Omit the identity row from an exhaustive plain matrix because
    the method adds the observed statistic when the matrix lacks the
    enumeration information supplied by \pkg{permute}.}
  \item{parallel}{Number of parallel processes or a predefined socket
    cluster.  With \code{parallel = 1} uses ordinary, non-parallel
    processing.}
  \item{\dots}{Arguments passed to other methods.}
}
\details{
  To test if one or more groups is more variable than the others, ANOVA
  of the distances to group centroids can be performed and parametric
  theory used to interpret the significance of F. An alternative is to
  use a permutation test. For the overall F test, each observation is
  centred on its group centroid or spatial median in principal coordinate
  space. The centred observations are permuted among groups and the group
  centres, distances and F statistic are recalculated for each permutation.

  If every distance is equal to numerical precision, the groups have
  equal mean distances and the permutation statistic is set to zero.
  If within-group variation is zero and the means differ, the F statistic
  is infinite. These conventions apply to the observed and permuted data.

  With \code{pairwise = TRUE}, each pair is tested using only its own
  centred observations. For each permutation the two centres and distances
  are recalculated and the absolute pooled t statistic is compared with
  its observed value. With two groups the squared t statistic equals the
  omnibus F statistic. The output also gives the classical two-sided
  t-test p-value.

  For free permutations, including free permutations within fixed blocks
  or plots, removing observations outside the pair from each permutation
  cycle gives a free permutation of that pair within the same restrictions.
  For other designs and for plain permutation matrices, only rows that map
  the pair onto itself are used. The number of usable permutations can
  therefore differ between pairs. A sampled set with no usable row gives
  \code{NA} for that comparison. For a test of a particular pair, a design
  defined on that pair can also be supplied to its two-group analysis.

  Tukey's Honest Significant Differences can be calculated
  between groups, via \code{\link{TukeyHSD.betadisper}}.
}
\value{
  \code{permutest.betadisper} returns a list of class
  \code{"permutest.betadisper"} with the following components:

  \item{tab}{the ANOVA table which is an object inheriting from class
    \code{"data.frame"}.}
  \item{pairwise}{a list with components \code{observed} and
    \code{permuted} containing the parametric and permutation p-values for
    pairwise comparisons of group mean distances, and \code{nperm} giving
    the number of usable permutation rows for each comparison.}
  \item{groups}{character; the levels of the grouping factor.}
  \item{observed.index}{the row of the permutation statistics corresponding
    to the original ordering, when explicitly included in the enumeration.}
  \item{control}{a list, the result of a call to
    \code{\link[permute]{how}}.}
}
\references{
  Anderson, M.J. (2006) Distance-based tests for homogeneity of
  multivariate dispersions. \emph{Biometrics} \strong{62(1)}, 245--253.

  Anderson, M.J., Ellingsen, K.E. & McArdle, B.H. (2006) Multivariate
  dispersion as a measure of beta diversity. \emph{Ecology Letters}
  \strong{9(6)}, 683--693.
}
\author{Gavin L. Simpson}
\seealso{For the main fitting function see \code{\link{betadisper}}. For
  an alternative approach to determining which groups are more variable,
  see \code{\link{TukeyHSD.betadisper}}.}
\examples{
data(varespec)

## Bray-Curtis distances between samples
dis <- vegdist(varespec)

## First 16 sites grazed, remaining 8 sites ungrazed
groups <- factor(c(rep(1,16), rep(2,8)), labels = c("grazed","ungrazed"))

## Calculate multivariate dispersions
mod <- betadisper(dis, groups)
mod

## Perform test
anova(mod)

## Permutation test for F
pmod <- permutest(mod, permutations = 99, pairwise = TRUE)

## Tukey's Honest Significant Differences
(mod.HSD <- TukeyHSD(mod))
plot(mod.HSD)
}
\keyword{methods}
\keyword{multivariate}
