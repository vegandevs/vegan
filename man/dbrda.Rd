\name{dbrda}
\alias{capscale}
\alias{dbrda}
\alias{pco}

\title{Principal Coordinates Analysis and [Partial] Distance-based
Redundancy Analysis}

\description{

  Distance-based redundancy analysis (dbRDA) is an ordination method
  similar to Redundancy Analysis (\code{\link{rda}}), but it allows
  non-Euclidean dissimilarity indices, such as Manhattan or
  Bray-Curtis distance. Despite this non-Euclidean feature, the
  analysis is strictly linear and metric. If called with Euclidean
  distance, the results are identical to \code{\link{rda}}, but dbRDA
  will be less efficient. Functions \code{dbrda} is constrained
  versions of metric scaling, a.k.a. principal coordinates analysis,
  which are based on the Euclidean distance but can be used, and are
  more useful, with other dissimilarity measures. Function
  \code{capscale} is a simplified version based on Euclidean
  approximation of dissimilarities. The functions can also perform
  unconstrained principal coordinates analysis (PCO), optionally using
  extended dissimilarities. \code{pco()} is a wrapper to \code{dbrda()},
  which performs PCO.
}

\usage{
dbrda(formula, data, distance = "euclidean", sqrt.dist = FALSE,
    add = FALSE, dfun = vegdist, metaMDSdist = FALSE,
    na.action = na.fail, subset = NULL, ...)
capscale(formula, data, distance = "euclidean", sqrt.dist = FALSE,
    comm = NULL, add = FALSE,  dfun = vegdist, metaMDSdist = FALSE,
    na.action = na.fail, subset = NULL, ...)
pco(X, ...)
}

\arguments{
  \item{formula}{Model formula. The function can be called only with the
    formula interface. Most usual features of \code{\link{formula}} hold,
    especially as defined in \code{\link{cca}} and \code{\link{rda}}. The
    LHS must be either a community data matrix or a dissimilarity matrix,
    e.g., from
    \code{\link{vegdist}} or \code{\link{dist}}.
    If the LHS is a data matrix, function \code{\link{vegdist}} or
    function given in \code{dfun}
    will be used to find the dissimilarities. The RHS defines the
    constraints. The constraints can be continuous variables or factors,
    they can be transformed within the formula, and they can have
    interactions as in a typical \code{\link{formula}}. The RHS can have a
    special term \code{Condition} that defines variables to be
    \dQuote{partialled out} before constraints, just like in \code{\link{rda}}
    or \code{\link{cca}}. This allows the use of partial dbRDA.}
  \item{X}{ Community data matrix. }
  \item{data}{ Data frame containing the variables on the right hand side of
    the model formula. }
  \item{distance}{The name of the dissimilarity (or distance) index if
    the LHS of the \code{formula} is a data frame instead of
    dissimilarity matrix.}
  \item{sqrt.dist}{Take square roots of dissimilarities. See section
    \code{Details} below.}

  \item{comm}{ Community data frame which will be used for finding
    species scores when the LHS of the \code{formula} was a
    dissimilarity matrix. This is not used if the LHS is a data
    frame. If this is not supplied, the \dQuote{species scores} are
    unavailable when dissimilarities were supplied. N.B., this is
    only available in \code{capscale}: \code{dbrda} does not return
    species scores. Function \code{\link{sppscores}} can be used to add
    species scores if they are missing.}

  \item{add}{Add a constant to the non-diagonal dissimilarities such
     that all eigenvalues are non-negative in the underlying Principal
     Co-ordinates Analysis (see \code{\link{wcmdscale}} for
     details). \code{"lingoes"} (or \code{TRUE}) uses the
     recommended method of Legendre & Anderson (1999: \dQuote{method
     1}) and \code{"cailliez"} uses their \dQuote{method 2}. The
     latter is the only one in \code{\link{cmdscale}}.}
  \item{dfun}{Distance or dissimilarity function used. Any function
     returning standard \code{"dist"} and taking the index name as the
     first argument can be used. }
   \item{metaMDSdist}{Use \code{\link{metaMDSdist}} similarly as in
     \code{\link{metaMDS}}. This means automatic data transformation and
     using extended flexible shortest path dissimilarities (function
     \code{\link{stepacross}}) when there are many dissimilarities based on
     no shared species.}
   \item{na.action}{Handling of missing values in constraints or
     conditions. The default (\code{\link{na.fail}}) is to stop
     with missing values. Choices \code{\link{na.omit}} and
     \code{\link{na.exclude}} delete rows with missing values, but
     differ in representation of results. With \code{na.omit} only
     non-missing site scores are shown, but \code{na.exclude} gives
     \code{NA} for scores of missing observations. Unlike in
     \code{\link{rda}}, no WA scores are available for missing
     constraints or conditions.}
   \item{subset}{Subset of data rows. This can be a logical vector
     which is \code{TRUE} for kept observations, or a logical
     expression which can contain variables in the working
     environment, \code{data} or species names of the community data
     (if given in the formula or as \code{comm} argument).}
   \item{\dots}{Other parameters passed to underlying functions (e.g.,
     \code{\link{metaMDSdist}}). For \code{pco()} argument are passed to
     \code{dbrda()}. }
}
\details{

  Functions \code{dbrda} and \code{capscale} provide two alternative
  implementations of dbRDA.  Function \code{dbrda} is based on McArdle
  & Anderson (2001) and directly decomposes dissimilarities. With
  Euclidean distances results are identical to \code{\link{rda}}.
  Non-Euclidean dissimilarities may give negative eigenvalues
  associated with imaginary axes. Function \code{capscale} is based on
  Legendre & Anderson (1999): the dissimilarity data are first
  ordinated using metric scaling, and the ordination results are
  analysed as \code{\link{rda}}. \code{capscale} ignores the imaginary
  component and will not give negative eigenvalues (but will report
  the magnitude on imaginary component).

  If the user supplied a community data frame instead of
  dissimilarities, the functions will find dissimilarities using
  \code{\link{vegdist}} or distance function given in \code{dfun} with
  specified \code{distance}. The functions will accept distance
  objects from \code{\link{vegdist}}, \code{\link{dist}}, or any other
  method producing compatible objects. The constraining variables can be
  continuous or factors or both, they can have interaction terms, or
  they can be transformed in the call. Moreover, there can be a
  special term \code{Condition} just like in \code{\link{rda}} and
  \code{\link{cca}} so that \dQuote{partial} analysis can be performed.

  Function \code{dbrda} does not return species scores, and they can
  also be missing in \code{capscale}, but they can be added after the
  analysis using function \code{\link{sppscores}}.

  Non-Euclidean dissimilarities can produce negative eigenvalues
  (Legendre & Anderson 1999, McArdle & Anderson 2001).  If there are
  negative eigenvalues, the printed output of \code{capscale} will add
  a column with sums of positive eigenvalues and an item of sum of
  negative eigenvalues, and \code{dbrda} will add a column giving the
  number of real dimensions with positive eigenvalues.  If negative
  eigenvalues are disturbing, functions let you distort the
  dissimilarities so that only non-negative eigenvalues will be
  produced with argument \code{add = TRUE}. Alternatively, with
  \code{sqrt.dist = TRUE}, square roots of dissimilarities can be
  used which may help in avoiding negative eigenvalues (Legendre &
  Anderson 1999).

  The functions can be also used to perform ordinary metric scaling
  a.k.a. principal coordinates analysis by using a formula with only a
  constant on the right hand side, or \code{comm ~ 1}. The new function
  \code{pco()} implements principal coordinates analysis via
  \code{dbrda()} directly, using this formula. With
  \code{metaMDSdist = TRUE}, the function can do automatic data
  standardization and use extended dissimilarities using function
  \code{\link{stepacross}} similarly as in non-metric multidimensional
  scaling with \code{\link{metaMDS}}.

}
\value{

  The functions return an object of class \code{dbrda} or
  \code{capscale} which inherit from \code{\link{rda}}. See
  \code{\link{cca.object}} for description of the result object. Function
  \code{pco()} returns an object of class \code{"vegan_pco"} (which
  inherits from class \code{"dbrda"}) to avoid clashes with other packages.

}
\references{
  Anderson, M.J. & Willis, T.J. (2003). Canonical analysis of principal
  coordinates: a useful method of constrained ordination for
  ecology. \emph{Ecology} 84, 511--525.

  Gower, J.C. (1985). Properties of Euclidean and non-Euclidean
  distance matrices. \emph{Linear Algebra and its Applications} 67, 81--97.

  Legendre, P. & Anderson, M. J. (1999). Distance-based redundancy
  analysis: testing multispecies responses in multifactorial ecological
  experiments. \emph{Ecological Monographs} 69, 1--24.

  Legendre, P. & Legendre, L. (2012).  \emph{Numerical Ecology}. 3rd English
  Edition. Elsevier.

  McArdle, B.H. & Anderson, M.J. (2001). Fitting multivariate models
  to community data: a comment on distance-based redundancy
  analysis. \emph{Ecology} 82, 290--297.
}

\author{ Jari Oksanen }

\note{

  Function \code{dbrda} implements real distance-based RDA and is
  preferred over \code{capscale}. \code{capscale} was originally
  developed as a variant of constrained analysis of proximities
  (Anderson & Willis 2003), but these developments made it more
  similar to dbRDA. However, it discards the imaginary dimensions with
  negative eigenvalues and ordination and significance tests area only
  based on real dimensions and positive eigenvalues. \code{capscale}
  may be removed from \pkg{vegan} in the future. It has been in
  \code{vegan} since 2003 (CRAN release 1.6-0) while \code{dbrda} was
  first released in 2016 (version 2.4-0), and removal of
  \code{capscale} may be disruptive to historical examples and
  scripts, but in modern times \code{dbrda} should be used.

  The printed label for inertia gives the dissimilarity index, or
  \code{user-supplied distance} if the index is unknown. If the largest
  dissimilarity is at least 4,
  \code{dbrda} and \code{capscale} divide the dissimilarities by
  \eqn{\sqrt{n-1}}{sqrt(n - 1)}, where \eqn{n} is the number of
  observations in the fit. Both functions check the maximum after any
  square-root transformation. With \code{add}, \code{dbrda} checks it
  after the additive correction and \code{capscale} checks it before
  the correction.

  The label includes \code{mean} when the function rescales the
  dissimilarities and \code{squared} unless you use
  \code{sqrt.dist = TRUE}. If the function applies an additive
  correction, the output also gives the method (\code{Lingoes} or
  \code{Cailliez}) and the value of the constant.}


\seealso{\code{\link{rda}}, \code{\link{cca}}, \code{\link{plot.cca}},
  \code{\link{anova.cca}}, \code{\link{vegdist}},
  \code{\link{dist}}, \code{\link{cmdscale}}, \code{\link{wcmdscale}}
  for underlying and related functions. Function \code{\link{sppscores}}
  can add species scores or replace existing species scores.

  The function returns similar result object as \code{\link{rda}} (see
  \code{\link{cca.object}}). This section for \code{\link{rda}} gives a
  more complete list of functions that can be used to access and
  analyse dbRDA results.

}
\examples{
data(varespec, varechem)
## dbrda
dbrda(varespec ~ N + P + K + Condition(Al), varechem, dist="bray")
## avoid negative eigenvalues with sqrt distances
dbrda(varespec ~ N + P + K + Condition(Al), varechem, dist="bray",
     sqrt.dist = TRUE)
## avoid negative eigenvalues also with Jaccard distances
(m <- dbrda(varespec ~ N + P + K + Condition(Al), varechem, dist="jaccard"))
## add species scores
sppscores(m) <- wisconsin(varespec)
## pco
pco(varespec, dist = "bray", sqrt.dist = TRUE)
}
\keyword{ multivariate }

