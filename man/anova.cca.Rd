\name{anova.cca}
\alias{anova.cca}
%\alias{anova.ccanull}
%\alias{anova.ccabyaxis}
%\alias{anova.ccabyterm}
%\alias{anova.ccabymargin}
%\alias{anova.prc}
\alias{permutest}
%\alias{permutest.default}
\alias{permutest.cca}

\title{Permutation Test for Constrained Correspondence Analysis,
  Redundancy Analysis and Constrained Analysis of Principal Coordinates }

\description{
  The function performs an ANOVA like permutation test for Constrained
  Correspondence Analysis (\code{\link{cca}}), Redundancy Analysis
  (\code{\link{rda}}) or distance-based Redundancy Analysis (dbRDA,
  \code{\link{dbrda}}) to assess the significance of constraints.
}

\usage{
\method{anova}{cca}(object, ..., permutations = how(nperm=999),
     by = NULL, model = c("reduced", "direct", "full"),
     parallel = getOption("mc.cores"), strata = NULL,
     cutoff = 1, scope = NULL, test = c("permutation", "parametric"),
     permustat = c("pseudo-F", "modified-F"), groups = NULL)

permutest(x, ...)
\method{permutest}{cca}(x, permutations = how(nperm = 99),
     model = c("reduced", "direct", "full"), by = NULL, first = FALSE,
     strata = NULL, parallel = getOption("mc.cores"), ...,
     permustat = c("pseudo-F", "modified-F"), groups = NULL)
}

\arguments{

  \item{object}{One or several result objects from \code{\link{cca}},
    \code{\link{rda}}, \code{\link{dbrda}} or
    \code{\link{capscale}}. You can also use models retained with
    \code{\link{adonis2}} and \code{return = "model"}. Specify the
    permutation design and test statistic when you call \code{anova}.
    Retained models have no ordination axes, so \code{by = "axis"} and
    \code{first = TRUE} are unavailable. For a single object, a test specified in
    \code{by} or an overall test is given. If there are several result
    objects, they should be nested, and they are compared against
    previous model in the order of nestedness. }

  \item{x}{A single ordination result or retained \code{adonis2} model.}

  \item{permutations}{a list of control values for the permutations
    as returned by the function \code{\link[permute]{how}}, or the
    number of permutations required, or a permutation matrix where each
    row gives the permuted indices. With \code{by = "contrast"},
    use \code{permutations = 0} to calculate the observed statistics
    without a permutation test. The p-values are then \code{NA}.}

  \item{by}{The default (\code{NULL}) performs overall test for the
    model. In \code{permutest} and \code{anova} you can set \code{by =
    "term"} for sequential test of terms (from first to last), and
    \code{by = "onedf"} for sequential test of one-degree-of-freedom
    contrasts of factor levels. In \code{anova} you can also set
    \code{by = "margin"} for marginal effecs of terms (each marginal
    term analysed in a model with all other variables), and \code{by =
    "axis"} for each constrained axis. Choices \code{"terms"} and
    \code{"margin"} can be used only with models fitted with
    formula. In \code{anova}, \code{by = "contrast"} calls
    \code{\link{ordicomparisons}} using arguments supplied through \code{\dots}
    and returns an ANOVA table. Grouping values appear in the row labels,
    and adjusted p-values are included when requested. If the effect
    of interest is confounded with other model effects in every
    permutation, the p-value is \code{NA}. See \code{\link{ordicomparisons}}
    for an example and details of the \code{rank.loss} attribute.
    This option requires a reduced-model permutation test with
    \code{permustat = "pseudo-F"}. Omit \code{first}, \code{cutoff},
    \code{scope} and \code{groups} when using \code{by = "contrast"}.
    \code{by} cannot be used together with
    \code{first = TRUE}.}

  \item{model}{Permutation model: \code{model="direct"} permutes
    community data, \code{model="reduced"} permutes residuals
    of the community data after Conditions (partial model),
    \code{model = "full"} permutes residuals after Conditions and
    Constraints.}

  \item{parallel}{Use parallel processing with the given number of
    cores.}

  \item{strata}{An integer vector or factor identifying the stratum of
    each observation. Observations are permuted within strata. For new
    analyses, specify the blocks in \code{\link[permute]{how}} instead.
    When supplying a permutation matrix, generate permutations within blocks
    and omit \code{strata}. With \code{by = "contrast"}, it is an
    error to supply \code{strata} with a matrix or a \code{how} object
    that specifies blocks or contains stored permutations.}

  \item{cutoff}{Only effective with \code{by="axis"} where stops
    permutations after an axis equals or exceeds the \code{cutoff}
    \eqn{p}-value.}

  \item{scope}{Only effective with \code{by="margin"} where it can be
    used to select the marginal terms for testing. The default is to
    test all marginal terms in \code{\link{drop.scope}}.}

  \item{test}{Test type, either \code{"permutation"} for a permutation
    test or \code{"parametric"} for a parametric \eqn{F}-test.
    Parametric test is only available for
    \code{\link{rda}}. It is similar as \code{\link{anova.mlm}}
    \code{test = "Spherical"} with Greenhouse-Geisser correction for
    asphericity.}

  \item{first}{Analyse only significance of the first axis.}

  \item{permustat}{The permutation statistic. The default
    \code{"pseudo-F"} retains the ordinary pseudo-\eqn{F} test.
    \code{"modified-F"} compares groups while allowing their
    within-group variation (dispersion) to differ. The argument name must
    be supplied in full.}

  \item{groups}{A factor identifying the groups to compare when
    \code{permustat = "modified-F"}. This must be supplied, even for a
    model with only one factor. Use that factor for a one-way model.
    For a model with several factors and all their interactions, use a
    factor identifying each combination of factor levels, for example
    \code{interaction(A, B)} for the model \code{Y ~ A * B}. The values
    must be in the same order as the observations used to fit the model.
    See Details for the supported models.}

  \item{\dots}{Parameters passed to other functions. For the overall
    permutation test, \code{anova.cca} passes additional arguments to
    \code{permutest.cca}. In \code{anova} with
    \code{by = "axis"} you can use argument \code{cutoff} (defaults
    \code{1}) which stops permutations after exceeding the given
    level. With \code{by = "contrast"}, arguments in \code{\dots} are
    passed to \code{ordicomparisons}, including \code{variable},
    \code{comparison}, \code{reference}, \code{newdata}, \code{joint},
    \code{adjust} and \code{wts}. To name a grouping variable with
    \code{by}, call \code{\link{ordicomparisons}} directly. Use
    \code{\link{ordicontrasts}} to inspect the profiles before testing. }
}

\details{

  Functions \code{anova.cca} and \code{permutest.cca} implement ANOVA
  like permutation tests for the joint effect of constraints in
  \code{\link{cca}}, \code{\link{rda}}, \code{\link{dbrda}} or
  \code{\link{capscale}}. Function \code{anova} is intended as a more
  user-friendly alternative to \code{permutest} (that is the real
  workhorse).

  Function \code{anova} can analyse a sequence of constrained
  ordination models. The analysis is based on the differences in
  residual deviance in permutations of nested models.

  The default test is for the sum of all constrained eigenvalues.
  Setting \code{first = TRUE} will perform a test for the first
  constrained eigenvalue.  Argument \code{first} can be set either in
  \code{anova.cca} or in \code{permutest.cca}.  It is also possible to
  perform significance tests for each axis or for each term
  (constraining variable) using argument \code{by} in \code{anova.cca}.
  Setting \code{by = "axis"} will perform separate significance tests
  for each constrained axis (Legendre et al. 2011).  You can
  stop permutation tests after exceeding a given significance level with
  argument \code{cutoff} to speed up calculations in large
  models. Setting \code{by = "terms"} will perform separate significance
  test for each term (constraining variable). The terms are assessed
  sequentially from first to last, and the order of the terms will
  influence their significances. Setting \code{by = "onedf"} will
  perform a similar sequential test for one-degree-of-freedom effects,
  where multi-level factors are split in their contrasts. Setting
  \code{by = "margin"} will perform separate significance test for each
  marginal term in a model with all other terms. The marginal test also
  accepts a \code{scope} argument for the \code{\link{drop.scope}} which
  can be a character vector of term labels that are analysed, or a
  fitted model of lower scope.  The marginal effects are also known as
  \dQuote{Type III} effects, but the current function only evaluates
  marginal terms. It will, for instance, ignore main effects that are
  included in interaction terms. In calculating pseudo-\eqn{F}, all
  terms are compared to the same residual of the full model.

  Community data are permuted with choice \code{model="direct"}, and
  residuals after partial CCA/ RDA/ dbRDA with choice
  \code{model="reduced"} (default).  If there is no partial CCA/ RDA/
  dbRDA stage, \code{model="reduced"} simply permutes the data and is
  equivalent to \code{model="direct"}.  The test statistic is
  \dQuote{pseudo-\eqn{F}}, which is the ratio of constrained and
  unconstrained total Inertia (Chi-squares, variances or something
  similar), each divided by their respective degrees of freedom.  If
  there are no conditions (\dQuote{partial} terms), the sum of all
  eigenvalues remains constant, so that pseudo-\eqn{F} and eigenvalues
  would give equal results.  In partial CCA/ RDA/ dbRDA, the effect of
  conditioning variables (\dQuote{covariables}) is removed before
  permutation, and the total Chi-square is not fixed, and test based on
  pseudo-\eqn{F} would differ from the test based on plain
  eigenvalues.

  Function can also perform parametric \eqn{F}-test on
  \code{\link{rda}} models. This test is similar to \code{test =
  "Spherical"} in \code{\link{anova.mlm}}. The test uses the tabulated
  \eqn{F}-values but multiplies the degrees of freedom with number of
  variables (species, columns) times correction factor epsilon, using
  Greenhouse-Geisser correction for asphericity. Preliminary tests
  indicate that this test is often consistent with permutation tests
  in \code{\link{rda}} (but not in \code{\link{cca}} and cannot be
  used with distance-based methods). However, if you use this test, it
  is best to check that it gives consistent results with permutation
  tests (see Examples).

  The modified pseudo-\eqn{F} statistic of Anderson et al. (2017) is
  available for overall tests of \code{rda} and \code{dbrda} models
  with \code{test = "permutation"}. It compares all groups in a one-way
  analysis, allowing their within-group variation to differ. A model
  containing several factors and all their interactions can also be
  used for an overall test, treating each combination of factor levels
  as a group. For example, a model fitted with \code{Y ~ A * B}, tested
  with \code{groups = interaction(A, B)}, gives the same overall test
  as a one-way analysis using the combined grouping factor. Supply this
  factor in \code{groups}; it does not need to be added to the model
  formula. All factors are treated as fixed. Separate tests of
  individual factors or interactions are not currently supported.

  There must be at least two groups and at least two observations in
  every group. The modified test does not support continuous predictors,
  models that omit interactions between factors, \code{Condition} terms,
  \code{by} or first-axis tests, \code{model = "full"}, or
  multiple-model comparisons. Tests for mixed or random-factor models would require
  further development. The modified test is not available for \code{cca}
  or \code{capscale}. Chi-square dissimilarities can instead be supplied
  explicitly to \code{adonis2} or \code{dbrda} when those dissimilarities
  are appropriate for the analysis.

  The modified test uses the same between-group and within-group inertia
  as the ordinary pseudo-\eqn{F} test. Instead of pooling within-group
  variation across all observations, it estimates variation separately
  for each group and combines these estimates using weights based on
  group sizes. The test statistic is recalculated for every permutation.

  The residual degrees of freedom reported for the modified test use the
  Brown--Forsythe/Satterthwaite approximation and may be non-integer.
  The residual and total inertia retain their usual definitions.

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

}

\value{
  The function \code{anova.cca} calls \code{permutest.cca} and fills an
  \code{\link{anova}} table. Additional attributes are
  \code{Random.seed} (the random seeds used),
  \code{control} (the permutation design, see \link[permute]{how}) and
  \code{F.perm} (the permuted test statistics). For modified tests the
  result also records \code{permustat}, \code{groups}, group sizes and
  observed dispersions, the modified denominator, its effective degrees
  of freedom, and the permuted modified pseudo-\eqn{F} values.

  With \code{by = "contrast"}, \code{F.perm} has one row per permutation
  and one column per row of the ANOVA table, in the same order. A joint
  test has one column. Separate comparisons use the same permutations
  of the observations, but each comparison generally uses residuals
  from a different reduced model. Use \code{\link{permustats}} to
  extract the observed and permuted statistics. If no permutations
  were performed, the table has no \code{F.perm} attribute.
}

\references{
  Anderson, M.J., Walsh, D.C.I., Clarke, K.R., Gorley, R.N. and Guerra-
  Castro, E. (2017). Some solutions to the multivariate Behrens--Fisher
  problem for dissimilarity-based analyses. \emph{Australian & New
  Zealand Journal of Statistics} 59, 57--79.

  Dag, O., Dolgun, A. and Konar, N.M. (2018). onewaytests: An R Package
  for One-Way Tests in Independent Groups Designs. \emph{The R Journal},
  \strong{10}(1): 175--199.
  \url{https://journal.r-project.org/articles/RJ-2018-022/}.

  Legendre, P. and Legendre, L. (2012). \emph{Numerical Ecology}. 3rd
  English ed. Elsevier.

  Legendre, P., Oksanen, J. and ter Braak, C.J.F. (2011). Testing the
  significance of canonical axes in redundancy analysis.
  \emph{Methods in Ecology and Evolution} 2, 269--277.
}
\author{Jari Oksanen}

\seealso{\code{\link{cca}}, \code{\link{rda}}, \code{\link{dbrda}} to
  get something to analyse. Function \code{\link{adonis2}} is similar
  to \code{anova} of a \code{\link{dbrda}} result.  Function
  \code{\link{drop1.cca}} calls \code{anova.cca} with \code{by =
  "margin"}, and \code{\link{add1.cca}} an analysis for single terms
  additions, which can be used in automatic or semiautomatic model
  building (see \code{\link{ordistep}}).  Function
  \code{\link[=permustats.permutest.cca]{permustats}} extracts
  permutation results for further analysis. }

\examples{
data(dune, dune.env)
mod <- cca(dune ~ Moisture + Management, dune.env)

## overall test
anova(mod)

## tests for individual terms and contrasts
anova(mod, by = "term")
anova(mod, by = "margin")
anova(mod, by = "onedf")

## compare several models in succession
mod0 <- cca(dune ~ 1, dune.env)
mod1 <- cca(dune ~ Moisture + A1, dune.env)
mod2 <- update(mod1, . ~ . + Management + Manure, dune.env)
anova(mod0, mod1, mod2)

## See that permutation and F-distribution are consistent
mod <- rda(dune ~ Moisture + Management, dune.env)
(ano <- anova(mod))
anova(mod, test = "parametric")
## adjustment for degrees of freedom in F distribution
adj <- ncol(dune) * 0.245 # Greenhouse-Geisser epsilon
qqnorm(permustats(ano), x = qf(ppoints(999), 6*adj, 13*adj, lower.tail=FALSE),
  observed = FALSE)
abline(0, 1, col = 2) # line of equality

## omnibus RDA test allowing heterogeneous dispersions
rmod <- rda(dune ~ Management, dune.env)
anova(rmod, permutations = rbind(20:1, c(2:20, 1)),
      groups = dune.env$Management, permustat = "modified-F")
}
\keyword{ multivariate }
\keyword{ htest }
