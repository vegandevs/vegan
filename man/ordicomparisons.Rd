\name{ordicomparisons}
\alias{ordicomparisons}
\alias{ordicomparisons.default}
\alias{ordicomparisons.cca}
\alias{ordicomparisons.vegan_contrasts}
\alias{print.vegan_comparisons}
\title{Comparisons for Constrained Ordination Models}
\description{
Construct scientifically meaningful comparisons among fitted profiles and
test their additional constrained inertia with permutation pseudo-\eqn{F}
statistics. Interactions and other fitted terms are represented through the
complete fitted model matrix.
}
\usage{
ordicomparisons(object, ...)

\method{ordicomparisons}{cca}(object, variable, comparison = "pairwise",
    reference = NULL, newdata = NULL, by = NULL, joint = FALSE,
    permutations = how(nperm = 999), strata = NULL,
    parallel = getOption("mc.cores"), adjust = "none", wts = NULL, ...,
    .keep.perm = FALSE)

\method{ordicomparisons}{vegan_contrasts}(object, comparison = "pairwise",
    reference = NULL, joint = FALSE, permutations = how(nperm = 999),
    strata = NULL, parallel = getOption("mc.cores"), adjust = "none", ...,
    .keep.perm = FALSE)

\method{print}{vegan_comparisons}(x, ...)
}
\arguments{
\item{object}{A constrained ordination fitted with a formula, a model
retained with \code{\link{adonis2}} and \code{return = "model"}, or a
profile table returned by \code{ordicontrasts}.}
\item{variable}{The name of the column whose factor levels you want to
compare. For example, use \code{"g"} for \code{relevel(g, "B")}.}
\item{comparison}{A built-in comparison name, character equations, a named
list, or a numeric comparison vector or matrix.}
\item{reference}{The reference or control factor level. The first fitted
factor level is used when this is omitted, including for
\code{comparison = "trt.vs.ctrl"}.}
\item{newdata}{The reference population over which profiles are averaged.
The default uses fitted analysis data, \code{"balanced"} constructs a
balanced grid, \code{"mean"} constructs one mean-or-mode profile (or one per
\code{by} group), and a data frame supplies an explicit population or setting.
Include all predictors in the constraints except the focal factor.
See \code{\link{ordicontrasts}} for details.}
\item{by}{Optional names of columns that define groups in the reference
data. Grouping does not restrict permutations. With
\code{newdata = "balanced"}, the grid includes all
combinations of the grouping factors and fixes each numeric grouping
variable at its overall mean. See \code{\link{ordicontrasts}} for details.}
\item{joint}{Use \code{TRUE} to test all comparisons together, including
those from different groups or list entries. Use \code{FALSE} to test
each comparison separately.}
\item{permutations}{The number of permutations, a permutation matrix
or a design specified with \code{\link[permute]{how}}. Each row of a
matrix must contain each observation index exactly once, using the
order of observations in the fitted model. Use \code{permutations = 0}
to calculate the observed statistics without a permutation test.}
\item{strata}{An optional factor or integer vector with one value per
observation, in the order used to fit the model. Observations are
permuted only within each stratum. Omit \code{strata} if you supply a
matrix or a \code{how} object that specifies blocks or contains stored
permutations.}
\item{parallel}{Number of parallel workers or a predefined socket cluster.}
\item{adjust}{A method accepted by \code{\link[stats]{p.adjust}}.
The adjustment applies to all rows in the result, across all groups
and all entries in a list of comparisons.}
\item{wts}{Optional finite, non-negative profile-averaging weights, or the
name of a numeric weight column in \code{newdata}. At least one weight in
each group must be positive.}
\item{x}{A result returned by \code{ordicomparisons}.}
\item{\dots}{Arguments passed to the selected method. The comparison
methods reject unused arguments. The print method passes additional
arguments to \code{print.data.frame}.}
\item{.keep.perm}{Used internally by \code{\link{anova.cca}} to retain
the permuted pseudo-\eqn{F} statistics.}
}
\details{
This is the main user interface for ordination comparisons. Supply a fitted
model for routine comparisons, or first use \code{\link{ordicontrasts}} to
inspect and label the adjusted factor-level profiles for a custom contrast.
Tests use the ordinary pseudo-\eqn{F} statistic. The modified statistic
selected by \code{permustat = "modified-F"} in \code{anova.cca} and
\code{adonis2} is currently limited to omnibus group tests and is not
available for these contrast-specific reduced-model tests.
For a retained \code{adonis2} model, specify the permutation design in
\code{ordicomparisons}. Test settings in the original \code{adonis2}
call do not carry over.

When you supply a fitted model, \code{ordicomparisons} calls
\code{ordicontrasts} to construct the profiles before testing the
comparisons. The model must contain the saved predictor values and
have no aliased constraints. See \code{\link{ordicontrasts}} for
details. You can also create the profiles yourself to check their
values and order, especially for interactions.

When you supply a profile table, \code{ordicomparisons} uses those
profiles as they stand. To change \code{variable}, \code{newdata},
\code{by} or \code{wts}, create new profiles with \code{ordicontrasts}
or pass the fitted model and the new settings to \code{ordicomparisons}.

Fitted transformation settings are reused when constructing the comparison
profiles. For example, \code{poly()} uses its fitted polynomial basis and
\code{scale()} uses its fitted centre and scale, even when \code{newdata}
contains only one row. With \code{newdata = NULL}, the function applies
transformations to the observed predictor values before averaging.
With \code{newdata = "mean"}, it first sets numeric predictors to their
means. These choices can give different comparisons when the focal factor
interacts with a nonlinear term. See \code{\link{ordicontrasts}} for
an example.

Built-in specifications are \code{"pairwise"}, \code{"sequential"}
(also \code{"consecutive"}), \code{"reference"},
\code{"trt.vs.ctrl"}, \code{"deviation"} (also \code{"effect"}),
\code{"helmert"}, and \code{"poly"}. Reversed variants are unnecessary
because reversing all signs does not change an inertia-based pseudo-\eqn{F}
test. For reference and treatment-versus-control comparisons, omission of
\code{reference} selects the first fitted factor level. For example,
if the formula includes \code{relevel(g, "B")} and B occurs in the
fitted data, the default reference is B.

Write each comparison as a linear combination of the profiles for
the factor levels. To compare HF with BF, use either \code{"HF - BF"}
or \code{"HF - BF = 0"}. If you include an equals sign, the right-hand
side must be zero. For a single test of whether BF, HF and NM differ,
use \code{comparison = c("HF - BF", "NM - BF")} with \code{joint = TRUE}.
Chained equalities such as \code{"BF = HF = NM"} are not supported.

Enclose names containing spaces or operators, numeric labels and
reserved words in backticks. Use \code{""} for an empty level name.

To compare specific rows, use the identifiers in the \code{Profile}
column of the table printed by \code{ordicontrasts}. For example,
\code{"b2 - b1 = 0"} compares the rows labelled \code{b2} and \code{b1}.
Check the labels first. If the focal factor has a level called
\code{b1}, that name refers to the level and the first row may be
labelled \code{.b1}.

Numeric contrast weights must be finite and each row must sum to zero.
If weights are named, the names must match the quantities being compared.
Multiplying all weights in a comparison by the same nonzero constant
leaves the test unchanged.

When \code{by} is present, built-in recipes and factor-level equations are
repeated within every group. An expression containing profile identifiers
instead addresses exactly those rows, even when they belong to different
groups. The identifiers refer to profile rows, never to encoded model
coefficients, previously computed comparisons, inertias, or pseudo-\eqn{F}
statistics.
Use either factor levels or profile identifiers throughout a character
vector. To use both in one call, put them in separate list entries.
The results for comparisons within groups appear first. Comparisons
by profile identifier have missing values in the grouping columns.

By default, the table has one row for each requested comparison.
For example, in the additive model \code{y ~ treatment + site},
the treatment difference is the same at every site. With
\code{by = "site"}, the table shows the result for each site.
When several rows specify the same contrast, \code{ordicomparisons}
runs the test once.

For separate tests, \code{adjust} treats all rows returned by one call
as a single family. For example, comparing two treatments with a control
in each of three habitats gives six p-values. With \code{adjust = "holm"},
the function adjusts all six together. Repeated comparisons and rows with
unavailable p-values count towards the family size.

With \code{joint = TRUE}, the same six comparisons give one test.
The null hypothesis is that both treatment means equal the control
mean in each habitat. The number of independent contrasts determines
the degrees of freedom for the joint test. The label identifies the
group for each within-group comparison. The single p-value is unchanged
by \code{adjust}.

Separate tests share one validated permutation matrix.
The \code{parallel} argument is passed to each individual
\code{permutest.cca} call, so comparisons are processed sequentially while
permutations within a test may run in parallel.

For each comparison the function fits a reduced model that sets the
requested difference to zero. This model retains the other effects,
including any \code{Condition} terms. The test measures how much
additional inertia the comparison explains. It does not test individual
model coefficients. Equivalent factor codings give the same observed
and permuted statistics.

Both \code{\link{dbrda}} and \code{\link{adonis2}} calculate inertia
from the dissimilarities after any square-root transformation and
additive correction. If the largest resulting dissimilarity is at
least 4, \code{dbrda} divides the dissimilarities by
\eqn{\sqrt{n-1}}{sqrt(n - 1)}, where \eqn{n} is the number of
observations in the fit. For the same model and dissimilarities,
the inertia for each comparison is then
\eqn{1/(n-1)} times that from \code{adonis2}. The scale factor cancels
in \code{R2} and pseudo-\eqn{F}.

Both methods include negative eigenvalues when calculating inertia.
With non-Euclidean dissimilarities, a comparison can have negative
inertia or more than the total inertia. Its \code{R2} can therefore
be negative or greater than one.

\code{\link{capscale}} uses only the principal coordinates with positive
eigenvalues. For a \code{capscale} model, \code{R2} is the inertia
explained by the comparison divided by the sum of the positive
eigenvalues, before accounting for any \code{Condition} terms.

If the model forces a difference to be zero for every possible set of
coefficients, there is no hypothesis to test. For example, comparing
the treatment differences at two sites in the additive model above gives the
error \sQuote{comparison has rank zero}. In a joint test this comparison
adds no degrees of freedom. The function allows for rounding errors in
the profile means when identifying these cases. An estimated difference
of zero is a valid result if the model allows the groups to differ.

The permutation design must allow the observations to be exchanged under
the comparison null hypothesis. Restrictions on permutations should reflect
the sampling or experimental design. Using residuals after accounting for
other variables does not, by itself, provide an exact test for every design.

Suppose treatments A and B were randomly assigned to plots within each
of three sites. To compare A and B at site 1, we first account for
treatment differences at sites 2 and 3. At each of those sites the
mean residual is now the same for A and B. Suppose we move the residuals
from either site to site 1, matching A plots with A plots and B plots
with B plots. The treatment difference at site 1 will always be zero.

Use \code{by = "site"} to compare treatments separately at each site.
Neither \code{by} nor \code{Condition} restricts permutations. To
reflect the randomisation, use \code{strata = trial$site} to permute
plots only within sites. To reuse the same permutations in several
analyses, specify the design with \code{design <- how(blocks = trial$site)}.
Generate the permutations
with \code{P <- shuffleSet(nrow(trial), 999, control = design)}.
Then supply \code{permutations = P} and omit \code{strata}.

The function warns if, after permutation, the effect of interest cannot
be estimated separately from the other effects in the model. For a
joint test, this can affect some or all of the independent contrasts.
If no contrast is estimable in any permutation, the function reports
the observed statistic and returns \code{NA} for the p-value. Otherwise
it uses all permutations to calculate the p-value. The test still
requires nonzero residual inertia.

See \code{vignette("comparisons-vegan")} for a user-oriented guide and a
technical appendix.
}
\value{
A data frame of class \code{"vegan_comparisons"} containing the comparison,
degrees of freedom, inertia, the ratio of comparison inertia to total
inertia (\code{R2}), pseudo-\eqn{F},
number of permutations (\code{N.Perm}) and permutation p-value.
Grouping variables and adjusted p-values are included when requested.
If a grouping variable has the same name as a result column,
\code{ordicomparisons} adds a numeric suffix such as \code{.1} to the
grouping column name. It reserves \code{Pr(>F).adj} for adjusted
p-values even when \code{adjust = "none"}. Use
\code{x[["Pr(>F).adj"]]} to extract this column by its exact name.

If no permutations were performed, \code{N.Perm} is zero and the
p-values are \code{NA}. An unavailable p-value stays \code{NA} after adjustment.

To save memory, \code{ordicomparisons} discards the permuted statistics
by default. To inspect them, use \code{anova} with \code{by = "contrast"}
and apply \code{\link{permustats}} to the ANOVA table.

If the function warns about confounding after permutation, the
\code{rank.loss} attribute gives counts for each result row.
The \code{complete} column counts
permutations in which no contrast was estimable. The \code{partial}
column counts permutations in which at least one independent contrast
remained estimable but the number fell below the original \code{Df}.

The \code{contrasts} attribute retains the
\code{ordicontrasts} object used to define the comparisons, of class
\code{"vegan_contrasts"}. Its rows are identified by \code{Profile}, and
its \code{profile.matrix} attribute contains the averaged model-matrix rows.
The result's \code{comparison.matrices} attribute contains those rows in
\code{profiles} and the tested comparison matrices in \code{comparisons}.
Before combining the profiles, the function divides each nonzero row
of comparison weights by its largest absolute weight. This leaves the
test unchanged. The \code{comparison} attribute retains the original
specification.
Other attributes retain the model, permutation metadata, and diagnostics.
}
\examples{
data(dune)
data(dune.env)

## Fit an RDA with management type and A1 horizon thickness.
mod <- rda(dune ~ Management + A1, data = dune.env)

## Compare all six pairs of management types.
ordicomparisons(mod, "Management", permutations = 99)
## Compare HF, NM and SF with BF, the default control.
ordicomparisons(mod, "Management", comparison = "trt.vs.ctrl",
            permutations = 99)
## Compare HF with BF, then compare the average of NM and SF with BF.
ordicomparisons(mod, "Management",
            comparison = c("HF - BF = 0", "(NM + SF) / 2 - BF = 0"),
            permutations = 99)

## Check the profile identifier for each management type.
sc <- ordicontrasts(mod, "Management")
sc
## Compare HF (b2) with BF (b1) again using 99 new permutations.
ordicomparisons(sc, comparison = "b2 - b1 = 0", permutations = 99)
## Give NM (b3) and SF (b4) equal weight in the comparison with BF.
ordicomparisons(sc, comparison = "(b3 + b4) / 2 - b1 = 0",
            permutations = 99)

set.seed(42)
## Set up three replicate plots per treatment in each habitat.
idat <- expand.grid(treatment = factor(c("control", "low", "high"),
                                      levels = c("control", "low", "high")),
                    habitat = factor(c("grass", "heath")), replicate = 1:3)
## Simulate counts of four species on each plot.
iY <- matrix(rpois(nrow(idat) * 4, 5), ncol = 4)
## Allow treatment effects to differ between grass and heath.
imod <- rda(iY ~ treatment * habitat, data = idat)
## Construct a profile for each treatment in each habitat.
isc <- ordicontrasts(imod, "treatment", by = "habitat")
isc
## Compare all three pairs of treatments separately in each habitat.
ordicomparisons(isc, comparison = "pairwise", permutations = 99)
}
\seealso{\code{\link{ordicontrasts}}, \code{\link{anova.cca}},
\code{\link{rda}}, \code{\link{cca}}, \code{\link{dbrda}},
\code{\link[permute]{how}}}
\keyword{models}
\keyword{multivariate}
