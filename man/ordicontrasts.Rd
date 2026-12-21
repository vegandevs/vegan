\name{ordicontrasts}
\alias{ordicontrasts}
\alias{ordicontrasts.default}
\alias{ordicontrasts.cca}
\alias{print.vegan_contrasts}
\title{Construct Reference Profiles for Ordination Contrasts}
\description{
Construct adjusted profiles for each level of a factor, optionally
within groups. Use the identifiers in the \code{Profile} column to
compare specific rows with \code{ordicomparisons}.
}
\usage{
ordicontrasts(object, ...)

\method{ordicontrasts}{cca}(object, variable, newdata = NULL,
    by = NULL, wts = NULL, ...)

\method{print}{vegan_contrasts}(x, ...)
}
\arguments{
\item{object}{A constrained ordination object fitted by the formula
interface with a \code{data} argument, such as a result from \code{rda},
\code{cca}, \code{dbrda}, or \code{capscale}. Supply the predictors in
\code{data} when fitting the model, including the inputs to transformations.}
\item{variable}{The name of the column whose factor levels you want to
compare. For example, use \code{"g"} for \code{relevel(g, "B")}.}
\item{newdata}{The reference population used to construct profiles.
The default uses the fitted analysis data. Character value \code{"balanced"}
constructs a balanced reference grid, \code{"mean"} constructs a mean-or-mode
reference profile, and a data frame supplies an explicit population or
setting.}
\item{by}{Optional names of columns in the reference data. The function
constructs profiles separately for each combination of values in these
columns. The choice of \code{newdata} determines which groups occur.}
\item{wts}{Optional finite, non-negative averaging weights, or the name of
a numeric weight column in \code{newdata}. At least one weight in each
group must be positive.}
\item{x}{A \code{"vegan_contrasts"} object.}
\item{\dots}{Arguments passed to the selected method. The \code{cca}
method rejects unused arguments. The print method passes additional
arguments to \code{print.data.frame}.}
}
\details{
Use \code{\link{ordicomparisons}} as the main interface for specifying and
testing comparisons. Use \code{ordicontrasts} to inspect the adjusted
profiles or refer to their rows in custom expressions. Individual rows
are quantities to be contrasted; they are not themselves necessarily
zero-sum contrasts.

Choose \code{variable}, \code{newdata}, \code{by} and \code{wts} when
you create the profiles. To change any of these settings, call
\code{ordicontrasts} again. Supply the comparison and permutation
settings to \code{ordicomparisons} when you test the differences.

A comparison profile represents one level of the focal factor with the other
variables averaged or held fixed. The printed table identifies what is being
compared but does not display a single response estimate for an individual
row. \code{ordicomparisons} tests differences among
the retained profile rows using constrained inertia and a permutation
pseudo-\eqn{F} statistic.

The model stores the predictor values for the observations used in the fit,
after applying \code{subset} and removing rows with missing values.
Changing the original data frame later does not change those values.
The function needs the saved values even when you supply \code{newdata}.
Refit the model if it lacks these values or the information needed to
match a factor in the formula to its original column.

If any constraint is redundant after accounting for the other constraints
and any \code{Condition} terms, the constraint matrix is aliased.
\code{ordicontrasts} cannot construct profiles for such a model, even
when the particular difference you want to test is estimable.

Profiles follow the order of the factor levels in the fitted model.
For example, with \code{relevel(g, "B")} in the formula, the first
profile is for B if that level occurs in the fitted data. With
\code{factor(g)}, only levels that remain after subsetting and removing
incomplete rows appear in the profiles. If you rename or combine levels,
create the new factor in the data frame before fitting the model and
use that column in the formula. This avoids ambiguity about which groups
to compare.

With \code{newdata = NULL}, every fitted analysis row is copied once for each
focal-factor level. Model-matrix rows are then averaged over the observed
values of the remaining variables. The printed \sQuote{Averaged over} field
states which variables vary in that reference population. If \code{by} is
used, averaging is performed separately within each displayed group. A
variable shown in a \code{by} column therefore does not also appear under
\sQuote{Averaged over}.

With \code{newdata = "balanced"}, the function constructs one grid
before dividing it into groups. The grid includes all combinations of
the observed levels of the other factors, including those named in
\code{by}. Some combinations may never have occurred in the fitted
data. Each combination receives equal weight by default. Terms such as
\code{as.numeric(h)} use the original factor codes.

The balanced grid fixes each numeric variable at its overall mean,
even if you name it in \code{by}. For example, if the numbers 1 to 4
occur equally often in \code{block}, \code{by = "block"} gives one
group at 2.5. To keep the four blocks separate on a balanced grid,
use a factor for \code{block}.

With \code{newdata = "mean"}, the function keeps the same groups as
with \code{newdata = NULL}. Within each group it sets the remaining
numeric variables to their arithmetic means and other variables to
their modes.
For ties, it chooses the first of the tied values in the fitted factor
level order, or in order of appearance for other variables.

In the additive model \code{Management + A1}, the effect of \code{A1}
is the same for every management type and cancels in a comparison.
In \code{Use * poly(A1, 2)}, each land use has its own quadratic curve.
With \code{newdata = NULL}, we evaluate each curve at the same set of
observed \code{A1} values and compare the averages. With
\code{newdata = "mean"}, we compare the curves at the mean of \code{A1}.
These comparisons can differ when the curves have different shapes.

If you supply a data frame in \code{newdata}, include all predictors in
the constraints except the focal factor. For example, to compare levels
of \code{g} in \code{y ~ g * scale(x) + Condition(z)}, supply \code{x}
on its original scale. You can omit \code{z} unless you use it for
grouping or weighting. Include any columns you name in \code{by} or
\code{wts}. Only groups present in that data frame appear in the result.

With \code{NULL}, \code{"mean"} or \code{"balanced"}, you can group
by a variable that was not in the model. \code{ordicontrasts} looks
it up in the original data frame and checks that the fitted rows and
predictor values still match. With \code{newdata = NULL} it can also
look up a weight column in the same way. If the check fails, supply
the predictors and additional columns together in \code{newdata}.

With an explicit data frame, variables that have one supplied value are printed under
\sQuote{Fixed at}; variables that vary are printed under
\sQuote{Averaged over}. \code{N.reference} is the number of rows used to
construct a profile, not a sample size for a separate fitted model.
If a matrix predictor has repeated column names, supply its columns in
the same order in \code{newdata} as in the original data.

Use the identifiers in the \code{Profile} column to refer to specific
rows, even across groups. For example, in \code{isc} below,
\code{"(b6 - b4) - (b3 - b1) = 0"} compares the effect of the high
treatment relative to the control in heath with its effect in grass.

Check the identifiers before writing a comparison. Level names of
the focal factor take precedence. If a level is called \code{b1},
the first profile is labelled \code{.b1}. If \code{.b1} is also a
level name, the function adds a numeric suffix to make the identifier
unique.

The method reconstructs the model matrix with the fitted factor levels
and contrast coding. It uses the centre and scale from \code{scale()}
and the polynomial coefficients from \code{poly()}, even for
\code{as.numeric(scale(x))} and \code{poly(x, 2, simple = TRUE)}.
The model estimates these settings before applying \code{subset} and
removing incomplete rows. The same settings apply to every reference
population, including a single row. Refit older models that lack these
settings or the original factor contrast coding.

The method also handles transformations inside \code{I()}, arithmetic
expressions and column selections such as \code{I(poly(x, 2)[, 1])}.
For a term such as \code{f(scale(x))}, \code{ordicontrasts} stops if
it cannot recover the centre and scale. Use \code{scale(x)} directly
if that gives the model you intended. If you call \code{scale()} or
\code{poly()} inside your own function, you need to save the settings
for prediction, usually with a \code{\link[stats]{makepredictcall}} method.

\code{ordicontrasts} checks each numeric predictor separately against
its range across all observations used to fit the model. If any reference
row falls outside a range, the function sets \code{Extrapolated} to
\code{TRUE} for every profile in that \code{by} group, or for all
profiles if \code{by} is omitted. For example,
in \code{dune.env}, \code{A1 = 5} lies within the overall range
(2.8 to 11.5), so the flag is \code{FALSE} even for management type BF,
where the observed range is 3.3 to 3.5.

Check how much the predictor ranges overlap across treatments.
\code{Extrapolated} can be \code{FALSE} even when a combination of
factor levels was never observed or when predicting at a combination
of numeric values requires extrapolation.

Because the displayed rows and retained design rows form one object, do not
edit or subset a profile table before passing it to \code{ordicomparisons};
reconstruct the desired profiles instead.
}
\value{
A data frame of class \code{"vegan_contrasts"}. Columns contain the profile
identifier in \code{Profile}, focal-factor value, optional \code{by} values,
\code{N.reference}, and an \code{Extrapolated} flag. The
\code{extrapolation} attribute gives one flag per numeric predictor
across the whole reference data set. Other attributes retain the fitted
model, reference data, weights, grouping and the averaged model-matrix
rows in \code{profile.matrix}. The profile matrix
has one row per displayed profile, labelled by its \code{Profile} identifier.
Its columns follow the order of the constraints in the fitted model.
Different terms can produce columns with the same name. Use column
positions to distinguish them when inspecting the matrix.
}
\examples{
data(dune)
data(dune.env)

## Reuse the same 99 permutations for all comparisons of the dune data.
set.seed(2718)
perm <- shuffleSet(nrow(dune), nset = 99)
## Fit an RDA with management type and A1 horizon thickness.
mod <- rda(dune ~ Management + A1, data = dune.env)
## For each management type, average predictions over all 20 sites.
sc <- ordicontrasts(mod, "Management")
sc
## Compare hobby farming (b2) with biological farming (b1).
ordicomparisons(sc, comparison = "b2 - b1 = 0", permutations = perm)

## Set A1 to its mean (4.85) for all four management types.
mean.sc <- ordicontrasts(mod, "Management", newdata = "mean")
mean.sc
## HF and BF share the same slope for A1, so the test is unchanged.
ordicomparisons(mean.sc, comparison = "b2 - b1 = 0", permutations = perm)

## Fit a quadratic response to A1 for each land use.
pmod <- rda(dune ~ Use * poly(A1, 2, simple = TRUE), data = dune.env)
## Compare averages over all sites, extrapolating at A1 = 11.5.
ordicomparisons(pmod, "Use", comparison = "Pasture - Hayfield",
               permutations = perm)
## Compare pastures and hayfields at the mean A1 thickness instead.
ordicomparisons(pmod, "Use", comparison = "Pasture - Hayfield",
               newdata = "mean", permutations = perm)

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

## Construct treatment profiles for heath alone.
fixed <- ordicontrasts(imod, "treatment", newdata = data.frame(
    habitat = factor("heath", levels = levels(idat$habitat))))
fixed
}
\seealso{\code{\link{ordicomparisons}}, \code{\link{rda}},
\code{\link{cca}}, \code{\link{dbrda}}}
\keyword{models}
\keyword{multivariate}
