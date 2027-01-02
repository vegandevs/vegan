ordicomparisons <- function(object, ...)
    UseMethod("ordicomparisons")

ordicomparisons.default <- function(object, ...)
    stop("no 'ordicomparisons' method for objects of class ",
         paste(class(object), collapse = "/"))

ordicontrasts <- function(object, ...)
    UseMethod("ordicontrasts")

ordicontrasts.default <- function(object, ...)
    stop("no 'ordicontrasts' method for objects of class ",
         paste(class(object), collapse = "/"))

## Report unused arguments without evaluating them. Profile settings
## reach ... only when the caller supplied an existing profile table.
.checkComparisonDots <- function(...)
{
    n <- ...length()
    if (!n)
        return(invisible(NULL))
    args <- ...names()
    if (is.null(args))
        args <- rep.int("", n)
    labels <- ifelse(nzchar(args), paste0("'", args, "'"), "<unnamed>")
    msg <- sprintf(ngettext(n, "unused argument %s", "unused arguments %s"),
                   paste(labels, collapse = ", "))
    if (any(args %in% c("variable", "newdata", "by", "wts")))
        msg <- paste0(msg, ". To change 'variable', 'newdata', 'by' or 'wts', ",
                      "create new profiles with ordicontrasts().")
    stop(msg, call. = FALSE)
}

ordicontrasts.cca <- function(object, variable, newdata = NULL, by = NULL,
                                wts = NULL, ...)
{
    .checkComparisonDots(...)
    if (is.null(object$terms) || is.null(object$terminfo))
        stop("comparison profiles need a model fitted with the formula interface")
    if (length(variable) != 1L || !is.character(variable))
        stop("'variable' must name exactly one factor")
    if (!is.null(by)) {
        if (!is.character(by) || anyNA(by) || anyDuplicated(by))
            stop("'by' must name variables in the reference data")
        if (variable %in% by)
            stop("the focal variable cannot also be a 'by' variable")
    }
    dat <- .comparisonData(object, variable, newdata, by, wts)
    if (!variable %in% names(dat))
        stop(gettextf("variable '%s' was not found in the model data",
                      variable))
    if (!is.factor(dat[[variable]]))
        stop(gettextf("variable '%s' must be a factor", variable))
    predictors <- all.vars(.comparisonFormula(object))
    if (!variable %in% predictors)
        stop(gettextf("variable '%s' is not a constraint in the model",
                      variable))
    ## Formula symbols can also name settings such as a polynomial degree.
    predictors <- intersect(predictors, names(object$terminfo$profile.data))

    Q <- object$CCA$QR
    p <- length(object$terminfo$assign)
    if (is.null(Q) || !p)
        stop("model has no constraints")
    if (object$CCA$qrank < p)
        stop("comparison profiles are not available for aliased constraint matrices")
    ## Undo pivoting to recover the original constraint column names.
    nz <- length(Q$pivot) - p
    columns <- colnames(Q$qr)[order(Q$pivot)][nz + seq_len(p)]

    base <- .comparisonNewdata(predictors, dat, variable, by, newdata)
    split <- .comparisonSplit(base, by)
    needed <- setdiff(predictors, variable)
    absent <- setdiff(needed, names(base))
    if (length(absent))
        stop("missing predictors in 'newdata': ", paste(absent, collapse = ", "))
    meta <- .profileMetadata(predictors, dat, base, variable, by, newdata, wts)
    covariates <- intersect(intersect(names(base), names(dat)), predictors)
    covariates <- Filter(function(x) is.numeric(x) && any(!is.na(x)),
                         dat[covariates])
    ranges <- lapply(covariates, range, na.rm = TRUE)
    lev <- levels(droplevels(dat[[variable]]))
    ordered <- is.ordered(dat[[variable]])
    ## Use fitted levels for display and selection, but evaluate the
    ## formula on the original inputs. For example, relevel(g, "B") must
    ## not change the codes used by as.numeric(g) in another term.
    original <- object$terminfo$profile.data
    focal <- original[[variable]][match(lev, dat[[variable]])]
    inputs <- .comparisonInputs(base[needed], original, is.data.frame(newdata))
    refs <- lapply(seq_along(split), function(g) {
        take <- split[[g]]
        gd <- base[take, , drop = FALSE]
        gw <- .comparisonWeights(gd, wts, take, nrow(base))
        ## Extra grouping or weight columns must not override formula
        ## settings such as the degree in poly(x, degree).
        R <- .comparisonRows(object, inputs[take, , drop = FALSE], variable,
                             focal, gw, columns, at.mean = is.character(newdata))
        group <- if (length(by)) gd[1L, by, drop = FALSE] else NULL
        extra <- .comparisonExtrapolation(gd, ranges)
        list(reference.rows = R$mean, error = R$error, group = group,
             weights = gw, n.reference = nrow(gd),
             extrapolated = any(extra), extrapolation = extra)
    })

    labels <- make.unique(c("Profile", "N.reference", "Extrapolated",
                            variable, by))
    tabs <- lapply(refs, function(z) {
        tab <- data.frame(Profile = rep.int("", length(lev)),
                          stringsAsFactors = FALSE)
        tab[[labels[4L]]] <- factor(lev, levels = lev, ordered = ordered)
        if (!is.null(z$group)) {
            group <- z$group[rep.int(1L, length(lev)), , drop = FALSE]
            names(group) <- labels[-seq_len(4L)]
            tab <- cbind(tab, group, row.names = NULL)
        }
        tab$N.reference <- rep.int(z$n.reference, length(lev))
        tab$Extrapolated <- rep.int(z$extrapolated, length(lev))
        tab
    })
    out <- do.call(rbind, tabs)
    rownames(out) <- NULL
    ids <- paste0("b", seq_len(nrow(out)))
    clash <- ids %in% lev
    if (any(clash)) {
        ids[clash] <- paste0(".", ids[clash])
        ids <- make.unique(c(lev, ids))[length(lev) + seq_along(ids)]
    }
    out$Profile <- ids
    R <- do.call(rbind, lapply(refs, `[[`, "reference.rows"))
    rownames(R) <- out$Profile
    group.index <- rep(seq_along(refs), each = length(lev))

    ## Profile identifiers link the displayed rows to the fitted design rows.
    attr(out, "profile.matrix") <- R
    attr(out, "group.index") <- group.index
    attr(out, "reference") <- refs
    attr(out, "reference.data") <- base
    attr(out, "model") <- object
    attr(out, "variable") <- variable
    attr(out, "levels") <- lev
    attr(out, "by") <- by
    attr(out, "newdata") <- newdata
    attr(out, "weights") <- wts
    attr(out, "population") <- meta$population
    attr(out, "averaged") <- meta$averaged
    attr(out, "fixed") <- meta$fixed
    attr(out, "weight.label") <- meta$weights
    attr(out, "extrapolation") <- .comparisonExtrapolation(base, ranges)
    class(out) <- c("vegan_contrasts", "data.frame")
    out
}

print.vegan_contrasts <- function(x, ...)
{
    none <- function(z) if (length(z)) paste(z, collapse = ", ") else "none"
    cat("Comparison profiles for constrained ordination\n\n")
    cat("Focal variable:      ", attr(x, "variable"), "\n")
    if (length(attr(x, "by")))
        cat("By:                  ", paste(attr(x, "by"), collapse = ", "),
            "\n")
    cat("Reference population:", attr(x, "population"), "\n")
    cat("Averaged over:       ", none(attr(x, "averaged")), "\n")
    if (length(attr(x, "fixed")))
        cat("Fixed at:            ", none(attr(x, "fixed")), "\n")
    cat("Weights:             ", attr(x, "weight.label"), "\n\n")
    print.data.frame(x, row.names = FALSE, ...)
    invisible(x)
}

ordicomparisons.cca <-
    function(object, variable, comparison = "pairwise", reference = NULL,
             newdata = NULL, by = NULL, joint = FALSE,
             permutations = how(nperm = 999), strata = NULL,
             parallel = getOption("mc.cores"), adjust = "none", wts = NULL,
             ..., .keep.perm = FALSE)
{
    .checkComparisonDots(...)
    profiles <- ordicontrasts(object, variable = variable,
                                 newdata = newdata, by = by, wts = wts)
    ordicomparisons(profiles, comparison = comparison, reference = reference,
                joint = joint, permutations = permutations, strata = strata,
                parallel = parallel, adjust = adjust, .keep.perm = .keep.perm)
}

ordicomparisons.vegan_contrasts <-
    function(object, comparison = "pairwise", reference = NULL,
             joint = FALSE, permutations = how(nperm = 999), strata = NULL,
             parallel = getOption("mc.cores"), adjust = "none", ...,
             .keep.perm = FALSE)
{
    .checkComparisonDots(...)
    adjust <- match.arg(adjust, p.adjust.methods)
    if (!is.logical(joint) || length(joint) != 1L || !is.null(dim(joint)) ||
        is.na(joint))
        stop("'joint' must be TRUE or FALSE")

    fit <- attr(object, "model")
    R <- attr(object, "profile.matrix")
    refs <- attr(object, "reference")
    error <- do.call(rbind, lapply(refs, `[[`, "error"))
    ids <- object$Profile
    lev <- attr(object, "levels")
    by <- attr(object, "by")
    groups <- attr(object, "group.index")
    if (is.null(error))
        stop("recreate the profiles with 'ordicontrasts()' to account for ",
             "rounding in the profile means")
    if (is.null(R) || !identical(dim(R), dim(error)) || nrow(R) != nrow(object) ||
        !identical(rownames(R), ids) || length(groups) != nrow(object))
        stop("profile rows no longer match their retained model matrix; ",
             "reconstruct them with 'ordicontrasts()'")
    Q <- fit$CCA$QR
    p <- ncol(R)
    nz <- length(Q$pivot) - p
    tested <- Q$rank - p + seq_len(p)
    pivot <- Q$pivot[tested] - nz
    triangular <- qr.R(Q)[tested, tested, drop = FALSE]
    basis <- qr.qy(Q, diag(nrow = nrow(Q$qr), ncol = Q$rank))
    perm <- .comparisonPermutations(permutations, nrow(basis), strata)
    if (!nrow(perm))
        parallel <- 1

    weights <- .comparisonContrastSets(comparison, ids, lev, reference)
    contrasts <- lapply(split(weights, names(weights)), function(z)
        do.call(rbind, unname(z)))
    make.specs <- function(A, take, group) {
        L <- .comparisonMatrix(A, R[take, , drop = FALSE],
                               error[take, , drop = FALSE])
        lapply(seq_len(nrow(A)), function(i)
            list(label = rownames(A)[i], L = L[i, , drop = FALSE],
                 group = group))
    }
    specs <- list()
    if (!is.null(contrasts$level)) {
        specs <- unlist(lapply(unique(groups), function(g)
            make.specs(contrasts$level, groups == g, refs[[g]]$group)),
            recursive = FALSE)
    }
    if (!is.null(contrasts$profile)) {
        ## Explicit profile comparisons have no single group in a mixed table.
        group <- if (length(by) && length(specs))
            specs[[1L]]$group[NA_integer_, , drop = FALSE] else NULL
        specs <- c(specs, make.specs(contrasts$profile, TRUE, group))
    }
    if (joint && length(specs) > 1L) {
        L <- do.call(rbind, lapply(specs, `[[`, "L"))
        if (length(by) && !is.null(contrasts$level)) {
            group <- do.call(rbind, lapply(specs, `[[`, "group"))
            rownames(L) <- .comparisonGroupLabels(rownames(L), by, group)
        }
        specs <- list(list(label = paste(rownames(L), collapse = "; "),
                           L = L, group = NULL))
    }

    ## All rows use the same fitted model and permutations. Reuse the
    ## test for identical contrasts, but keep each requested result row.
    L <- lapply(specs, `[[`, "L")
    first <- .comparisonIndex(L)
    total <- .r2Total(fit)
    ## Only ANOVA needs the permutation statistics for all comparisons.
    F.perm <- if (.keep.perm && nrow(perm))
        matrix(NA_real_, nrow(perm), length(specs))
    tests <- tabs <- vector("list", length(specs))
    for (i in seq_along(specs)) {
        spec <- specs[[i]]
        j <- first[i]
        if (j == i) {
            z <- .comparisonTest(fit, basis, triangular, pivot, spec$L, perm,
                                 parallel)
            if (!is.null(F.perm))
                F.perm[, i] <- z$F.perm
            z$F.perm <- NULL
        } else {
            z <- tests[[j]]
            if (!is.null(F.perm))
                F.perm[, i] <- F.perm[, j]
        }
        tests[[i]] <- z
        tab <- data.frame(Comparison = spec$label, Df = z$df,
                          Inertia = z$inertia,
                          R2 = z$inertia / total,
                          F = z$F, N.Perm = nrow(perm),
                          check.names = FALSE)
        tab[["Pr(>F)"]] <- z$p
        if (!is.null(group <- spec$group)) {
            reserved <- c(names(tab), "Pr(>F).adj")
            labels <- make.unique(c(reserved, names(group)))
            names(group) <- labels[-seq_along(reserved)]
            tab <- cbind(group, tab, row.names = NULL)
        }
        tabs[[i]] <- tab
    }
    out <- do.call(rbind, tabs)
    rownames(out) <- NULL
    loss <- do.call(rbind, lapply(tests, `[[`, "loss"))
    if (any(loss > 0L)) {
        attr(out, "rank.loss") <- loss
        .warnComparisonLoss(loss, nrow(perm))
    }
    ## An unavailable p-value must not shrink the requested family.
    if (adjust != "none")
        out[["Pr(>F).adj"]] <- p.adjust(out[["Pr(>F)"]], method = adjust,
                                       n = nrow(out))
    attr(out, "comparison.matrices") <- list(profiles = R, comparisons = L)
    attr(out, "contrasts") <- object
    attr(out, "model") <- fit
    attr(out, "estimable") <- rep.int(TRUE, nrow(out))
    attr(out, "extrapolation") <- attr(object, "extrapolation")
    attr(out, "variable") <- attr(object, "variable")
    attr(out, "comparison") <- comparison
    attr(out, "newdata") <- attr(object, "newdata")
    attr(out, "by") <- by
    attr(out, "adjust") <- adjust
    attr(out, "weights") <- attr(object, "weights")
    attr(out, "joint") <- joint
    attr(out, "Random.seed") <- attr(perm, "seed")
    attr(out, "control") <- attr(perm, "control")
    attr(out, "F.perm") <- F.perm
    class(out) <- c("vegan_comparisons", "data.frame")
    out
}

print.vegan_comparisons <- function(x, ...)
{
    if (isTRUE(x$N.Perm[1L] == 0))
        cat("Comparison statistics without permutations\n")
    else {
        cat("Permutation comparisons for constrained ordination\n")
        if (inherits(attr(x, "model"), "adonis2_fit"))
            cat(.adonisComparisonHead(x))
    }
    cat("Variable:", attr(x, "variable"), "\n\n")
    print.data.frame(x, ...)
    invisible(x)
}

.comparisonData <- function(object, variable, newdata, by, wts)
{
    dat <- object$terminfo$profile.data
    if (is.null(dat))
        stop("the model has no saved predictors for comparisons. ",
             "Refit it with a factor and a data frame supplied in 'data'.")
    ## Only consult the original data for explicitly requested columns
    ## outside the model. Check the fitted rows before adding them.
    extra <- if (!is.data.frame(newdata)) by
    if (is.null(newdata) && is.character(wts))
        extra <- c(extra, wts)
    extra <- setdiff(extra, names(dat))
    if (length(extra)) {
        cols <- setdiff(names(dat), attr(dat, "external"))
        source <- tryCatch({
            data <- eval(object$call$data, environment(object$terms))
            .ordiDataRows(data, c(cols, extra), object$subset, object$na.action)
        }, error = function(e) NULL)
        if (!length(cols) || !all(c(cols, extra) %in% names(source)) ||
            !identical(source[cols], dat[cols]))
            stop("cannot match the requested grouping or weight columns ",
                 "to the fitted observations. Supply them with the ",
                 "predictors in 'newdata'.")
        dat[extra] <- source[extra]
    }
    xlev <- object$terminfo$xlev
    Terms <- object$terminfo$constraint.terms
    wrapped <- attr(Terms, "factor.terms")
    if (!is.null(Terms)) {
        keys <- names(attr(Terms, "dataClasses"))
        unused <- keys[rowSums(attr(Terms, "factors")) == 0]
        xlev <- xlev[!names(xlev) %in% unused]
        if (is.null(wrapped) &&
            length(setdiff(intersect(names(xlev), keys), names(dat))))
            stop("refit the model to retain the levels of factors created in the formula")
    }
    for (nm in union(intersect(names(xlev), names(dat)), names(wrapped))) {
        term <- wrapped[[nm]]
        if (is.null(term))
            term <- nm
        if (is.na(term)) {
            if (nm == variable || !is.data.frame(newdata))
                stop(gettextf("cannot match '%s' to a single fitted factor. ", nm),
                     "Create the factor in 'data' before fitting the model.")
            next
        }
        dat[[nm]] <- factor(dat[[nm]], levels = xlev[[term]],
                            ordered = isTRUE(object$terminfo$ordered[[term]]))
    }
    dat
}

## Restore the class and levels in effect before the formula, subset and
## missing-value exclusions were applied.
.comparisonInputs <- function(data, original, supplied)
{
    for (v in names(data)) {
        x <- original[[v]]
        if (is.factor(x)) {
            if (!identical(levels(x), levels(data[[v]])) ||
                !is.null(attr(data[[v]], "contrasts")) ||
                is.ordered(x) != is.ordered(data[[v]])) {
                f <- factor(data[[v]], levels = levels(x), ordered = is.ordered(x))
                if (any(is.na(f) & !is.na(data[[v]])))
                    stop(gettextf("unknown level of '%s' in 'newdata'", v))
                data[[v]] <- f
            }
        } else if (!supplied && is.factor(data[[v]]))
            data[[v]] <- x[match(as.character(data[[v]]), as.character(x))]
    }
    data
}

.comparisonNewdata <- function(predictors, dat, variable, by, newdata)
{
    if (is.null(newdata))
        return(dat)
    if (is.character(newdata)) {
        choices <- c("balanced", "mean")
        if (length(newdata) != 1L || !newdata %in% choices)
            stop("character 'newdata' must be \"balanced\" or \"mean\"")
        vars <- unique(c(setdiff(predictors, variable), by))
        if (newdata == "mean")
            return(.comparisonMeanData(dat, vars, by))
        vals <- lapply(vars, function(v) {
            x <- dat[[v]]
            if (is.factor(x)) sort(unique(x))
            else if (is.numeric(x)) .comparisonMean(x)
            else unique(x)
        })
        names(vals) <- vars
        if (!length(vals))
            return(dat[1L, vars, drop = FALSE])
        return(expand.grid(vals, KEEP.OUT.ATTRS = FALSE,
                           stringsAsFactors = FALSE))
    }
    if (!is.data.frame(newdata))
        stop("'newdata' must be NULL, \"balanced\", \"mean\", or a data frame")
    newdata
}

## A centred predictor can have a small rounding residual. Once the mean
## is used as a fixed setting, the scale of the original data is lost.
.comparisonMean <- function(x)
{
    m <- mean(x)
    if (is.finite(m) && abs(m) <= 8 * .Machine$double.eps * mean(abs(x)))
        return(0)
    m
}

.comparisonTypicalValue <- function(x)
{
    ok <- !is.na(x)
    if (!any(ok))
        stop("cannot construct a mean-or-mode profile from all-missing values")
    if (is.numeric(x))
        return(.comparisonMean(x[ok]))
    if (is.factor(x)) {
        count <- tabulate(as.integer(x[ok]), nbins = nlevels(x))
        return(factor(levels(x)[which.max(count)], levels = levels(x),
                      ordered = is.ordered(x)))
    }
    observed <- x[ok]
    values <- unique(observed)
    values[which.max(tabulate(match(observed, values)))]
}

.comparisonMeanData <- function(dat, vars, by)
{
    if (!length(vars))
        return(dat[1L, vars, drop = FALSE])
    groups <- .comparisonSplit(dat, by)
    rows <- lapply(groups, function(take) {
        gd <- dat[take, , drop = FALSE]
        values <- lapply(vars, function(v) {
            if (v %in% by) gd[[v]][1L]
            else .comparisonTypicalValue(gd[[v]])
        })
        names(values) <- vars
        as.data.frame(values, optional = TRUE, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

.profileMetadata <- function(predictors, dat, base, variable, by, newdata, wts)
{
    vars <- setdiff(predictors, c(variable, by))
    fixed <- character()
    if (is.null(newdata)) {
        population <- paste0("fitted analysis data (", nrow(base), " rows)")
        averaged <- vars
    } else if (is.character(newdata)) {
        if (newdata == "balanced") {
            population <- paste0("balanced reference grid (", nrow(base),
                                 " rows)")
            numeric <- vars[vapply(dat[vars], is.numeric, logical(1))]
            averaged <- setdiff(vars, numeric)
            if (length(numeric))
                fixed <- paste0(numeric, " = ",
                    vapply(base[numeric], function(x)
                        format(signif(x[[1L]], 6L), trim = TRUE),
                        character(1)))
        } else {
            what <- if (nrow(base) == 1L) "profile" else "profiles"
            population <- paste0("mean-or-mode reference ", what, " (",
                                 nrow(base), if (nrow(base) == 1L) " row)"
                                 else " rows)")
            averaged <- character()
            if (length(vars)) {
                if (length(by))
                    fixed <- paste0(vars, " = mean/mode within ",
                                    paste(by, collapse = ", "))
                else
                    fixed <- paste0(vars, " = ", vapply(base[vars],
                        function(x) {
                            z <- x[[1L]]
                            if (is.numeric(z))
                                format(signif(z, 6L), trim = TRUE)
                            else as.character(z)
                        }, character(1)))
            }
        }
    } else {
        population <- paste0("user-supplied data (", nrow(base), " rows)")
        present <- intersect(vars, names(base))
        is.fixed <- vapply(base[present], function(x)
            length(unique(x[!is.na(x)])) <= 1L, logical(1))
        fixed.vars <- present[is.fixed]
        averaged <- setdiff(vars, fixed.vars)
        if (length(fixed.vars))
            fixed <- paste0(fixed.vars, " = ", vapply(base[fixed.vars],
                function(x) as.character(x[which(!is.na(x))[1L]]),
                character(1)))
    }
    if (length(by) && length(averaged))
        averaged <- paste0(averaged, " within ", paste(by, collapse = ", "))
    weights <- if (is.null(wts)) "equal" else if (is.character(wts)) wts
               else "supplied numeric weights"
    if (length(by))
        weights <- paste(weights, "within", paste(by, collapse = ", "),
                         "groups")
    list(population = population, averaged = averaged, fixed = fixed,
         weights = weights)
}

.comparisonExtrapolation <- function(newdata, ranges)
{
    vapply(names(ranges), function(v) {
        r <- ranges[[v]]
        any(newdata[[v]] < r[1L] | newdata[[v]] > r[2L], na.rm = TRUE)
    }, logical(1))
}

.comparisonSplit <- function(dat, by)
{
    if (!nrow(dat))
        stop("'newdata' must contain at least one row")
    if (!length(by))
        return(list(seq_len(nrow(dat))))
    if (any(!by %in% names(dat)))
        stop("the reference population must contain all 'by' variables")
    if (anyNA(dat[by], recursive = TRUE))
        stop("'by' variables must not contain missing values")
    ## Integer codes keep different groups with the same pasted label apart.
    group <- lapply(dat[by], function(x) as.integer(as.factor(x)))
    split(seq_len(nrow(dat)), interaction(group, drop = TRUE, lex.order = TRUE))
}

.comparisonWeights <- function(dat, wts, take, n)
{
    if (is.null(wts))
        w <- rep.int(1, nrow(dat))
    else if (is.character(wts) && length(wts) == 1L && wts %in% names(dat))
        w <- dat[[wts]]
    else if (is.numeric(wts) && length(wts) == n)
        w <- wts[take]
    else if (is.numeric(wts) && length(wts) == nrow(dat))
        w <- wts
    else
        stop("'wts' must be a numeric vector or a column in 'newdata'")
    if (!is.numeric(w) || any(!is.finite(w)) || any(w < 0) || !any(w > 0))
        stop("comparison weights must be non-negative, finite, and sum ",
             "above zero")
    w <- w / max(w)
    w / sum(w)
}

.comparisonFormula <- function(object)
{
    Terms <- terms(object)
    labs <- attr(Terms, "term.labels")
    labs <- labs[!grepl("^Condition\\(", labs)]
    reformulate(labs, intercept = attr(Terms, "intercept"),
                env = environment(Terms))
}

.comparisonRows <- function(object, dat, variable, focal, w, columns,
                            at.mean)
{
    Terms <- object$terminfo$constraint.terms
    if (is.null(Terms)) {
        f <- .comparisonFormula(object)
        vars <- attr(terms(f), "variables")[-1L]
        if (any(vapply(vars, is.call, logical(1))))
            stop("refit the model to retain fitted transformations for comparisons")
        Terms <- terms(f)
    }
    ctr <- object$terminfo$contrasts
    xlev <- object$terminfo$xlev
    ## A formula such as ~ . - z still lists z among the variables
    ## evaluated by model.frame(), even though no term uses it.
    factors <- attr(Terms, "factors")
    active <- rowSums(factors) > 0
    if (any(!active)) {
        attr(Terms, "factors") <- factors[active, , drop = FALSE]
        for (nm in c("variables", "predvars"))
            attr(Terms, nm) <- attr(Terms, nm)[c(TRUE, active)]
        attr(Terms, "dataClasses") <- attr(Terms, "dataClasses")[active]
        ctr <- ctr[names(ctr) %in% rownames(factors)[active]]
    }
    ## A term such as scale(x) can have been fitted with x taken entirely
    ## from the formula environment. Its original values are then unknown.
    for (expr in as.list(attr(Terms, "variables"))[-1L]) {
        if (is.call(expr) && !any(all.vars(expr) %in% c(variable, names(dat))))
            stop(gettextf("no predictor values were saved for '%s'. ",
                          deparse1(expr)),
                 "Refit the model with the predictors in 'data'.")
    }
    variables <- names(attr(Terms, "dataClasses"))
    if (is.null(variables))
        variables <- all.vars(Terms)
    xlev <- xlev[names(xlev) %in% variables]
    if (length(xlev) && is.null(ctr))
        stop("refit the model to retain its factor contrast coding for comparisons")
    pred <- attr(Terms, "predvars")
    if (any(all.names(pred) %in% .ordiTransforms))
        attr(Terms, "predvars") <- .comparisonPrediction(pred, dat,
                                                        environment(Terms), at.mean)
    out <- error <- matrix(0, length(focal), length(columns),
                           dimnames = list(as.character(focal), columns))
    for (i in seq_along(focal)) {
        nd <- dat
        nd[[variable]] <- focal[i]
        mf <- model.frame(Terms, nd, na.action = na.fail, xlev = xlev)
        mm <- model.matrix(Terms, mf, contrasts.arg = ctr)
        ## Different terms can produce the same column name, as in g + gB.
        ## Keep the fitted order and omit the intercept by position.
        term <- attr(mm, "assign")
        keep <- which(term > 0L)
        term <- term[keep]
        if (!identical(term, object$terminfo$assign))
            stop("the number of columns per term differs between the ",
                 "reference data and the fitted model")
        ## A matrix predictor in newdata can have its columns in a
        ## different order. Match names only within the affected term.
        actual <- colnames(mm)[keep]
        for (j in unique(term[actual != columns])) {
            k <- which(term == j)
            pos <- match(columns[k], actual[k])
            if (anyNA(pos) || anyDuplicated(pos))
                stop(gettextf("cannot match the columns for '%s' in the reference data to the fitted model",
                              attr(Terms, "term.labels")[j]))
            keep[k] <- keep[k[pos]]
        }
        avg <- .Call(do_profileMeans, mm[, keep, drop = FALSE], w,
                     PACKAGE = "vegan")
        out[i, ] <- avg[1L, ]
        error[i, ] <- avg[2L, ]
    }
    list(mean = out, error = error)
}

## A transformation inside an unfamiliar function may have lost its
## fitted settings. Fail only if the function uses that argument.
.comparisonPrediction <- function(expr, data, env, at.mean)
{
    if (missing(expr))
        return(quote(expr = ))
    if (!is.call(expr))
        return(expr)
    for (i in seq_along(expr)[-1L])
        expr[i] <- list(.comparisonPrediction(expr[[i]], data, env, at.mean))
    transform <- ordiTransform(expr, data, env)
    if (!is.null(transform$active))
        expr[[1L]] <- transform$active
    name <- transform$name
    if (is.null(name) || name == "wrapper")
        return(expr)
    centre <- spread <- NULL
    if (name %in% c("scale", "scale.default")) {
        spread <- attr(expr, "spread")
        expr <- match.call(base::scale, expr)
        centre <- expr$center
        ready <- (is.numeric(centre) || identical(centre, FALSE)) &&
            (is.numeric(expr$scale) || identical(expr$scale, FALSE))
    } else if (name %in% c("poly", "polym")) {
        ready <- isTRUE(expr$raw) || is.list(expr$coefs)
        if (name == "poly" && is.list(expr$coefs)) {
            expr <- match.call(stats::poly, expr)
            centre <- expr$coefs$alpha[1L]
            if (length(centre)) {
                ## The squared norms of 1 and x - mean(x) give the spread.
                norm2 <- expr$coefs$norm2
                spread <- sqrt(norm2[3L]) / sqrt(norm2[2L])
            }
        }
    } else
        ready <- all(c("knots", "Boundary.knots") %in% names(expr))
    if (!ready) {
        msg <- gettextf("the model did not save the fitted settings for '%s'. Use the transformation directly in the model formula.",
                        deparse1(expr))
        return(substitute(base::stop(MSG, call. = FALSE), list(MSG = msg)))
    }
    if (at.mean && is.numeric(centre) && length(centre) == 1L) {
        tol <- 8 * .Machine$double.eps * max(abs(centre), spread, na.rm = TRUE)
        expr$x <- as.call(list(.comparisonAtCentre, expr$x, centre, tol))
    }
    expr
}

## mean() can differ slightly from the fitted centre. Correct only
## automatic settings, before a wrapper such as as.numeric() discards
## the scaling attributes.
.comparisonAtCentre <- function(x, centre, tol)
{
    if (is.numeric(x) && all(abs(x - centre) <= tol))
        x[] <- centre
    x
}

## Explicit profile identifiers can cross groups. Factor-level recipes and
## equations are evaluated separately within each group.
.comparisonUsesProfileRows <- function(comparison, ids, nlevels)
{
    recipes <- c("pairwise", "sequential", "consecutive", "reference",
                 "trt.vs.ctrl", "deviation", "effect", "helmert", "poly")
    if (is.character(comparison)) {
        if (length(comparison) == 1L && comparison %in% recipes)
            return(FALSE)
        return(any(vapply(comparison, function(z) {
            expr <- try(str2lang(z), silent = TRUE)
            !inherits(expr, "try-error") && any(all.vars(expr) %in% ids)
        }, logical(1))))
    }
    if (is.numeric(comparison)) {
        n <- if (is.matrix(comparison)) ncol(comparison) else length(comparison)
        keys <- if (is.matrix(comparison)) colnames(comparison)
                else names(comparison)
        if (!is.null(keys) && any(keys %in% ids))
            return(TRUE)
        return(length(ids) != nlevels && n == length(ids))
    }
    FALSE
}

.comparisonContrastSets <- function(comparison, ids, levels, reference)
{
    if (!length(comparison))
        stop("'comparison' must contain at least one specification")
    if (!is.list(comparison)) {
        if (.comparisonUsesProfileRows(comparison, ids, length(levels)))
            return(list(profile = .comparisonContrasts(comparison, ids)))
        return(list(level = .comparisonContrasts(comparison, levels, reference)))
    }

    sets <- lapply(comparison, .comparisonContrastSets, ids = ids,
                   levels = levels, reference = reference)
    labels <- names(sets)
    for (i in which(!is.na(labels) & nzchar(labels))) {
        one <- sum(vapply(sets[[i]], nrow, integer(1))) == 1L
        sets[[i]] <- lapply(sets[[i]], function(A) {
            rownames(A) <- if (one) labels[i] else
                paste(labels[i], rownames(A), sep = ": ")
            A
        })
    }
    do.call(c, unname(sets))
}

.comparisonContrasts <- function(comparison, keys, reference = NULL)
{
    k <- length(keys)
    recipe <- length(comparison) == 1L && is.character(comparison) &&
        comparison %in% c("pairwise", "sequential", "consecutive",
                          "reference", "trt.vs.ctrl", "deviation",
                          "effect", "helmert", "poly")
    if (recipe) {
        if (k < 2L)
            stop("at least two quantities are needed for comparisons")
        if (comparison == "pairwise") {
            cmb <- combn(k, 2L)
            A <- matrix(0, ncol = k, nrow = ncol(cmb))
            for (i in seq_len(nrow(A))) A[i, cmb[, i]] <- c(-1, 1)
        } else if (comparison %in% c("sequential", "consecutive")) {
            A <- matrix(0, ncol = k, nrow = k - 1L)
            for (i in seq_len(k - 1L)) A[i, i:(i + 1L)] <- c(-1, 1)
        } else if (comparison %in% c("reference", "trt.vs.ctrl")) {
            if (is.null(reference)) reference <- keys[[1L]]
            ref <- match(reference, keys)
            if (length(ref) != 1L || is.na(ref))
                stop("'reference' must name one of the quantities")
            take <- setdiff(seq_len(k), ref)
            A <- matrix(0, nrow = length(take), ncol = k)
            for (i in seq_along(take)) A[i, c(ref, take[i])] <- c(-1, 1)
        } else if (comparison %in% c("deviation", "effect")) {
            A <- diag(k) - matrix(1 / k, k, k)
        } else if (comparison == "helmert") {
            A <- t(stats::contr.helmert(k))
        } else {
            A <- t(stats::contr.poly(k))
        }
        colnames(A) <- keys
        rownames(A) <- .comparisonLabels(A, keys)
        return(A)
    }
    if (is.character(comparison)) {
        A <- do.call(rbind, lapply(comparison, .comparisonExpression,
                                   keys = keys))
        rownames(A) <- if (!is.null(names(comparison)) &&
                           all(nzchar(names(comparison)))) names(comparison)
                      else comparison
    } else if (is.numeric(comparison)) {
        if (is.matrix(comparison)) {
            A <- comparison
        } else {
            A <- matrix(comparison, nrow = 1L,
                        dimnames = list(NULL, names(comparison)))
        }
        if (!is.null(colnames(A))) {
            if (ncol(A) != k || anyDuplicated(colnames(A)) ||
                !setequal(colnames(A), keys))
                stop("named contrast columns must match the quantities exactly")
            A <- A[, keys, drop = FALSE]
        } else if (ncol(A) != k) {
            stop("numeric comparisons must have one column per quantity")
        }
        if (is.null(rownames(A))) rownames(A) <- .comparisonLabels(A, keys)
    } else {
        stop("unsupported 'comparison' specification")
    }
    colnames(A) <- keys
    A
}

.comparisonMatrix <- function(A, R, error)
{
    if (!length(A) || any(!is.finite(A)))
        stop("comparison weights must be finite and non-empty")
    L <- matrix(0, nrow(A), ncol(R), dimnames = list(rownames(A), colnames(R)))
    for (i in seq_len(nrow(A))) {
        a <- A[i, ]
        take <- which(a != 0)
        if (!length(take))
            next
        a <- a[take]
        anchor <- which.max(abs(a))
        a <- a / abs(a[anchor])
        if (abs(sum(a)) > 8 * .Machine$double.eps * sum(abs(a)))
            stop("comparison weights must sum to zero")
        ## Subtract a common profile before multiplication so a large
        ## shared offset cannot swamp a small difference.
        diffs <- sweep(R[take, , drop = FALSE], 2L, R[take[anchor], ], "-")
        if (any(!is.finite(diffs)))
            stop("comparison produced non-finite model-matrix differences")
        x <- drop(crossprod(a, diffs))
        if (any(!is.finite(x)))
            stop("comparison produced non-finite model-matrix differences")
        ## Allow for rounding in the profile means as well as in this
        ## product, before normalising any nonzero contrast directions.
        bound <- drop(crossprod(8 * .Machine$double.eps * abs(a), abs(diffs)))
        bound <- bound + drop(crossprod(abs(a), error[take, , drop = FALSE]))
        x[abs(x) <= bound] <- 0
        L[i, ] <- x
    }
    L
}

.comparisonExpression <- function(expression, keys)
{
    if (length(expression) != 1L)
        stop("each comparison equation must be one character string")
    expr <- tryCatch(str2lang(expression), error = function(e)
        stop("invalid comparison expression: ", conditionMessage(e)))
    zero <- setNames(numeric(length(keys)), keys)
    badEquation <- function()
        stop("write one comparison per string, e.g. 'A - B = 0'. ",
             "The right-hand side must be zero. To test several differences ",
             "together, supply a vector and set 'joint = TRUE'.")
    walk <- function(e, numeric.only = FALSE) {
        if (is.numeric(e) && length(e) == 1L)
            return(list(coef = zero, constant = as.numeric(e)))
        ## R has no empty symbol. An empty factor level is written as "".
        if (is.name(e) || identical(e, "")) {
            if (numeric.only)
                badEquation()
            nm <- as.character(e)
            i <- match(nm, keys)
            if (is.na(i))
                stop(gettextf("unknown comparison name '%s'", nm))
            z <- zero
            z[i] <- 1
            return(list(coef = z, constant = 0))
        }
        if (!is.call(e) || !is.name(e[[1L]]) || !is.null(names(e)))
            stop("comparison expressions must be linear")
        op <- as.character(e[[1L]])
        if (op == "=")
            badEquation()
        if (op == "(" && length(e) == 2L)
            return(walk(e[[2L]], numeric.only))
        if (!op %in% c("+", "-", "*", "/"))
            stop(gettextf("operator '%s' is not allowed", op))
        if (length(e) == 2L && op %in% c("+", "-")) {
            a <- walk(e[[2L]], numeric.only)
            if (op == "-") {
                a$coef <- -a$coef
                a$constant <- -a$constant
            }
            return(a)
        }
        if (length(e) != 3L) stop("invalid linear comparison expression")
        a <- walk(e[[2L]], numeric.only)
        b <- walk(e[[3L]], numeric.only)
        if (any(!is.finite(c(a$coef, a$constant, b$coef, b$constant))))
            stop("comparison expressions must have finite weights and constants")
        if (op %in% c("+", "-")) {
            s <- if (op == "+") 1 else -1
            return(list(coef = a$coef + s * b$coef,
                        constant = a$constant + s * b$constant))
        }
        if (op == "*") {
            if (all(a$coef == 0))
                return(list(coef = a$constant * b$coef,
                            constant = a$constant * b$constant))
            if (all(b$coef == 0))
                return(list(coef = b$constant * a$coef,
                            constant = b$constant * a$constant))
            stop("multiplication is only allowed by numeric constants")
        }
        if (any(b$coef != 0) || b$constant == 0)
            stop("division is only allowed by a non-zero numeric constant")
        list(coef = a$coef / b$constant,
             constant = a$constant / b$constant)
    }
    ## An optional top-level equation states the null hypothesis. Allow
    ## only a numeric zero on the right, independently of the left side.
    if (is.call(expr) && identical(expr[[1L]], as.name("="))) {
        if (length(expr) != 3L || !is.null(names(expr)))
            badEquation()
        rhs <- walk(expr[[3L]], numeric.only = TRUE)
        if (!isTRUE(rhs$constant == 0))
            badEquation()
        expr <- expr[[2L]]
    }
    z <- walk(expr)
    if (any(!is.finite(c(z$coef, z$constant))))
        stop("comparison expressions must have finite weights and constants")
    if (z$constant != 0)
        stop("the constant term in a comparison must be zero")
    unname(z$coef)
}

.comparisonLabels <- function(A, keys)
{
    quoted <- make.names(keys) != keys & nzchar(keys)
    keys[quoted] <- encodeString(keys[quoted], quote = "`")
    keys[!nzchar(keys)] <- '""'
    apply(A, 1L, function(a) {
        take <- which(a != 0)
        if (!length(take))
            return("0")
        terms <- keys[take]
        a <- a[take]
        weighted <- abs(a) != 1
        if (any(weighted)) {
            ## Keep simple decimals short, but retain enough digits to
            ## recover the weights when the label is used as an expression.
            w <- abs(a[weighted])
            text <- sprintf("%.15g", w)
            more <- as.numeric(text) != w
            text[more] <- sprintf("%.17g", w[more])
            terms[weighted] <- paste0(text, "*", terms[weighted])
        }
        paste0(paste(terms[a > 0], collapse = " + "), " - ",
               paste(terms[a < 0], collapse = " - "))
    })
}

.comparisonPermutations <- function(permutations, n, strata)
{
    if (is.matrix(permutations)) {
        if (!is.null(strata))
            stop("cannot use 'strata' with a permutation matrix. ",
                 "Generate the permutations within blocks and omit 'strata'.")
        supplied <- permutations
        blocks <- NULL
    } else {
        if (!inherits(permutations, "how"))
            permutations <- how(nperm = permutations)
        nperm <- getNperm(permutations)
        if (!is.numeric(nperm) || length(nperm) != 1L || !is.finite(nperm) ||
            nperm < 0 || nperm != floor(nperm))
            stop("the number of permutations must be a non-negative integer")

        ## Adding blocks cannot restrict permutations already stored by how().
        supplied <- getAllperms(permutations)
        blocks <- getBlocks(permutations)
        if (!is.null(strata)) {
            if (!is.null(blocks) || !is.null(supplied))
                stop("omit 'strata' when the permutation design already ",
                     "specifies blocks or contains stored permutations")
            blocks <- strata
        }
        if (!is.null(blocks)) {
            if (!is.atomic(blocks) || !is.null(dim(blocks)) ||
                length(blocks) != n || anyNA(blocks))
                stop("'strata' or 'blocks' must give one non-missing value ",
                     "per observation used to fit the model")
            ## Empty blocks cause problems during complete enumeration.
            if (is.factor(blocks) && nlevels(blocks) > length(unique(blocks)))
                setBlocks(permutations) <- droplevels(blocks)
            else if (!is.null(strata))
                setBlocks(permutations) <- strata
        }
        ## A complete design takes precedence over its requested count.
        if (nperm == 0 && !getComplete(permutations))
            return(structure(matrix(integer(), 0L, n), control = permutations))
    }
    if (is.matrix(supplied)) {
        if (!is.numeric(supplied) || ncol(supplied) != n || anyNA(supplied) ||
            any(supplied < 1L | supplied > n) ||
            any(apply(supplied, 1L, anyDuplicated) > 0L))
            stop("each row of 'permutations' must contain each observation once")
        if (!is.null(blocks)) {
            id <- as.integer(blocks)
            if (any(id[supplied] != rep(id, each = nrow(supplied))))
                stop("stored permutations move observations between blocks")
        }
    }
    getPermuteMatrix(permutations, n)
}

## Find the first occurrence of each contrast, ignoring its label.
## match() on a list converts numbers to text and can round distinct
## coefficients to the same value. Hexadecimal notation preserves them.
.comparisonIndex <- function(L)
{
    if (length(L) == 1L || !anyDuplicated(lapply(L, as.vector)))
        return(seq_along(L))
    keys <- vapply(L, function(x) paste(sprintf("%a", x), collapse = " "), "")
    match(keys, keys)
}

.comparisonTest <- function(object, basis, triangular, pivot, L, permutations,
                            parallel)
{
    if (!any(L != 0))
        stop("comparison has rank zero")
    if (nrow(basis) - ncol(basis) - 1L < 1L)
        stop("comparison test has no residual degrees of freedom")

    ## If the residualised constraints are Qx R, the hypothesis in Qx
    ## coordinates is L R^-1. Use a triangular solve, respecting pivoting.
    U <- backsolve(triangular, t(L[, pivot, drop = FALSE]), transpose = TRUE)
    if (any(!is.finite(U)))
        stop("comparison is not estimable at the scale of the fitted design")
    size <- apply(abs(U), 2L, max)
    nonzero <- size > 0
    if (!any(nonzero))
        stop("comparison has rank zero")
    U <- sweep(U[, nonzero, drop = FALSE], 2L, size[nonzero], "/")
    rotation <- qr(U, tol = sqrt(.Machine$double.eps))
    rank <- rotation$rank
    constraints <- ncol(basis) - nrow(triangular) + seq_len(nrow(triangular))
    rotated <- basis[, constraints, drop = FALSE] %*%
        qr.Q(rotation, complete = TRUE)
    tested <- seq_len(rank)
    Z0 <- cbind(basis[, -constraints, drop = FALSE],
                rotated[, -tested, drop = FALSE])
    Q <- qr(cbind(Z0, rotated[, tested, drop = FALSE]))
    QZ <- if (ncol(Z0)) qr(Z0) else NULL

    Y <- ordiYbar(object, "initial")
    isDB <- inherits(object, "dbrda")
    inertia <- qrInertia(Q, Y, isDB)
    tol <- nrow(Y) * .Machine$double.eps
    min.residual <- if (isDB) tol * norm(Y, "F") else tol^2 * sum(inertia)
    contrast <- sum(inertia[ncol(Z0) + tested])
    residual <- sum(inertia[seq.int(Q$rank + 1L, nrow(Y))])
    ## A perfectly fitted response can leave a round-off-sized residual.
    if (!is.finite(residual) || abs(residual) <= min.residual)
        stop("comparison test has zero or non-finite residual inertia")

    ## Only the design QR and inertia are needed by permutest.cca().
    ## The ranks describe design spaces regardless of the response inertia.
    fit <- list(Ybar = Y, call = object$call, method = object$method,
                inertia = object$inertia, comparison = TRUE,
                CCA = list(rank = rank, qrank = rank, QR = Q, tot.chi = contrast),
                CA = list(tot.chi = residual))
    if (!is.null(QZ))
        fit$pCCA <- list(rank = QZ$rank, QR = QZ)
    class(fit) <- class(object)
    tst <- permutest.cca(fit, permutations = permutations,
                         model = "reduced", parallel = parallel)
    ## An estimable contrast can have zero inertia. Use the rank of the
    ## permuted design to detect confounding with other effects.
    loss <- c(complete = sum(tst$perm.rank == 0),
              partial = sum(tst$perm.rank > 0 & tst$perm.rank < rank))
    if (!tst$nperm || loss["complete"] == tst$nperm) {
        p <- NA_real_
    } else {
        eps <- sqrt(.Machine$double.eps)
        p <- (sum(tst$F.perm >= tst$F.0 - eps) + 1) / (tst$nperm + 1)
    }
    list(df = rank, inertia = contrast, F = unname(tst$F.0), p = p,
         loss = loss, F.perm = tst$F.perm)
}

.warnComparisonLoss <- function(loss, nperm)
{
    ## Equal counts need not refer to the same permutations in each row.
    complete <- loss[, "complete"]
    partial <- loss[, "partial"]
    count <- function(n) {
        if (nperm == 1L) "the supplied permutation" else
            sprintf("%d of %d permutations", n, nperm)
    }
    msg <- vapply(unique(complete[complete > 0L]), function(n) {
        rows <- which(complete == n)
        where <- if (length(rows) == 1L)
            paste("For row", rows)
        else if (length(rows) == nrow(loss))
            "For each comparison"
        else
            paste("For each of rows", paste(rows, collapse = ", "))
        paste0(where, ", the model could not separate the effect of interest ",
               "from the other effects in ", count(n), ".")
    }, "")
    if (any(partial > 0))
        msg <- c(msg, paste0("The model could estimate fewer independent ",
                             "contrasts for the joint test in ",
                             count(partial), "."))
    if (any(complete == nperm))
        msg <- c(msg, "The p-value is NA when this happens in every permutation.")
    warning(paste(c(msg, "Check the permutation design."), collapse = " "),
            call. = FALSE)
}

.adonisComparisonHead <- function(x)
    paste0("Ordinary pseudo-F statistic under the reduced model\n",
           howHead(attr(x, "control"), nperm = x$N.Perm[1L]))

## Joint tests and ANOVA tables have no separate grouping columns.
## Explicit profile comparisons in a mixed list have no group label.
.comparisonGroupLabels <- function(labels, by, group)
{
    grouped <- !is.na(group[[1L]])
    values <- Map(function(nm, value) paste(nm, value, sep = " = "),
                  by, group[grouped, , drop = FALSE])
    labels[grouped] <- paste0(labels[grouped], " (",
                              do.call(paste, c(unname(values), sep = ", ")), ")")
    labels
}

.comparisonsAnova <- function(x, object)
{
    columns <- c("Df", "Inertia", "F", "Pr(>F)")
    if (attr(x, "adjust") != "none")
        columns <- c(columns, "Pr(>F).adj")
    keep <- x[, columns, drop = FALSE]
    varname <- if (inherits(object, c("capscale", "dbrda")) &&
                   object$adjust == 1)
        "SumOfSqs" else if (inherits(object, "rda")) "Variance" else "ChiSquare"
    names(keep)[2L] <- varname
    labels <- x$Comparison
    group <- seq_len(match("Comparison", names(x)) - 1L)
    if (length(group))
        labels <- .comparisonGroupLabels(labels, attr(x, "by"), x[group])
    rownames(keep) <- make.unique(labels)
    F.perm <- attr(x, "F.perm")
    if (!is.null(F.perm)) {
        colnames(F.perm) <- rownames(keep)
        attr(keep, "F.perm") <- F.perm
    }
    heading <- if (x$N.Perm[1L]) "Permutation test for specified comparisons\n" else
        "Comparison statistics without permutations\n"
    if (inherits(object, "adonis2_fit")) {
        object$call <- object$formula
        if (x$N.Perm[1L])
            heading <- paste0(heading, .adonisComparisonHead(x))
    }
    attr(keep, "heading") <- c(heading, paste("Model:", c(object$call)))
    attr(keep, "Random.seed") <- attr(x, "Random.seed")
    attr(keep, "control") <- attr(x, "control")
    attr(keep, "rank.loss") <- attr(x, "rank.loss")
    class(keep) <- c("anova.cca", "anova", "data.frame")
    keep
}
