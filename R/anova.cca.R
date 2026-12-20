`anova.cca` <-
    function(object, ..., permutations = how(nperm=999), by = NULL,
             model = c("reduced", "direct", "full"),
             parallel = getOption("mc.cores"), strata = NULL,
             cutoff = 1, scope = NULL, test = c("permutation", "parametric"),
             permustat = c("pseudo-F", "modified-F"), groups = NULL)
{
    EPS <- sqrt(.Machine$double.eps) # for permutation P-values
    model <- match.arg(model)
    test <- match.arg(test)
    permustat <- match.arg(permustat)
    if (!is.null(by)) {
        by <- match.arg(by, c("terms", "margin", "axis", "onedf",
                              "contrast"))
        if (by == "axis" && inherits(object, "adonis2_fit"))
            .adonisNoAxes()
        if (by == "contrast") {
            if (permustat != "pseudo-F")
                stop("contrast comparisons require 'permustat = \"pseudo-F\"'")
            if (model != "reduced")
                stop("comparison tests require 'model = \"reduced\"'")
            if (test != "permutation")
                stop("comparison tests require 'test = \"permutation\"'")
            if (!missing(cutoff))
                stop("'cutoff' only applies to tests with 'by = \"axis\"'")
            if (!missing(scope))
                stop("'scope' only applies to tests with 'by = \"margin\"'")
            if (!missing(groups))
                stop("'groups' only applies to tests with 'permustat = \"modified-F\"'")
            cmp <- ordicomparisons(object, ..., permutations = permutations,
                                   strata = strata, parallel = parallel,
                                   .keep.perm = TRUE)
            return(.comparisonsAnova(cmp, object))
        }
    }
    ## The original call may include options for a different test.
    ## Keep it intact on the saved fit for update().
    if (inherits(object, "adonis2_fit"))
        object$call <- object$formula
    if (test == "parametric") {
        if (permustat == "modified-F")
            stop("'permustat = \"modified-F\"' requires a permutation test")
        permutations <- 0
    }
    ## permutation matrix
    N <- nobs(object)
    permutations <- getPermuteMatrix(permutations, N, strata = strata)
    seed <- attr(permutations, "seed")
    control <- attr(permutations, "control")
    ## see if this was a list of ordination objects
    dotargs <- list(...)
    if (inherits(object, "adonis2_fit") && isTRUE(dotargs$first))
        .adonisNoAxes()
    ## we do not want to give dotargs to anovaCCAlist, but we
    ## evaluate 'parallel' and 'model' here
    if (length(dotargs)) {
        isCCA <- sapply(dotargs, function(z) inherits(z, "cca"))
        if (any(isCCA)) {
            if (permustat == "modified-F")
                stop("'permustat = \"modified-F\"' cannot compare multiple models")
            dotargs <- dotargs[isCCA]
            object <- c(list(object), dotargs)
            sol <- anovaCCAlist(object,
                                permutations = permutations,
                                model = model,
                                parallel = parallel)
            attr(sol, "Random.seed") <- seed
            attr(sol, "control") <- control
            if (test == "parametric") {
                big <- which.max(sapply(object, function(z)
                    length(labels(terms(z)))))
                sol <- anovaCCAparametric(object[[big]], sol)
            }
            return(sol)
        }
    }
    ## We only have a single model: check if it is empty
    if (is.null(object$CA) || is.null(object$CCA) ||
        object$CCA$rank == 0 || object$CA$rank == 0) {
        if (permustat == "modified-F")
            stop("the modified-F test requires non-empty constrained and ",
                 "residual spaces")
        return(anovaCCAnull(object))
    }
    ## by cases
    if (!is.null(by)) {
        if (permustat == "modified-F")
            stop("'by' must be NULL with 'permustat = \"modified-F\"'")
        if (by %in% c("terms", "margin") && is.null(object$terms))
            stop("model must be fitted with formula interface")
        sol <- switch(by,
                      "terms" = anovaCCAbyterm(object,
                      permutations = permutations,
                      model = model, parallel = parallel),
                      "margin" = anovaCCAbymargin(object,
                      permutations = permutations,
                      model = model, parallel = parallel,
                      scope = scope),
                      "axis" = anovaCCAbyaxis(object,
                      permutations = permutations,
                      model = model, parallel = parallel,
                      cutoff = cutoff),
                      "onedf" = anovaCCAby1df(object,
                       permutations = permutations,
                       model = model, parallel = parallel)
                      )
        attr(sol, "Random.seed") <- seed
        attr(sol, "control") <- control
        if (test == "parametric")
            sol <- anovaCCAparametric(object, sol)
        return(sol)
    }
    ## basic overall test: pass other arguments except 'strata'
    ## because 'permutations' already is a permutationMatrix
    tst <- permutest.cca(object, permutations = permutations,
                         model = model, parallel = parallel, ...,
                         permustat = permustat, groups = groups)
    Fval <- c(tst$F.0, NA)
    Pval <- (sum(tst$F.perm >= tst$F.0 - EPS) + 1)/(tst$nperm + 1)
    Pval <- c(Pval, NA)
    table <- data.frame(tst$df, tst$chi, Fval, Pval)
    if (inherits(object, c("capscale", "dbrda")) && object$adjust == 1)
        varname <- "SumOfSqs"
    else if (inherits(object, "rda"))
        varname <- "Variance"
    else
        varname <- "ChiSquare"
    colnames(table) <- c("Df", varname, "F", "Pr(>F)")
    head <- paste0("Permutation test for ", tst$method, " under ",
                   tst$model, " model\n",
                   .ccaTestHead(object, permutations, permustat))
    mod <- paste("Model:", c(object$call))
    if (varname == "SumOfSqs")
        mod <- paste0(mod, "\nSumOfSqs is ", object$inertia)
    sol <- structure(table, heading = c(head, mod), Random.seed = seed,
                     control = control, F.perm = tst$F.perm,
                     class = c("anova.cca", "anova", "data.frame"))
    if (permustat == "modified-F") {
        attr(sol, "permustat") <- permustat
        attr(sol, "denominator") <- tst$den.0
        attr(sol, "denominator.df") <- tst$den.df
        attr(sol, "residual.df") <- tst$res.df
        attr(sol, "groups") <- tst$groups
        attr(sol, "group.size") <- tst$group.size
        attr(sol, "group.dispersion") <- tst$group.dispersion
    }
    if (test == "parametric")
        sol <- anovaCCAparametric(object, sol)
    sol
}

## A design can store the entire set of possible permutations even
## when the test uses only a sample of them.
.ccaTestHead <- function(object, permutations, permustat = "pseudo-F")
{
    statistic <- if (permustat == "modified-F")
        "Modified pseudo-F allowing heterogeneous dispersions\n"
    else if (inherits(object, "adonis2_fit"))
        "Ordinary pseudo-F statistic\n"
    else ""
    paste0(statistic, howHead(attr(permutations, "control"),
                              nperm = nrow(permutations)))
}
