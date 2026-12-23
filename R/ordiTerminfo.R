`ordiTerminfo` <-
    function(d, data)
{
    Terms <- delete.response(d$terms.expand)
    if (length(attr(Terms, "term.labels")) == 0)
        mf <- data.frame(NULL)
    else
        mf <- d$modelframe
    xlev <- .getXlevels(Terms, mf)
    ordered <- sapply(mf, is.ordered)
    assign <- attr(d$Y, "assign")
    contrasts <- attr(d$Y, "contrasts")
    ## Comparisons need the original predictors, including the inputs to
    ## transformations. The data name in the call may refer to a different
    ## object outside the function that fitted the model.
    profiles <- NULL
    if (length(assign) && is.list(data)) {
        active <- rowSums(attr(Terms, "factors")) > 0
        vars <- all.vars(attr(Terms, "variables")[c(TRUE, active)])
        cols <- intersect(vars, names(data))
        if (length(contrasts) ||
            any(vapply(cols, function(x) is.factor(data[[x]]), logical(1)))) {
            profiles <- if (length(cols))
                .ordiDataRows(data, cols, d$subset, d$na.action)
            else mf[character()]
            ## A bare predictor supplied outside 'data' has already been
            ## evaluated and subset in the model frame.
            bare <- intersect(setdiff(vars, cols), names(mf))
            if (is.null(profiles) || nrow(profiles) != nrow(mf))
                profiles <- NULL
            else if (length(bare)) {
                profiles[bare] <- mf[bare]
                attr(profiles, "external") <- bare
            }
            if (!is.null(profiles) && length(xlev) && !is.null(d$constraint.terms))
                d$constraint.terms <- .ordiFactorTerms(d$constraint.terms,
                                                        mf, profiles, xlev)
        }
    }
    list(terms = Terms, assign = assign, xlev = xlev, ordered = ordered,
         contrasts = contrasts, constraint.terms = d$constraint.terms,
         profile.data = profiles)
}

## A factor in the model frame can be named by a call such as relevel(g, "B").
## Match it to its input while both are available. Comparing sets of levels
## would miss a recoding which swaps two labels.
.ordiFactorTerms <- function(Terms, mf, data, xlev)
{
    vars <- attr(Terms, "variables")
    keys <- names(attr(Terms, "dataClasses"))
    pred <- attr(Terms, "predvars")
    out <- list()
    ## Variables in subtracted terms can still occur in the model frame.
    factors <- keys %in% names(xlev) & rowSums(attr(Terms, "factors")) > 0
    for (i in which(factors)) {
        term <- keys[i]
        expr <- vars[[i + 1L]]
        if (!is.call(expr))
            next
        input <- intersect(all.vars(expr), names(data))
        for (v in input) {
            x <- data[[v]]
            same <- length(input) == 1L && is.atomic(x) && is.null(dim(x)) &&
                (is.factor(x) || !is.object(x)) &&
                identical(as.character(x), as.character(mf[[term]]))
            if (same) {
                ## model.frame applies xlev to this column. Rebuilding the
                ## original call could require a level absent from newdata.
                pred[[i + 1L]] <- as.call(list(quote(base::factor), as.name(v),
                                               ordered = is.ordered(mf[[term]])))
            }
            ## Different terms for one column must agree on level order.
            other <- out[[v]]
            if (is.null(other) && v %in% keys[factors])
                other <- v
            if (!is.null(other))
                same <- same && !is.na(other) &&
                    identical(xlev[[other]], xlev[[term]]) &&
                    is.ordered(mf[[other]]) == is.ordered(mf[[term]])
            out[[v]] <- if (same) term else NA_character_
        }
    }
    if (length(out)) {
        attr(Terms, "factor.terms") <- out
        attr(Terms, "predvars") <- pred
    }
    Terms
}

.ordiDataRows <- function(data, vars, subset, na.action)
{
    if (is.data.frame(data))
        data <- as.data.frame(data)[vars]
    else {
        ## A named list can include settings of different lengths.
        ## Do not recycle them or expand matrix predictors into columns.
        data <- data[vars]
        n <- unique(vapply(data, NROW, integer(1)))
        if (length(n) != 1L)
            return(NULL)
        data <- structure(data, class = "data.frame", row.names = seq_len(n))
    }
    if (!is.null(subset))
        data <- data[subset, , drop = FALSE]
    if (!is.null(na.action))
        data <- data[-as.integer(na.action), , drop = FALSE]
    data
}
