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
        }
    }
    list(terms = Terms, assign = assign, xlev = xlev, ordered = ordered,
         contrasts = contrasts, constraint.terms = d$constraint.terms,
         profile.data = profiles)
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
