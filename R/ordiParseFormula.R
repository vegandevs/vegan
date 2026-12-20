`ordiParseFormula` <-
function (formula, data, xlev = NULL, na.action = na.fail,
          subset = NULL, X)
{
    if (missing(data))
        data <- environment(formula)
    Terms <- terms(formula, "Condition", data = data)
    flapart <- fla <- formula <- formula(Terms, width.cutoff = 500)
    ## distance-based methods (capscale, dbrda) evaluate specdata (LHS
    ## in formula) within their code, and the handling in
    ## ordiParseFormula is redundant and can be expensive
    if (missing(X)) {
        specdata <- formula[[2]]
        X <- eval(specdata, environment(formula), enclos=globalenv())
    }
    X <- as.matrix(X, rownames.force = TRUE)
    indPartial <- attr(Terms, "specials")$Condition
    zmf <- ymf <- Y <- Z <- NULL
    formula[[2]] <- NULL
    if (!is.null(indPartial)) {
        partterm <- attr(Terms, "variables")[1 + indPartial]
        ## paste() needed to combine >500 character deparsed Conditions
        Pterm <- sapply(partterm, function(x)
            paste(deparse(x[[2]], width.cutoff=500, backtick = TRUE), collapse=" "))
        Pterm <- paste(Pterm, collapse = "+")
        P.formula <- as.formula(paste("~", Pterm), env = environment(formula))
        zlev <- xlev[names(xlev) %in% Pterm]
        zmf <- if (inherits(data, "environment"))
            eval(substitute(
            model.frame(P.formula, na.action = na.pass, xlev = zlev)),
                 envir = data, enclos = .GlobalEnv)
        else
            model.frame(P.formula, data, na.action = na.pass, xlev = zlev)
        partterm <- sapply(partterm, function(x)
            paste(deparse(x, width.cutoff=500, backtick = TRUE), collapse = " "))
        formula <- update(formula, paste("~.-", paste(partterm,
            collapse = "-")))
        flapart <- update(formula, paste(" ~ . +", Pterm))
    }
    if (formula[[2]] == "1" || formula[[2]] == "0")
        Y <- NULL
    else {
        if (exists("Pterm"))
            xlev <- xlev[!(names(xlev) %in% Pterm)]

        ymf <- if (inherits(data, "environment"))
            eval(substitute(
                model.frame(formula, na.action = na.pass, xlev = xlev)),
                 envir=data, enclos=.GlobalEnv)
        else
            ordiConstraintFrame(formula, data, xlev)
    }
    constraint.terms <- attr(ymf, "terms")
    ## Combine the condition and constraint model frames
    if (!is.null(zmf)) {
        ncond <- NCOL(zmf)
        if (!is.null(ymf))
            mf <- cbind(zmf, ymf)
        else
            mf <- zmf
    } else {
        ncond <- 0
        mf <- ymf
    }
    ## Select a subset of data and species
    if (!is.null(subset)) {
        subset <- eval(subset,
                       if (inherits(data, "data.frame")) cbind(data, X)
                       else as.data.frame(X),
                       parent.frame(2))
        X <- X[subset, , drop = FALSE]
        if (NROW(mf) > 0)
            mf <- mf[subset, , drop = FALSE]
    }
    ## Get na.action attribute, remove NA and drop unused levels
    if (NROW(mf) > 0) {
        ## We need to re-construct model.frame and its formula, and
        ## for this names with functions must be back-quoted
        ## (`poly(A1, 2)`, e.g.) with the current scoping to find the
        ## variable (A1) later. This happened with formula(mf) in R <
        ## 3.6.0, but now we must be explicit.
        mf <- model.frame(as.formula(paste("~",
              paste(sapply(names(mf), "as.name"), collapse="+"))),
              mf, xlev = xlev,
              na.action = na.action, drop.unused.levels = TRUE)
        nas <- attr(mf, "na.action")
        ## Check if there are one-level factors after subset and na.action
        for (i in 1:ncol(mf))
            if (is.factor(mf[[i]]) && nlevels(mf[[i]]) <= 1)
                levels(mf[[i]]) <- c(levels(mf[[i]]), ".ThisVarHasOnly1Level")
    } else {
        nas <- NULL
    }
    ## Check and remove NA in dependent data
    if (!is.null(nas)) {
        excluded <- X[nas, , drop = FALSE]
        X <- X[-nas,, drop=FALSE]
    } else {
        excluded <-  NULL
    }
    if (ncond > 0) {
        Z <- model.matrix(P.formula, mf)
        if (any(colnames(Z) == "(Intercept)"))
            Z <- Z[, -which(colnames(Z) == "(Intercept)"), drop = FALSE]
    }
    if (NROW(mf) > 0) {
        Y <- model.matrix(formula, mf)
        ## save assign attribute
        assign <- attr(Y, "assign")
        contrasts <- attr(Y, "contrasts")
        assign <- assign[assign > 0]
        if (any(colnames(Y) == "(Intercept)"))
            Y <- Y[, -which(colnames(Y) == "(Intercept)"), drop = FALSE]
        if (NCOL(Y) == 0)
            Y <- NULL
        else {
            attr(Y, "assign") <- assign
            attr(Y, "contrasts") <- contrasts
        }
    }
    X <- as.matrix(X) # if X was dist
    rownames(X) <- rownames(X, do.NULL = FALSE, prefix = "") # if X was matrix
    colnames(X) <- colnames(X, do.NULL = FALSE, prefix = "spe")
    list(X = X, Y = Y, Z = Z, terms = terms(fla, width.cutoff = 500),
         terms.expand = terms(flapart, width.cutoff = 500), modelframe = mf,
         constraint.terms = constraint.terms,
         subset = subset, na.action = nas, excluded = excluded)
}

## model.frame() normally asks makepredictcall() for prediction settings
## only after evaluating each complete term. In as.numeric(scale(x)), for
## example, the centre and scale have already been discarded by then.
## Record them as the inner call returns, before subsetting or NA removal.
ordiConstraintFrame <- function(formula, data, xlev)
{
    Terms <- terms(formula, data = data)
    pred <- attr(Terms, "variables")
    if (!any(all.names(pred) %in% .ordiTransforms))
        return(model.frame(Terms, data, na.action = na.pass, xlev = xlev))

    ## Keep separate calls for fitting and prediction. A path identifies
    ## an expression in both calls. Only the fitting call contains closures.
    env <- environment(Terms)
    recorded <- logical(length(pred))
    wrap <- function(expr, path) {
        if (missing(expr))
            return(quote(expr = ))
        if (!is.call(expr))
            return(expr)
        transform <- ordiTransform(expr, data, env)
        if (!is.null(transform$active))
            expr[[1L]] <- transform$active
        name <- transform$name
        ## A user function may quote its arguments or never evaluate them.
        if (is.null(name))
            return(expr)
        for (i in seq_along(expr)[-1L])
            expr[i] <- list(wrap(expr[[i]], c(path, i)))
        if (name == "wrapper")
            return(expr)
        if (length(path) == 1L)
            recorded[path] <<- TRUE

        if (name == "poly") {
            ## Ask for the coefficients once, then return the plain matrix
            ## if requested. poly ignores 'simple' for multivariate and
            ## matrix inputs, so avoid forcing it in those cases.
            expr[[1L]] <- function(x, ..., degree = 1, coefs = NULL,
                                   raw = FALSE, simple = FALSE) {
                value <- stats::poly(x, ..., degree = degree, coefs = coefs,
                                     raw = raw)
                multi <- ...length() > 1L ||
                    (...length() == 1L && length(..1) != 1L)
                plain <- !multi && !is.matrix(x) && simple
                pred[[path]] <<- ordiPolyCall(pred[[path]], value, multi, plain)
                if (plain) {
                    attr(value, "degree") <- NULL
                    attr(value, "coefs") <- NULL
                    attr(value, "class") <- NULL
                }
                value
            }
            return(expr)
        }
        if (name %in% c("scale", "scale.default")) {
            ## A previously scaled input can retain its attributes even
            ## when the current call disables centring or scaling. Keep
            ## the flags as they are evaluated, including named settings.
            centring <- scaling <- TRUE
            expr <- match.call(base::scale, expr)
            if (!is.null(expr$center))
                expr$center <- as.call(list(function(x) centring <<- x, expr$center))
            if (!is.null(expr$scale))
                expr$scale <- as.call(list(function(x) scaling <<- x, expr$scale))
        }
        capture <- function(value) {
            ## Inner calls must have recorded their settings before we
            ## read the enclosing expression from pred.
            force(value)
            call <- pred[[path]]
            if (name %in% c("scale", "scale.default")) {
                call <- match.call(base::scale, call)
                call$center <- if (isFALSE(centring)) FALSE else
                    attr(value, "scaled:center")
                call$scale <- if (isFALSE(scaling)) FALSE else
                    attr(value, "scaled:scale")
                ## Retain the scale of the observations for rounding at
                ## the fitted mean, even if the mean itself is near zero.
                if (isTRUE(centring) && length(call$center) == 1L) {
                    spread <- if (isTRUE(scaling)) call$scale else
                        mean(abs(value), na.rm = TRUE)
                    if (is.numeric(scaling))
                        spread <- spread * abs(scaling)
                    attr(call, "spread") <- spread
                }
            } else if (name == "polym") {
                ## With one input polym() returns poly's coefficients,
                ## but expects a list of coefficient sets for prediction.
                coefs <- attr(value, "coefs")
                if (all(c("alpha", "norm2") %in% names(coefs)))
                    coefs <- list(coefs)
                if (length(degree <- attr(value, "degree"))) {
                    call$degree <- max(degree)
                    call$raw <- is.null(coefs)
                    call$coefs <- coefs
                }
            } else {
                ## The spline prediction methods expect x first.
                call <- match.call(function(x, ...) NULL, call)
                call <- stats::makepredictcall(value, call)
            }
            pred[[path]] <<- call
            value
        }
        as.call(list(capture, expr))
    }
    calls <- pred
    for (i in seq_along(pred)[-1L])
        calls[[i]] <- wrap(pred[[i]], i)
    attr(Terms, "predvars") <- calls
    mf <- model.frame(Terms, data, na.action = na.pass, xlev = xlev)
    ## Supplying predvars disables model.frame's own makepredictcall()
    ## loop. Run it for the remaining terms, including user methods.
    for (i in seq_along(mf)) {
        j <- i + 1L
        if (!recorded[j])
            pred[[j]] <- stats::makepredictcall(mf[[i]], pred[[j]])
    }
    attr(attr(mf, "terms"), "predvars") <- pred
    mf
}

.ordiTransforms <- c("scale", "scale.default", "poly", "polym", "bs", "ns")

ordiTransform <- function(expr, data, env)
{
    head <- expr[[1L]]
    name <- if (is.symbol(head)) as.character(head)
            else if (is.call(head) && is.symbol(head[[1L]]) &&
                     as.character(head[[1L]]) %in% c("::", ":::") &&
                     as.character(head[[2L]]) %in% c("base", "stats", "splines"))
                as.character(head[[3L]]) else ""
    wrappers <- c("I", "[", "(", "+", "-", "*", "/", "^", "as.numeric",
                  "as.double", "as.vector", "drop", "identity", "c", "cbind")
    if (!name %in% c(wrappers, .ordiTransforms))
        return(NULL)
    ## An active binding runs user code on each lookup. Reuse its result
    ## in the temporary call. Leave ordinary calls intact, including the
    ## names seen by user functions that inspect their calls.
    dynamic <- FALSE
    if (is.symbol(head)) {
        pos <- eval(quote(base::environment()), envir = data, enclos = env)
        repeat {
            if (exists(name, envir = pos, inherits = FALSE)) {
                dynamic <- dynamic || bindingIsActive(name, pos)
                fun <- get0(name, envir = pos, mode = "function", inherits = FALSE)
                if (!is.null(fun))
                    break
            }
            pos <- parent.env(pos)
            if (identical(pos, emptyenv()))
                return(NULL)
        }
    } else
        fun <- eval(head, envir = data, enclos = env)
    active <- if (dynamic) fun
    if (name %in% wrappers && identical(fun, get(name, baseenv())))
        return(list(name = "wrapper", active = active))
    if ((name %in% c("scale", "scale.default") &&
         identical(fun, get(name, baseenv()))) ||
        (name == "poly" && identical(fun, stats::poly)) ||
        (name == "polym" && identical(fun, stats::polym)) ||
        (name %in% c("ns", "bs") &&
         identical(environmentName(environment(fun)), "splines")))
        return(list(name = name, active = active))
    list(name = NULL, active = active)
}

ordiPolyCall <- function(expr, value, multi, plain)
{
    args <- match.call(stats::poly, expr, expand.dots = FALSE)
    degree <- attr(value, "degree")
    coefs <- attr(value, "coefs")
    if (!length(degree))
        return(expr)
    if (multi) {
        ## poly(x, z) interprets z as the degree on a one-row grid.
        ## Call polym directly to keep both predictors.
        expr <- as.call(c(list(quote(stats::polym), args$x), as.list(args$...)))
    } else {
        x <- args$x
        ## A single column, e.g. scale(x), also has a univariate basis.
        ## Use poly's vector prediction path for its coefficients.
        if (max(degree) == ncol(value))
            x <- as.call(list(quote(base::as.numeric), x))
        expr <- as.call(list(quote(stats::poly), x, simple = plain))
    }
    expr$degree <- max(degree)
    expr$coefs <- coefs
    expr$raw <- is.null(coefs)
    expr
}
