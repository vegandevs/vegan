`adonis2` <-
    function(formula, data, permutations = 999, method = "bray",
             sqrt.dist = FALSE, add = FALSE, by = NULL,
             parallel = getOption("mc.cores"), na.action = na.fail,
             strata = NULL, ..., permustat = c("pseudo-F", "modified-F"),
             groups = NULL, return = c("anova", "model"))
{
    return <- match.arg(return)
    if (return == "model") {
        unused <- intersect(names(match.call()),
                            c("permutations", "by", "parallel", "strata",
                              "permustat", "groups"))
        if (length(unused))
            warning("with 'return = \"model\"', adonis2() does not use ",
                    paste(sQuote(unused), collapse = ", "),
                    ". Supply these arguments when testing the model.",
                    call. = FALSE)
    } else {
        permustat <- match.arg(permustat)
        if (!is.null(by))
            by <- match.arg(by, c("terms", "margin", "onedf"))
    }
    ## handle missing data
    if (missing(data))
        data <- parent.frame()
    else
        data <- eval(match.call()$data, parent.frame(),
                     enclos = environment(formula))
    formula <- formula(terms(formula, data = data))
    ## evaluate lhs
    lhs <- eval(formula[[2]], envir = parent.frame(),
                enclos = environment(formula))
    ## Take care that input lhs are dissimilarities
    if ((is.matrix(lhs) || is.data.frame(lhs)) &&
        isSymmetric(unname(as.matrix(lhs))))
        lhs <- as.dist(lhs)
    if (!inherits(lhs, "dist"))
        lhs <- vegdist(as.matrix(lhs), method=method, ...)
    inertia <- attr(lhs, "method")
    nobs.response <- attr(lhs, "Size")
    ## evaluate terms like in dbrda
    d <- ordiParseFormula(formula = formula,
                          data = data,
                          na.action = na.action,
                          subset = NULL,
                          X = lhs) # do not re-evaluate lhs
    if (is.null(d$Y))
        stop("needs explanatory variables on the right-hand-side")
    lhs <- d$X
    if (return == "anova" && permustat == "modified-F") {
        ## Like formula variables, groups may exist only in data.
        group.expr <- substitute(groups)
        if (missing(groups) || identical(group.expr, quote(NULL))) {
            mf <- d$modelframe
            if (ncol(mf) != 1L ||
                !(is.factor(mf[[1L]]) || is.character(mf[[1L]])))
                stop("'groups' must be supplied for a factorial modified-F model")
            groups <- mf[[1L]]
        } else {
            groups <- eval(group.expr, envir = data,
                           enclos = environment(formula))
            ## Explicit groups are normally evaluated before model-frame NA
            ## handling. Accept an already aligned vector as well.
            if (!is.null(d$na.action) && length(groups) == nobs.response)
                groups <- groups[-d$na.action]
        }
    }
    ## handle missing data
    if (!is.null(d$na.action))
        ## ordiParseFormula() already removed rows: remove matching columns
        lhs <- lhs[, -d$na.action, drop = FALSE]
    ## adjust distances if requested
    if (sqrt.dist)
        lhs <- sqrt(lhs)
    if (is.logical(add) && add)
        add <- "lingoes"
    ac <- 0
    if (is.character(add)) {
        add <- match.arg(add, c("lingoes", "cailliez"))
        if (add == "lingoes") {
            ac <- addLingoes(as.matrix(lhs))
            lhs <- sqrt(lhs^2 + 2 * ac)
        }
        else if (add == "cailliez") {
            ac <- addCailliez(as.matrix(lhs))
            lhs <- lhs + ac
        }
        ## even adjusted distances have zero-diagonal
        if (is.matrix(lhs))
            diag(lhs) <- 0
    }
    sol <- adonis0(lhs, d$Y, d$Z)
    sol$call <- match.call()
    sol$terms <- d$terms
    sol$terminfo <- ordiTerminfo(d, if (return == "model") data)
    if (!is.null(d$na.action))
        sol$na.action <- d$na.action
    if (sol$CA$rank < 0L)
        stop("the centered model matrix leaves negative residual degrees of freedom",
             call. = FALSE)
    if (return == "model") {
        sol$formula <- sol$call$formula <- formula(d$terms, width.cutoff = 500)
        sol$method <- "adonis2"
        sol$sqrt.dist <- sqrt.dist
        sol$inertia <- inertstring(inertia, sqrt.dist, sol$adjust, ac, add)
        class(sol) <- c("adonis2_fit", "dbrda", "rda", "cca")
        return(sol)
    }
    ## Handle untestable models before generating permutations.
    if (sol$CA$rank == 0L || is.null(sol$CCA)) {
        permutations <- 0
    }

    perm <- getPermuteMatrix(permutations, NROW(lhs), strata = strata)
    out <- anova(sol, permutations = perm, by = by,
                 parallel = parallel, permustat = permustat, groups = groups)
    ## attributes will be lost when adding a new column
    att <- attributes(out)
    ## add traditional adonis output on R2
    out <- rbind(out, "Total" = c(nobs(sol)-1, sol$tot.chi, NA, NA))
    out <- cbind(out[,1:2], "R2" = out[,2]/sol$tot.chi, out[,3:4])
    ## Fix output header to show the adonis2() call instead of adonis0()
    att$heading[2] <- deparse(match.call(), width.cutoff = 500L)
    att$names <- names(out)
    att$row.names <- rownames(out)
    attributes(out) <- att
    out
}

`print.adonis2_fit` <-
    function(x, ...)
{
    cat("\nRetained adonis2 model\n\n")
    writeLines(strwrap(pasteCall(x$formula, prefix = "Model:"),
                       width = getOption("width")))
    cat("Inertia:", x$inertia, "\n")
    invisible(x)
}

update.adonis2_fit <- function(object, formula., ..., evaluate = TRUE)
{
    ## For formula-only updates the response and data can be local to
    ## the original fit. Evaluate new arguments in the caller as usual.
    if (!evaluate || ...length())
        return(NextMethod())
    eval(NextMethod(evaluate = FALSE), environment(formula(object)))
}

## adonis0 computes projections but does not calculate ordination axes.
.adonisNoAxes <- function()
    stop("retained adonis2 models have no ordination scores or eigenvalues. ",
         "Use dbrda() for analyses that require ordination axes.", call. = FALSE)

scores.adonis2_fit <- eigenvals.adonis2_fit <- screeplot.adonis2_fit <-
    function(x, ...) .adonisNoAxes()

coef.adonis2_fit <- calibrate.adonis2_fit <- goodness.adonis2_fit <-
    stressplot.adonis2_fit <- function(object, ...) .adonisNoAxes()

`sppscores<-.adonis2_fit` <- function(object, value) .adonisNoAxes()

predict.adonis2_fit <-
    function(object, newdata, type = c("response", "lc", "wa", "working"),
             rank = "full", model = c("CCA", "CA"), ...)
{
    type <- match.arg(type)
    if (!missing(newdata) || rank != "full" || type %in% c("lc", "wa"))
        .adonisNoAxes()
    fitted(object, model = match.arg(model), type = type)
}

## adonis0 does the same as ordConstrained, except ordination
`adonis0` <-
    function(lhs, X, Z)
{
    ## G is -dmat/2 centred
    G <- initDBRDA(lhs)
    ## output object
    sol <- list(Ybar = G,
                tot.chi = sum(diag(G)),
                adjust = 1,
                method = "adonis")
    ## partial with Condition
    if (!is.null(Z) && ncol(Z)) {
        Z <- scale(Z, scale = FALSE)
        QZ <- qr(Z)
        pCCA <- list(rank = QZ$rank,
                     tot.chi = sum(diag(qr.fitted(QZ, G))),
                     QR = QZ)
        G <- qr.resid(QZ, G)
        G <- qr.resid(QZ, t(G))
    } else {
        pCCA <- NULL
    }
    ## always have constraints X if we got here
    if (!is.null(Z))
        X <- cbind(Z, X)
    X <- scale(X, scale = FALSE)
    qrhs <- qr(X)
    if (qrhs$rank < ncol(X)) {
        alias <- colnames(X)[qrhs$pivot[seq_len(ncol(X)) > qrhs$rank]]
        msg <- paste("Some constraints or conditions were aliased because they were redundant.",
                     "This can happen if terms are constant or linearly dependent (collinear).",
                     paste(sQuote(alias), collapse = ", "))
        message(strwrap(msg, prefix = "\n", initial = "\n",
                        width = 0.95 * getOption("width")))
    }
    Gfit <- qr.fitted(qrhs, G)
    Gfit <- qr.fitted(qrhs, t(Gfit))
    Gres <- qr.resid(qrhs, G)
    Gres <- qr.resid(qrhs, t(Gres))
    ## collect data for the fit
    rank <- qrhs$rank
    if (!is.null(Z))
        rank <- rank - QZ$rank
    if(rank > 0)
        CCA <- list(rank = rank,
                    qrank = rank,
                    tot.chi = sum(diag(Gfit)),
                    QR = qrhs)
    else
        CCA <- NULL # empty model
    ## collect data for the residuals
    CA <- list(rank = nrow(lhs) - max(qrhs$rank, 0) - 1,
               tot.chi = sum(diag(Gres)))
    ## all together
    if (!is.null(pCCA))
        sol$pCCA <- pCCA
    sol$CCA <- CCA
    sol$CA <- CA
    class(sol) <- c("adonis2", "dbrda", "rda", "cca")
    sol
}
