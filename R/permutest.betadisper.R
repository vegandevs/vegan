`permutest.betadisper` <- function(x, pairwise = FALSE, permutations = 999,
                                   parallel = getOption("mc.cores"), ...)
{
    if (!inherits(x, "betadisper"))
        stop("only for class \"betadisper\"")
    if (anyNA(x$distances))
        stop("distances to group centres must be defined")

    EPS <- sqrt(.Machine$double.eps)
    mod.aov <- anova(x)
    group <- droplevels(x$group)
    nobs <- length(group)
    pos <- x$eig > 0
    use.median <- identical(attr(x, "type"), "median")
    resids <- x$vectors - x$centroids[x$group, , drop = FALSE]

    ## Fit the group model once for the omnibus and for each pair.
    makeModel <- function(rows) {
        g <- droplevels(group[rows])
        model <- list(rows = rows, group = g, first = match(levels(g), g),
                      qr = qr(model.matrix(~ g - 1)),
                      adjust = dispersionAdjust(g, attr(x, "bias.adjust")))
        model$observed <- dispersionStatistic(x$distances[rows], model)
        model
    }

    permuted <- function(take, model) {
        from <- group[take]
        source <- from[model$first]
        if (all(from == source[model$group])) {
            ## Whole-group swaps preserve F and reverse the sign of a pair's t.
            stat <- model$observed
            if (length(stat) == 2L && source[1L] != levels(model$group)[1L])
                stat[2L] <- -stat[2L]
            return(stat)
        }
        coords <- resids[take, , drop = FALSE]
        if (use.median) {
            centres <- spatialMed(coords, model$group, pos)
            coords <- coords - centres[model$group, , drop = FALSE]
        } else {
            coords <- qr.resid(model$qr, coords)
        }
        distances <- dispersionDistances(coords, pos, model$adjust)
        dispersionStatistic(distances, model)
    }

    permutations <- getPermuteMatrix(permutations, nobs)
    nperm <- nrow(permutations)
    control <- attr(permutations, "control")
    ## shuffleSet can sample from a cached enumeration that includes the identity.
    complete <- inherits(permutations, "allPerms") ||
        (inherits(control, "how") && identical(nperm, nrow(getAllperms(control))))
    observed.index <- 0L
    if (complete && (isTRUE(attr(permutations, "observed")) ||
                     isTRUE(getObserved(control)))) {
        id <- seq_len(nobs)
        observed.index <- match(TRUE, apply(permutations, 1L, function(i) all(i == id)),
                                nomatch = 0L)
    }
    add.obs <- as.integer(observed.index == 0L)

    overall <- makeModel(seq_len(nobs))
    statistic <- c("Overall (F)" = overall$observed[1L])
    if (pairwise) {
        pairs <- combn(levels(group), 2L, simplify = FALSE)
        models <- if (length(pairs) == 1L) list(overall) else
            lapply(pairs, function(z) makeModel(which(group %in% z)))
        tnames <- vapply(pairs, paste, collapse = "-", FUN.VALUE = character(1))
        T0 <- vapply(models, function(m) m$observed[2L], numeric(1))
        names(T0) <- paste(tnames, "(t)")
        statistic <- c(statistic, T0)
        free <- betadisperFreePerm(permutations)
    }

    permFun <- function(i) {
        take <- permutations[i, ]
        stat <- permuted(take, overall)
        if (!pairwise)
            return(stat[1L])
        if (length(models) == 1L)
            return(stat)
        ts <- vapply(models, function(m) {
            idx <- betadisperPairIndex(take, m$rows, free)
            if (length(idx)) permuted(idx, m)[2L] else NA_real_
        }, numeric(1))
        c(stat, ts)
    }

    if (is.null(parallel))
        parallel <- 1
    hasClus <- inherits(parallel, "cluster")
    indices <- seq_len(nperm)
    if (hasClus || parallel > 1L) {
        if (.Platform$OS.type == "unix" && !hasClus) {
            stats <- mclapply(indices, permFun, mc.cores = parallel)
        } else {
            if (!hasClus) {
                parallel <- makeCluster(parallel)
                on.exit(stopCluster(parallel))
            }
            stats <- parLapply(parallel, indices, permFun)
        }
    } else {
        stats <- lapply(indices, permFun)
    }
    Pstats <- matrix(as.numeric(unlist(stats)), nrow = nperm, ncol = length(statistic),
                     byrow = TRUE, dimnames = list(NULL, names(statistic)))
    Fstats <- Pstats[, 1L]
    F0 <- overall$observed[1L]
    pval <- (sum(Fstats >= F0 - EPS) + add.obs) / (nperm + add.obs)
    if (is.na(F0))
        pval <- NA_real_

    pairp <- NULL
    if (pairwise) {
        Tstats <- Pstats[, -1L, drop = FALSE]
        n <- colSums(!is.na(Tstats))
        extreme <- colSums(sweep(abs(Tstats), 2L, abs(T0) - EPS, '>='), na.rm = TRUE)
        pair.p <- (extreme + add.obs) / (n + add.obs)
        pair.p[is.na(T0) | (n == 0L & !complete & nperm > 0L)] <- NA_real_
        if (length(pairs) == 1L)
            pair.p <- pval
        df <- vapply(models, function(m) length(m$rows) - 2L, integer(1))
        param.p <- 2 * pt(-abs(T0), df)
        names(param.p) <- names(pair.p) <- names(n) <- tnames
        pairp <- list(observed = param.p, permuted = pair.p, nperm = n)
    }
    tab <- cbind(mod.aov[, 1:4], c(nperm, NA), c(pval, NA))
    tab[1L, 4L] <- F0
    dimnames(tab) <- list(c("Groups", "Residuals"),
                          c("Df", "Sum Sq", "Mean Sq", "F", "N.Perm", "Pr(>F)"))
    retval <- list(tab = tab, pairwise = pairp, groups = levels(group),
                   statistic = statistic, perm = if (pairwise) Pstats else Fstats,
                   control = control)
    if (observed.index > 0L)
        retval$observed.index <- observed.index
    class(retval) <- "permutest.betadisper"
    retval
}

## The one-way F and, for two groups, its signed square root (pooled t).
dispersionStatistic <- function(distances, model)
{
    fitted <- qr.fitted(model$qr, distances)
    mss <- sum((fitted - mean(fitted))^2)
    rss <- sum(qr.resid(model$qr, distances)^2)
    p <- model$qr$rank
    rdf <- length(distances) - p
    ## Allow for accumulated roundoff in centring and the QR projection.
    tol <- (8 * length(distances) * .Machine$double.eps)^2 * sum(distances^2)
    if (rdf == 0L)
        F <- NA_real_
    else if (mss + rss <= tol)
        F <- 0
    else if (rss <= tol)
        F <- Inf
    else
        F <- (mss / (p - 1L)) / (rss / rdf)
    if (p == 2L)
        return(c(F, sign(fitted[model$first[1L]] - fitted[model$first[2L]]) * sqrt(F)))
    F
}
