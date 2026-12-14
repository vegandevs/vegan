## Ordimedian finds the spatial medians for groups. Spatial medians
## minimize the weighted sum of Euclidean distances to the observations.
`ordimedian` <-
    function(ord, groups, w, display = "sites", label = FALSE, ...)
{
    if (missing(w) || is.null(w))
        w <- rep_len(1, length(groups))
    ## Sum of distances from the statistic
    medfun <-
        function(x, ord, w) sum(w * sqrt(rowSums(sweep(ord, 2, x)^2)),
                              na.rm = TRUE)
    ## Minimum-norm subgradient of the sum of distances
    dmedfun <- function(x, ord, w) {
        up <- -sweep(ord, 2, x)
        dn <- sqrt(rowSums(up^2))
        at.x <- !is.na(dn) & dn == 0
        dn[at.x] <- 1
        g <- colSums(w * (up / dn), na.rm = TRUE)
        if (any(at.x)) {
            ## Coincident points can offset a gradient of up to their
            ## combined weight. If they do, x is already a median.
            norm <- sqrt(sum(g^2))
            weight <- sum(w[at.x], na.rm = TRUE)
            if (norm <= weight)
                return(0 * g)
            g <- (1 - weight / norm) * g
        }
        g
    }
    pts <- scores(ord, display = display, ...)
    inds <- names(table(groups))
    medians <- matrix(NA, nrow = length(inds), ncol = ncol(pts))
    dimnames(medians) <- list(inds, colnames(pts))
    for (i in inds) {
        X <- pts[groups == i, , drop = FALSE]
        wgr <- w[groups == i]
        if (NROW(X) > 0) {
            start <- apply(X, 2, median, na.rm = TRUE)
            X <- sweep(X, 2, start)
            ## Use a single scale for all axes to preserve Euclidean geometry.
            span <- max(0, abs(X), na.rm = TRUE)
            medians[i, ] <- start
            if (span > 0) {
                fit <- optim(numeric(ncol(X)), fn = medfun, gr = dmedfun,
                             w = wgr, ord = X / span, method = "BFGS",
                             control = list(reltol = .Machine$double.eps))
                medians[i, ] <- start + span * fit$par
            }
        }
        if(label)
            ordiArgAbsorber(medians[i,1], medians[i,2], label = i,
                            FUN = text, ...)
    }
    invisible(medians)
}
