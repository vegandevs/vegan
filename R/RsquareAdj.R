`RsquareAdj` <-
    function(x, ...)
{
    UseMethod("RsquareAdj")
}

## default method does not return a list(x, r2) like other methods,
## but making this consistent breaks RsquareAdj.rda, CCorA, and
## simpleRDA2
`RsquareAdj.default` <-
    function(x, n, m, ...)
{
    r2 <- 1 - (1-x)*(n-1)/(n-m-1)
    if (any(na <- m >= n-1))
        r2[na] <- NA
    r2
}

## capscale includes negative eigenvalues in tot.chi but fits the model
## using only the principal coordinates with positive eigenvalues.
.r2Total <- function(x)
{
    total <- x$tot.chi
    if (!is.null(x$CA$imaginary.chi))
        total <- total - x$CA$imaginary.chi
    total
}

## Use this with rda() results
`RsquareAdj.rda` <-
    function(x, ...)
{
    total <- .r2Total(x)
    R2 <- x$CCA$tot.chi / total
    m <- x$CCA$qrank
    n <- nobs(x)
    ## Conditioning can leave no independent constraints.
    if (inherits(x, "adonis2_fit") && is.null(x$CCA)) {
        R2 <- 0 / total
        m <- 0
    }
    if (is.null(x$pCCA) || x$pCCA$rank == 0) {
        radj <- RsquareAdj(R2, n, m)
    } else {
        ## Partial model: same adjusted R2 as for component [a] in two
        ## source varpart model
        R2p <- x$pCCA$tot.chi / total
        p <- x$pCCA$QR$rank
        radj <- RsquareAdj(R2 + R2p, n, m + p) - RsquareAdj(R2p, n, p)
    }
    list(r.squared = R2, adj.r.squared = radj)
}

## cca result: RsquareAdj is calculated similarly as in
## varpart(). This is similar "semipartial" model as for rda() and
## found as a difference of R2-adj values of combined model with
## constraints + conditions and only conditions.
`RsquareAdj.cca` <-
    function (x, permutations = 1000, ...)
{
    r2 <- x$CCA$tot.chi / x$tot.chi
    if (df.residual(x) == 0 || is.null(x$CCA) || x$CCA$rank == 0) {
        radj <- numeric(0)
    } else if (is.null(x$pCCA) || x$pCCA$rank == 0) {
        p <- permutest(x, permutations, ...)
        radj <- 1 - ((1 - r2) / (1 - mean(p$num / x$tot.chi)))
    } else {
        p <- getPermuteMatrix(permutations, nobs(x))
        Y <- ordiYbar(x, "initial")
        r2tot <- (x$pCCA$tot.chi + x$CCA$tot.chi) / x$tot.chi
        r2null <- mean(sapply(seq_len(nrow(p)), function(i)
            sum(qr.fitted(x$CCA$QR, Y[p[i,],])^2)))
        r2tot <- 1 - ((1-r2tot)/(1-r2null/x$tot.chi))
        r2p <- x$pCCA$tot.chi / x$tot.chi
        r2null <- mean(sapply(seq_len(nrow(p)), function(i)
            sum(qr.fitted(x$pCCA$QR, Y[p[i,],])^2)))
        r2p <- 1 - ((1-r2p)/(1-r2null/x$tot.chi))
        radj <- r2tot - r2p
    }
    list(r.squared = r2, adj.r.squared = radj)
}

## Linear model: take the result from the summary
RsquareAdj.lm <-
  function(x, ...)
{
    ## Does not work with summary.mlm which returns a list of
    ## univariate summary.lm objects.
    if (inherits(x, "mlm"))
        stop("'mlm' models are not supported")
    summary(x)[c("r.squared", "adj.r.squared")]
}

## Generalized linear model: R2-adj only with Gaussian model
RsquareAdj.glm <-
    function(x, ...)
{
    if (family(x)$family == "gaussian")
        summary.lm(x)[c("r.squared", "adj.r.squared")]
    else
        NA
}
