## Free permutations can be restricted to a pair by deleting the other
## observations from their cycles. This remains uniform within fixed blocks
## or plots. Other designs must retain the actual permitted exchanges.
betadisperFreePerm <- function(permutations)
{
    if (!inherits(permutations, "permutationMatrix") &&
        !inherits(permutations, "allPerms"))
        return(FALSE)
    control <- attr(permutations, "control")
    if (!inherits(control, "how"))
        return(FALSE)
    cached <- getAllperms(control)
    if (!is.null(cached)) {
        ## A user-supplied matrix may impose further restrictions.
        if (!inherits(cached, "allPerms"))
            return(FALSE)
        control <- attr(cached, "control")
    }
    inherits(control, "how") &&
        identical(getType(control, which = "within"), "free") &&
        identical(getType(control, which = "plots"), "none") &&
        !getConstant(control)
}

betadisperPairIndex <- function(take, keep, free)
{
    inside <- logical(length(take))
    inside[keep] <- TRUE
    pair <- take[keep]
    outside <- !inside[pair]
    if (!any(outside))
        return(pair)
    if (!free)
        return(integer())
    ## Follow each cycle until it returns to an observation in the pair.
    for (i in seq_len(length(take) - length(keep))) {
        pair[outside] <- take[pair[outside]]
        outside <- !inside[pair]
        if (!any(outside))
            return(pair)
    }
    stop("invalid permutation of observations")
}
