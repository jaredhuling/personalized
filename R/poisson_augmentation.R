# A fixed linear correction to exp(v) - y*v. Columns of u are in treatment
# order. The correction is unchanged if the reporting reference is reversed.
poisson_pilot <- function(u, p, method) {
    if (ncol(u) > 2L) {
        # The geometric mean of the shifted arm means must be one.
        low <- u[, 1L]
        for (j in 2:ncol(u)) low <- pmin(low, u[, j])
        diff <- u - low
        lo <- numeric(nrow(u))
        hi <- rep(1, nrow(u))
        for (i in seq_len(55L)) {
            mid <- (lo + hi) / 2
            below <- rowSums(log(diff + mid)) < 0
            lo[below] <- mid[below]
            hi[!below] <- mid[!below]
        }
        return(low - (lo + hi) / 2)
    }
    # At the unrestricted pilot both residual means equal c. Let l be the
    # smaller fitted mean, d the absolute difference. The weighted geometric
    # mean of l and l+d is 1, so 0 < l <= 1. Solve on this bounded interval
    # to avoid exponentiating large scores under poor overlap.
    d <- u[, 2L] - u[, 1L]
    a <- if (method == "weighting") 0.5 else ifelse(d >= 0, 1 - p, p)
    complement <- 1 - a
    distance <- abs(d)
    lo <- numeric(nrow(u))
    hi <- rep(1, nrow(u))
    for (i in seq_len(55L)) {
        mid <- (lo + hi) / 2
        below <- a * log(mid) + complement * log(mid + distance) < 0
        lo[below] <- mid[below]
        hi[!below] <- mid[!below]
    }
    pmin(u[, 1L], u[, 2L]) - (lo + hi) / 2
}
