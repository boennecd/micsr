#' Gauss-Hermite quadrature
#'
#' Approximate the integral of a function times \eqn{\exp(-x^2)} over the real line.
#' [quadLik::hermite_rule()] uses the standard normal density instead.
#'
#' @param N A nonnegative integer that specifies the number of nodes.
#' @return A list with `nodes` in descending order and the corresponding
#'   `weights`. For positive orders the weights sum to \eqn{\sqrt{\pi}}.
#' @examples
#' rule <- gauss_hermite(N = 3)
#' sum(rule$weights * rule$nodes^2) # sqrt(pi) / 2
#' @export
gauss_hermite <- function(N) {
    if (identical(x = N, y = 0) || identical(x = N, y = 0L))
        return(list(nodes = numeric(), weights = numeric()))
    rule <- quadLik::hermite_rule(order = N)
    list(nodes = rev(x = rule$x) / sqrt(x = 2),
         weights = rev(x = rule$w) * sqrt(x = pi))
}

count_rule <- function(R, genz.level, adaptive, estimate_scale) {
    valid <- function(x) {
        is.numeric(x = x) && length(x = x) == 1L && is.finite(x = x) &&
            x >= 1 && x <= .Machine$integer.max && x == floor(x = x)
    }
    if (!is.logical(x = adaptive) || length(x = adaptive) != 1L || is.na(x = adaptive))
        stop("'adaptive' must be TRUE or FALSE")
    if (is.null(x = genz.level)) {
        if (!valid(x = R)) stop("'R' must be a positive integer")
        rule <- list(order = R, level = 0L)
    } else {
        if (!valid(x = genz.level) || genz.level > 16)
            stop("'genz.level' must be an integer from 1 to 16")
        rule <- list(order = 0L, level = genz.level)
    }
    if (estimate_scale && !adaptive && (rule$order == 1 || rule$level == 1))
        warning("With one fixed node, the likelihood cannot identify sigma.")
    rule
}
