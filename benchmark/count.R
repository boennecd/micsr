# Run in a fresh R process for each installation.
# Rscript benchmark/count.R /path/to/installed/library result.rds
# For main at 5748638, rename src/ptnorm.f to src/ptnorm_f.f before installation.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) == 2L)
library(package = "micsr", lib.loc = args[1])
print(x = find.package(package = "micsr"))
print(x = sessionInfo())

# Use the lognormal Poisson test, the switching example and a selection model.
switching <- trips + car ~ workschl + size + dist + smsa + fulltime +
    distnod + realinc + weekend + car | . - car - weekend + adults
models <- list(
    lognormal = function(...) poisreg(
        formula = trips ~ workschl + size + dist, data = trips,
        mixing = "lognorm", ...),
    twostep = function(...) escount(
        formula = switching, data = trips, method = "twostep", ...),
    switching = function(...) escount(
        formula = switching, data = trips, method = "ml", ...),
    selection = function(...) escount(
        formula = trips + car ~ workschl + size + dist | size + dist + adults,
        data = trips, model = "ss", method = "ml", ...)
)
rules <- list(fixed = list())
if ("adaptive" %in% names(x = formals(fun = escount))) {
    rules$adaptive <- list(adaptive = TRUE)
    rules$fixed_gk <- list(genz.level = 16L)
    rules$adaptive_gk <- list(adaptive = TRUE, genz.level = 16L)
}

run <- function(model, rule) {
    fit <- function() do.call(what = model, args = rule)
    fit()
    elapsed <- numeric(length = 3)
    for (i in seq_along(along.with = elapsed)) {
        elapsed[i] <- system.time(expr = result <- fit())[["elapsed"]]
    }
    list(ms = 1000 * median(x = elapsed), logLik = result$logLik["model"],
         coefficients = c(result$coefficients, result$sigma, result$rho),
         gradient = result$gradient, hessian = result$hessian)
}
results <- lapply(X = rules, FUN = function(rule) {
    lapply(X = models, FUN = run, rule = rule)
})
print(x = sapply(X = results, FUN = function(x) {
    vapply(X = x, FUN = function(fit) fit$ms, FUN.VALUE = numeric(length = 1))
}))
saveRDS(object = results, file = args[2])
