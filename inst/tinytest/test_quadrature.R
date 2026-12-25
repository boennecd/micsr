# The public helper uses exp(-x^2) and returns the largest node first.
rule <- gauss_hermite(N = 3)
expect_equal(current = rule$nodes, target = sqrt(x = 1.5) * c(1, 0, -1))
expect_equal(current = rule$weights, target = sqrt(x = pi) * c(1, 4, 1) / 6)
expect_equal(current = gauss_hermite(N = 0), target = list(nodes = numeric(), weights = numeric()))

# At order two the standard normal rule has mass 1/2 at -1 and 1.
dat <- data.frame(y = c(0, 1, 4, 2, 8), x = -2:2, w = 1:5)
par <- c(0.3, -0.2, 0.6)
reference <- function(b) {
    eta <- b[1] + b[2] * dat$x
    log(x = (dpois(x = dat$y, lambda = exp(x = eta - b[3])) +
             dpois(x = dat$y, lambda = exp(x = eta + b[3]))) / 2)
}
fit <- poisreg(formula = y ~ x, data = dat, weights = w, mixing = "lognorm",
               start = par, maxit = 0, R = 2)
expect_equal(current = unname(obj = fit$value[, "model"]), target = reference(b = par))
expect_equal(current = unname(obj = fit$gradient),
             target = numDeriv::jacobian(func = reference, x = par), tolerance = 1e-7)
expect_equal(current = unname(obj = fit$hessian),
             target = numDeriv::hessian(func = function(b) sum(dat$w * reference(b = b)),
                                       x = par), tolerance = 1e-6)

# Compare adaptive rules with direct integration. At this scale a fixed
# level-16 rule misses the last log probability by about 8e-5.
exact <- vapply(X = seq_along(along.with = dat$y), FUN = function(i) {
    integrand <- function(z) {
        eta <- par[1] + par[2] * dat$x[i] + par[3] * z
        dnorm(x = z) * dpois(x = dat$y[i], lambda = exp(x = eta))
    }
    log(x = integrate(f = integrand, lower = -Inf, upper = Inf, rel.tol = 1e-11)$value)
}, FUN.VALUE = numeric(length = 1))
for (level in list(NULL, 16L)) {
    adapted <- update(object = fit, R = 40, adaptive = TRUE, genz.level = level)
    expect_true(current = max(abs(x = adapted$value[, "model"] - exact)) < 1e-8)
}

# Level two is the three-point normal rule, even when R is set to two.
genz <- update(object = fit, genz.level = 2)
three <- update(object = fit, R = 3)
expect_equal(current = genz$value, target = three$value)
expect_equal(current = genz$gradient, target = three$gradient)
expect_equal(current = genz$hessian, target = three$hessian)
expect_error(current = update(object = fit, R = 1.5), pattern = "positive integer")
expect_error(current = update(object = fit, genz.level = 17), pattern = "genz.level")
expect_error(current = update(object = fit, adaptive = NA), pattern = "adaptive")

# Check both selection outcomes against a direct three-point sum at the
# fitted parameters. The score includes the correlation derivative.
sample_data <- trips[1:120, ]
for (model in c("es", "ss")) {
    ml <- escount(formula = trips + car ~ size | adults, data = sample_data,
                  method = "ml", model = model, R = 3,
                  start = c(0.3, 0.2, 0, 0.4, 0.6, 0.1))
    reference_ml <- function(b) {
        prob <- function(z) {
            eta <- b[1] + b[2] * sample_data$size + b[5] * z
            v <- (b[3] + b[4] * sample_data$adults + b[6] * z) / sqrt(x = 1 - b[6]^2)
            count <- dpois(x = sample_data$trips, lambda = exp(x = eta))
            if (model == "ss") count[sample_data$car == 0] <- 1
            count * pnorm(q = (2 * sample_data$car - 1) * v)
        }
        log(x = (prob(z = -sqrt(x = 3)) + 4 * prob(z = 0) + prob(z = sqrt(x = 3))) / 6)
    }
    expect_equal(current = unname(obj = ml$value), target = reference_ml(b = ml$coefficients),
                 info = model)
    expect_equal(current = unname(obj = ml$gradient),
                 target = numDeriv::jacobian(func = reference_ml, x = ml$coefficients),
                 tolerance = 1e-7, info = model)
    # Differentiate the independent sum to check all mixed derivatives.
    expected_hessian <- numDeriv::hessian(
        func = function(h) sum(reference_ml(b = ml$coefficients + h)),
        x = numeric(length = length(x = ml$coefficients)), method.args = list(eps = 0.01))
    expect_equal(current = unname(obj = ml$hessian), target = expected_hessian,
                 tolerance = 1e-7, info = model)
    expect_identical(current = rownames(x = ml$hessian),
                     target = names(x = ml$coefficients))
    fixed <- update(object = ml, R = 16, genz.level = 2)
    expect_equal(current = fixed$logLik, target = ml$logLik, info = model)
}

# With sample selection, both adaptive rules give the same scale and
# likelihood to quadrature accuracy, including the two-step starting fit.
two <- escount(formula = trips + car ~ size | adults, data = sample_data,
               method = "twostep", model = "ss", adaptive = TRUE)
expect_equal(current = length(x = two$residuals), target = sum(sample_data$car == 1))
two_gk <- update(object = two, genz.level = 16)
expect_equal(current = two_gk$sigma, target = two$sigma, tolerance = 1e-6)
for (level in list(NULL, 16L)) {
    adapted <- update(object = two, method = "ml", genz.level = level)
    # An unselected observation has the marginal probit probability.
    b <- adapted$coefficients
    rows <- sample_data$car == 0
    target <- pnorm(q = -b[3] - b[4] * sample_data$adults[rows], log.p = TRUE)
    expect_equal(current = unname(obj = adapted$value[rows]), target = target,
                 tolerance = 1e-5)
}

# At zero scale the integral is the Poisson probability. Separate exponentials
# for its numerator and denominator overflow for this response.
large <- data.frame(y = c(990, 1000, 1010))
plain <- poisreg(formula = y ~ 1, data = large, mixing = "lognorm", R = 65,
                 start = c(log(x = 1000), 0), maxit = 0)
expect_equal(current = unname(obj = plain$value[, "model"]),
             target = dpois(x = large$y, lambda = 1000, log = TRUE))

# One fixed node at zero removes the scale from the ML likelihood.
expect_warning(current = update(object = fit, R = 1, maxit = 1), pattern = "one fixed node")
expect_warning(current = update(object = fit, genz.level = 1, maxit = 1),
               pattern = "one fixed node")

# The fitted correlation is close enough to -1 that a step of 0.001
# evaluates the score outside its domain.
boundary <- escount(formula = trips + car ~ size | adults, data = trips[1:40, ],
                    method = "ml", model = "ss")
expect_true(current = all(is.finite(x = boundary$hessian)))

# nlm requests the Hessian even at trial points. A signed rule can yield
# a negative integral there. Compare the accepted fit with BFGS.
bfgs <- poisreg(formula = trips ~ size, data = sample_data,
                mixing = "lognorm", genz.level = 9)
nr <- update(object = bfgs, opt = "nr")
expect_equal(current = nr$logLik, target = bfgs$logLik, tolerance = 1e-7)
