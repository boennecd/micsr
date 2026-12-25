#' Endogenous switching and sample selection models for count data
#'
#' Fit a count model with endogenous switching or sample selection.
#' Use two-step estimation or maximum likelihood.
#'
#' @details
#' The two-step estimator uses quadrature to estimate the scale parameter.
#' Maximum likelihood uses the same rule for its starting values and the fit.
#'
#' Both rules integrate over one standard normal variable. Set `adaptive = TRUE`
#' with either rule. If quadLik cannot determine the mode or curvature, it
#' uses fixed nodes for that observation.
#'
#' Use at least two nodes for fixed quadrature. A single fixed node at zero
#' removes the scale parameter from the maximum likelihood calculation.
#' Check the estimates at a higher order or level. Some Genz-Keister weights
#' are negative. If a likelihood is nonpositive, try Gauss-Hermite.
#' Adaptive quadrature integrates the derivatives of the conditional likelihood.
#' At low orders these can differ from numerical derivatives of the approximation.
#' 
#' @name escount
#' @param formula a `Formula` object which includes two responses (the
#'     count and the binomial variables) and two sets of covariates
#'     (for the count component and for the selection equation)
#' @param data a data frame,
#' @param subset,weights,na.action,offset see `stats::lm`
#' @param start an optional vector of starting values,
#' @param R A positive integer that specifies the Gauss-Hermite order.
#'   The default is 16.
#' @param adaptive Set this to `TRUE` to center and scale the rule at each
#'   observation's conditional mode. The default uses fixed nodes.
#' @param genz.level Set an integer level from 1 to 16 to use Genz-Keister
#'   quadrature. This replaces `R`. The default (`NULL`) uses Gauss-Hermite.
#' @param hessian Reserved for compatibility. Maximum likelihood always
#'   integrates the second derivatives at the fitted coefficients.
#' @param method Use `"twostep"` (the default) for two-step estimation
#'   or `"ml"` for maximum likelihood.
#' @param model one of `'es'` for endogenous switching (the default)
#'     or `'ss'` for sample selection
#' @return an object of class `c("escount", "micsr")`. See [micsr].
#' @importFrom stats .getXlevels coef glm model.matrix model.response
#'     model.frame model.offset model.weights formula fitted nobs
#'     optim pchisq pnorm poisson printCoefmat vcov binomial dnorm
#'     dpois
#' @keywords models
#' @importFrom Formula Formula model.part
#' @author Yves Croissant
#' @references \insertRef{TERZ:98}{micsr}
#' 
#' \insertRef{GREE:01}{micsr}
#' @importFrom Rdpack reprompt
#' @importFrom Formula Formula model.part
#' @examples
#' trips_2s <- escount(formula = trips + car ~ workschl + size + dist + smsa + fulltime + distnod +
#' realinc + weekend + car | . - car - weekend + adults, data = trips, method = "twostep")
#' trips_ml <- update(object = trips_2s, method = "ml")
#' @export
escount <- function(formula,
                    data,
                    subset,
                    weights,
                    na.action,
                    offset,
                    start = NULL,
                    R = 16,
                    hessian = FALSE,
                    method = c("twostep", "ml"),
                    model = c("es", "ss"),
                    adaptive = FALSE, genz.level = NULL){
    start_provided <- ! is.null(start)
    model <- match.arg(model)
    .est_method <- match.arg(method)
    # An efficient function for computing the inverse Mills ratio
    mills <- function(x) exp(dnorm(x, log = TRUE) - pnorm(x, log.p = TRUE))
    lmills <- function(x) dnorm(x, log = TRUE) - pnorm(x, log.p = TRUE)
    
    # Compute the model frame
    .call <- match.call()
    mf <- match.call(expand.dots = FALSE)
    .formula <- mf$formula <- Formula::Formula(formula)
    m <- match(c("formula", "data", "subset", "weights"),
               names(mf), 0L)
    mf <- mf[c(1L, m)]
    mf$drop.unused.levels <- TRUE
    mf[[1L]] <- quote(stats::model.frame)
    mf$dot <- "previous"
    mf <- eval(mf, parent.frame())
    mt <- attr(mf, "terms")
    # Extract the element of the model
    w <- as.vector(model.weights(mf))
    if (!is.null(w) && !is.numeric(w)) 
        stop("'weights' must be a numeric vector")
    offset <- model.offset(mf)
    X <- model.matrix(.formula, mf, rhs = 1)
    names_X <- colnames(X)
    Z <- model.matrix(.formula, mf, rhs = 2)
    names_Z <- colnames(Z)
    resps <- model.part(.formula, mf, lhs = 1)
    if (length(resps) != 2) stop("two variable should be provided on the left-hand side of the formula")
    y <- resps[[1]]
    d <- resps[[2]]
    q <- 2 * d - 1
    N <- length(y)
    K <- ncol(X)
    L <- ncol(Z)

    rule <- count_rule(R = R, genz.level = genz.level, adaptive = adaptive,
                       estimate_scale = .est_method == "ml")
    log_factorial <- lfactorial(x = y)
    if (.est_method == "ml"){
        obs_count <- model == "es" | d == 1
        # Only the final evaluation needs individual scores and the Hessian.
        lnl <- function(param, gradient, sum){
            beta <- param[seq_len(length.out = K)]
            alpha <- param[K + seq_len(length.out = L)]
            rho <- param[K + L + 2]
            if (!is.finite(x = rho) || abs(x = rho) >= 1) return(-Inf)
            res <- count_integrals(
                y = y, eta = X %*% beta, sigma = param[K + L + 1],
                alpha = Z %*% alpha, sign = q, rho = rho, observed = obs_count,
                gradient = gradient, hessian = !sum, order = rule$order,
                level = rule$level, adaptive = adaptive)
            if (!sum && any(!is.finite(x = res[, 1])))
                stop("Invalid fitted likelihood. Try a higher order or a different rule.")
            value <- res[, 1] - obs_count * log_factorial
            if (!gradient) return(sum(value))
            grad <- cbind(res[, 2] * X, res[, 4] * Z,
                          g_sig_r = res[, 3], g_rho_r = res[, 5])
            if (sum) return(colSums(x = grad))
            names(value) <- rownames(x = X)
            list(value = value, gradient = grad,
                 hessian = escount_hessian(res = res, X = X, Z = Z, param = param))
        }
        fn <- function(param) -lnl(param = param, gradient = FALSE, sum = TRUE)
        gr <- function(param) -lnl(param = param, gradient = TRUE, sum = TRUE)

        # if starting values are not provided, use the 2-step
        # estimator
        if (! start_provided){
            .ncall <- .call
            .ncall$method <- "twostep"
            tsp <- eval(.ncall, parent.frame())
            .beta <- tsp$coefficients
            .beta <- .beta[- length(.beta)]
            .sigma <- tsp$sigma
            .rho <- tsp$rho
            .start <- c(.beta, coef(object = tsp$first), sigma = .sigma, rho = .rho)
        }
        else .start <- start
        names(.start) <- c(paste("covar", names_X, sep = "_"), paste("instr", names_Z, sep = "_"), "sigma", "rho")
        z <- optim(par = .start, fn = fn, gr = gr, method = "BFGS")
        .coef <- z$par
        final <- lnl(param = .coef, gradient = TRUE, sum = FALSE)
        .lnl <- final$value
        logLik_model <- c(model = sum(.lnl))
        
        bX <- drop(X %*% .coef[1:K])
        aZ <- drop(Z %*% .coef[K + c(1:L)])
        theta <- unname(prod(.coef[K + L + (1:2)]))
        .fitted <- exp(bX + pnorm(q * (theta + aZ), log.p = TRUE) -
                       pnorm(q * aZ, log.p = TRUE))
        .resid <- y - .fitted
        .npar <- c(covariates = K, instruments = L, vcov = 2)
        attr(.npar, "default") <- c("covariates", "vcov")
        result <- list(coefficients = .coef,
                       residuals = .resid,
                       fitted.values = .fitted,
                       model = mf,
                       terms = mt,
                       logLik = logLik_model,
                       value = .lnl,
                       npar = .npar,
                       gradient = final$gradient,
                       hessian = final$hessian,
                       df.residual = N - K - L,
                       xlevels = .getXlevels(mt, mf),
                       na.action = attr(mf, "na.action"),
                       call = .call,
                       est_method = "ml"
                       )
        result$na.action <- attr(mf, "na.action")
        result$offset <- offset
        result$contrasts <- attr(X, "contrasts")
        result$xlevels <- .getXlevels(mt, mf)
    }
    if (.est_method == "twostep"){
        binom <- glm(formula = d ~ Z - 1, family = binomial(link = "probit"))
        aZ <- drop(x = Z %*% coef(object = binom))
        if (model == "ss"){
            mills_corr <- lmills(x = aZ)
            count <- glm(formula = y ~ X + mills_corr - 1, family = poisson, subset = d == 1)
            .start <- unname(obj = coef(object = count))
            oy <- y; oX <- X; oq <- q
            pos <- d > 0
            y <- y[pos]
            X <- X[pos, , drop = FALSE]
            q <- q[pos]
            aZ <- aZ[pos]
        } else {
            count <- glm(formula = y ~ X - 1, family = poisson)
            .start <- c(unname(obj = coef(object = count)), 0)
        }
        # The first-stage denominator stays fixed throughout least squares.
        log_prob <- pnorm(q = q * aZ, log.p = TRUE)
        ssr <- function(param, gradient = FALSE){
            beta <- param[1:K]
            theta <- param[K + 1]
            bX <- drop(X %*% beta)
            v <- q * (theta + aZ)
            log_num <- pnorm(q = v, log.p = TRUE)
            Ey <- exp(x = bX + log_num - log_prob)
            e <- y - Ey
            result <- sum(e ^ 2)
            if (gradient){
                grad_beta <- Ey * X
                grad_theta <- Ey * exp(x = dnorm(x = v, log = TRUE) - log_num) * q
                gradient <- cbind(grad_beta, theta = grad_theta)
                attr(result, "gradient") <- colSums(x = -2 * e * gradient)
            }
            result
        }
        obj_ssr <- function(param) ssr(param = param, gradient = FALSE)
        grad_ssr <- function(param) attr(x = ssr(param = param, gradient = TRUE),
                                         which = "gradient")
        # Compute the minimum
        names(.start) <- c(colnames(X), "theta")
#    if (is.null(.npar) | is.null(attr(.npar, "default"))) idx <- 1:length(object$coefficients)
#    else{

        conv_nls <- optim(.start, obj_ssr, grad_ssr, method = "BFGS", control = list(maxit = 1000))
        .value <- conv_nls$value
        # Compute the linear predictors for the fitted coefficients
        hbeta <- conv_nls$par[1:K]
        htheta <- unname(conv_nls$par[K + 1])
        halpha <- coef(binom)
        if (model == "ss"){
            y <- oy; X <- oX; q <- oq
        }
        bX <- drop(X %*% hbeta)
        aZ <- drop(Z %*% halpha)
        # The two-step scale criterion uses the count only when d = 1.
        sig <- abs(x = 2 * htheta)
        scale_terms <- function(sig, gradient){
            count_integrals(
                y = y, eta = bX - 0.5 * sig^2, sigma = sig, alpha = aZ,
                sign = q, rho = htheta / sig, observed = d == 1,
                gradient = gradient, hessian = FALSE, order = rule$order,
                level = rule$level, adaptive = adaptive)
        }
        objFun <- function(sig){
            if (abs(x = sig) <= abs(x = htheta)) return(Inf)
            res <- scale_terms(sig = sig, gradient = FALSE)
            -sum(res[, 1] - d * log_factorial)
        }
        # Differentiate eta = bX - sig^2 / 2 and rho = htheta / sig.
        # This avoids finite differences across the correlation boundary.
        scale_score <- function(sig){
            res <- scale_terms(sig = sig, gradient = TRUE)
            -sum(res[, 3] - sig * res[, 2] - htheta / sig^2 * res[, 5])
        }
        conv_sig <- optim(par = sig, fn = objFun, gr = scale_score, method = "BFGS")
        hsigma <- conv_sig$par
        hrho <- htheta / hsigma
        if (hsigma < 0){
            hsigma <- - hsigma
            hrho <- - hrho
        }
        h_param <- c(coef(binom), conv_nls$par)
        # covariance matrix of the estimator: robust to
        # heteroscedasticity and taking into account the fact that
        # alpha is estimated in the first step
        if (model == "ss"){
            pos <- d > 0
            y <- y[pos]
            X <- X[pos, , drop = FALSE]
            Z <- Z[pos, , drop = FALSE]
            q <- q[pos]
            aZ <- aZ[pos]
            bX <- bX[pos]
        }
        Ey <- exp(bX + pnorm(q * (htheta + aZ), log.p = TRUE) -
            pnorm(q * aZ, log.p = TRUE))
        e <- (y - Ey)
        G1 <- (Ey * cbind(X, mills(aZ + htheta) * q))
        G2 <- (Ey * (mills(aZ + htheta) - mills(aZ)) * q * Z)
        V_binom <- summary(binom)$cov.scaled
        G1G1I <- solve(crossprod(G1))
        .vcov <- G1G1I %*% (crossprod(G1 * e) +
                            crossprod(G1, G2) %*% V_binom %*%
                            crossprod(G2, G1)) %*% G1G1I
        result <- list(coefficients = conv_nls$par,
                       sigma = hsigma,
                       rho = hrho,
                       vcov = .vcov,
                       residuals = e,
                       fitted.values = Ey,
                       model = mf,
                       terms = mt,
                       value = .value,
                       npar = structure(c(covariates = K, vcov = 1),
                                        default = c("covariates", "vcov")),
                       df.residual = N - ncol(X),
                       xlevels = .getXlevels(mt, mf),
                       na.action = attr(mf, "na.action"),
                       call = .call,
                       first = binom,
                       est_method = "twostep"
                       )
    }
    result <- structure(result, class = c("escount", "micsr"))
}

# Columns 6 to 21 hold each observation's 4 x 4 log likelihood Hessian
# in column order for (eta, sigma, alpha, rho). Apply the two design
# matrices and return blocks in coefficient order (beta, instruments, sigma, rho).
escount_hessian <- function(res, X, Z, param) {
    d2 <- function(i, j) res[, 5 + i + 4 * (j - 1)]
    xx <- crossprod(x = X, y = X * d2(i = 1, j = 1))
    xz <- crossprod(x = X, y = Z * d2(i = 1, j = 3))
    zz <- crossprod(x = Z, y = Z * d2(i = 3, j = 3))
    xs <- crossprod(x = X, y = cbind(d2(i = 1, j = 2), d2(i = 1, j = 4)))
    zs <- crossprod(x = Z, y = cbind(d2(i = 3, j = 2), d2(i = 3, j = 4)))
    sr <- sum(d2(i = 2, j = 4))
    ss <- rbind(c(sum(d2(i = 2, j = 2)), sr), c(sr, sum(d2(i = 4, j = 4))))
    H <- rbind(cbind(xx, xz, xs), cbind(t(x = xz), zz, zs),
               cbind(t(x = xs), t(x = zs), ss))
    dimnames(H) <- list(names(x = param), names(x = param))
    (H + t(x = H)) / 2
}
