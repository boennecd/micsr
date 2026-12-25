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
#'   computes a numerical Hessian.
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

    # Compute starting values (beta and theta, using the mills ratio
    # approximation
    binom <- glm(d ~ Z - 1, family = binomial(link = 'probit'))
    bZ <- drop(Z %*% coef(binom))

    if (model == "ss"){
        mills_corr <- lmills(bZ)
        count <- glm(y ~ X + mills_corr - 1, family = poisson, subset = d == 1)
        .start <- unname(coef(count))
    }
    else{
        mills_corr <- lmills(q * bZ)
        count <- glm(y ~ X + mills_corr - 1, family = poisson)
        count <- glm(y ~ X - 1, family = poisson)        
        .start <- c(unname(coef(count)), 0)
    }
    
    rule <- count_rule(R = R, genz.level = genz.level, adaptive = adaptive,
                       estimate_scale = .est_method == "ml")
    log_factorial <- lfactorial(x = y)
    if (.est_method == "ml"){
        obs_count <- model == "es" | d == 1
        lnl <- function(param, gradient, sum){
            beta <- param[seq_len(length.out = K)]
            alpha <- param[K + seq_len(length.out = L)]
            rho <- param[K + L + 2]
            if (!is.finite(x = rho) || abs(x = rho) >= 1) return(-Inf)
            res <- count_integrals(
                y = y, eta = X %*% beta, sigma = param[K + L + 1],
                alpha = Z %*% alpha, sign = q, rho = rho, observed = obs_count,
                gradient = gradient, hessian = FALSE, order = rule$order,
                level = rule$level, adaptive = adaptive)
            if (!sum && any(!is.finite(x = res[, 1])))
                stop("Invalid fitted likelihood. Try a higher order or a different rule.")
            value <- res[, 1] - obs_count * log_factorial
            if (sum) value <- sum(value) else names(value) <- rownames(x = X)
            if (gradient){
                grad <- cbind(res[, 2] * X, res[, 4] * Z,
                              g_sig_r = res[, 3], g_rho_r = res[, 5])
                if (sum) grad <- colSums(x = grad)
                attr(value, "gradient") <- grad
            }
            value
        }
        fn <- function(param) -lnl(param = param, gradient = FALSE, sum = TRUE)
        gr <- function(param) -attr(x = lnl(param = param, gradient = TRUE, sum = TRUE),
                                    which = "gradient")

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
            .start <- c(.beta, coef(binom), sigma = .sigma, rho = .rho)
        }
        else .start <- start
        names(.start) <- c(paste("covar", names_X, sep = "_"), paste("instr", names_Z, sep = "_"), "sigma", "rho")
        z <- optim(par = .start, fn = fn, gr = gr, method = "BFGS")
        .coef <- z$par
        # Keep both evaluations of the score inside the correlation domain.
        k <- length(x = .coef)
        step <- rep.int(x = 0.001, times = k)
        step[k] <- min(step[k], (1 - abs(x = .coef[k])) / 2)
        if (step[k] < .Machine$double.eps) {
            warning("The correlation is too close to the boundary to compute the Hessian.")
            .hessian <- matrix(data = NA_real_, nrow = k, ncol = k,
                               dimnames = list(names(x = .coef), names(x = .coef)))
        } else {
            .hessian <- -stats::optimHess(par = .coef, fn = fn, gr = gr,
                                          control = list(ndeps = step))
        }
        .lnl <- lnl(param = .coef, gradient = TRUE, sum = FALSE)
        .gradient <- attr(x = .lnl, which = "gradient")
        attr(.lnl, "gradient") <- NULL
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
                       gradient = .gradient,
                       hessian = .hessian,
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
        if (model == "ss"){
            oy <- y; oX <- X; oZ <- Z; oq <- q
            pos <- d > 0
            y <- y[pos]
            X <- X[pos, ]  
            Z <- Z[pos, ]
            q <- q[pos]
        }
        aZ <- drop(Z %*% coef(binom)) # ssr returns the sum of squares residuals as a function of
                                        # beta and theta (Z %*% alpha is taken from the first-step
                                        # probit regression). It optionnaly returns the gradient
        ssr <- function(param, gradient = FALSE){
            beta <- param[1:K]
            theta <- param[K + 1]
            bX <- drop(X %*% beta)
            log_Ey <- bX + pnorm(q * (theta + aZ), log.p = TRUE) -
                pnorm(q * aZ, log.p = TRUE)
            Ey <- exp(log_Ey)
            e <- (y - Ey)
                                    result <- sum(e ^ 2)
            if (gradient){
                grad_beta <- Ey * X
                grad_theta <- Ey * mills(q * (theta + aZ)) * q
                gradient <- cbind(grad_beta, theta = grad_theta)
                gradient <- - 2 * e * gradient
                                        attr(result, "gradient") <- apply(gradient, 2, sum)
            }
            result
        }
        # Two function two separately compute the objective function and the gradient"
        obj_ssr <- function(param) ssr(param, gradient = FALSE)
        grad_ssr <- function(param) attr(ssr(param, gradient = TRUE), "gradient")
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
            y <- oy; X <- oX; Z <- oZ; q <- oq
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
            X <- X[pos, ]  
            Z <- Z[pos, ]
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

