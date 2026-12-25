#include <RcppArmadillo.h>
#include <quadLik/gaussian/hermite.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <quadLik/gaussian/transform.h>
#include <quadLik/likelihood.h>

namespace {
namespace gaussian = quadLik::gaussian;
using workspace = quadLik::simple_mem_stack<double>;

// Conditional Poisson likelihood with an optional probit selection equation.
// Differentiate with respect to the predictors here. R applies the design
// matrices after integration, so the work per node is independent of their size.
struct count_problem final : quadLik::integrand {
    double y, eta, sigma, alpha, sign, rho, inv_sd;
    bool observed, selection;
    size_t outputs;
    mutable double shift;

    size_t n_vars() const override { return 1; }
    size_t n_out() const override { return outputs; }

    // The log factorial is constant over nodes and is subtracted in R.
    struct node {
        double value, mu, residual, v, mills;
    };

    node conditional(double z, bool derivatives) const {
        node a{};
        if (observed) {
            double const log_mu = eta + sigma * z;
            a.mu = std::exp(log_mu);
            a.value = y * log_mu - a.mu;
            a.residual = y - a.mu;
        }
        if (selection) {
            a.v = sign * (alpha + rho * z) * inv_sd;
            double const log_p = R::pnorm(a.v, 0, 1, true, true);
            a.value += log_p;
            if (derivatives)
                a.mills = std::exp(R::dnorm(a.v, 0, 1, true) - log_p);
        }
        return a;
    }

    // quadLik adds the normal log density and its derivatives during adaptation.
    double log_integrand(const double *z, workspace&) const override {
        return conditional(*z, false).value;
    }
    double log_integrand_grad(const double *z, double *g, workspace&) const override {
        auto const a = conditional(*z, true);
        *g = sigma * a.residual + sign * rho * inv_sd * a.mills;
        return a.value;
    }
    void log_integrand_hess(const double *z, double *h, workspace&) const override {
        auto const a = conditional(*z, true);
        double const slope = sign * rho * inv_sd;
        *h = -sigma * sigma * a.mu - slope * slope * a.mills * (a.v + a.mills);
    }

    void eval(const double *z, size_t n, double *out, workspace&) const override {
        // Both one-dimensional rules visit all nodes in one batch. Scale the
        // likelihood and all derivatives together before exponentiation.
        shift = R_NegInf;
        for (size_t j = 0; j < n; ++j) {
            auto const a = conditional(z[j], outputs > 1);
            out[j] = a.value;
            shift = std::max(shift, a.value);
            if (outputs == 1) continue;

            out[j + n] = a.residual;
            out[j + 2*n] = a.residual * z[j];
            if (selection) {
                out[j + 3*n] = sign * inv_sd * a.mills;
                out[j + 4*n] = out[j + 3*n] * (z[j] + rho * alpha) * inv_sd * inv_sd;
                if (outputs == 21) {
                    // Conditional second derivatives divided by the likelihood,
                    // in column order for (eta, sigma, alpha, rho).
                    auto set = [&](size_t row, size_t col, double value) {
                        out[j + (5 + row + 4*col)*n] = value;
                        out[j + (5 + col + 4*row)*n] = value;
                    };
                    double const h = a.residual * a.residual - a.mu;
                    set(0, 0, h);
                    set(0, 1, h * z[j]);
                    set(1, 1, h * z[j] * z[j]);
                    for (size_t r = 0; r < 2; ++r)
                        for (size_t c = 2; c < 4; ++c)
                            set(r, c, out[j + (r+1)*n] * out[j + (c+1)*n]);

                    // d2 Phi(v) / Phi(v) = mills(v) * (d2 v - v * dv * dv').
                    double const inv_var = inv_sd * inv_sd;
                    double const da = sign * inv_sd;
                    double const dr = da * (z[j] + rho * alpha) * inv_var;
                    double const dar = da * rho * inv_var;
                    double const drr = (da * alpha + 3 * rho * dr) * inv_var;
                    set(2, 2, -a.mills * a.v * da * da);
                    set(2, 3, a.mills * (dar - a.v * da * dr));
                    set(3, 3, a.mills * (drr - a.v * dr * dr));
                }
            } else if (outputs == 7) {
                // Full 2 x 2 Hessian in column order for (eta, sigma).
                out[j + 3*n] = a.residual * a.residual - a.mu;
                out[j + 4*n] = out[j + 5*n] = out[j + 3*n] * z[j];
                out[j + 6*n] = out[j + 4*n] * z[j];
            }
        }
        for (size_t j = 0; j < n; ++j) {
            double const f = out[j] = std::exp(out[j] - shift);
            for (size_t k = 1; k < outputs; ++k)
                out[j + k*n] = f == 0 ? 0 : f * out[j + k*n];
        }
    }
};
} // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix count_integrals(Rcpp::NumericVector y, Rcpp::NumericVector eta,
                                    double sigma, Rcpp::NumericVector alpha,
                                    Rcpp::NumericVector sign, double rho,
                                    Rcpp::LogicalVector observed, bool gradient,
                                    bool hessian, int order, int level, bool adaptive) {
    int const n = y.size();
    bool const selection = alpha.size() != 0;
    if (eta.size() != n || (selection && (alpha.size() != n || sign.size() != n ||
                                         observed.size() != n)))
        Rcpp::stop("Invalid count model inputs");

    count_problem p;
    p.selection = selection;
    p.sigma = sigma;
    p.rho = rho;
    p.inv_sd = 1 / std::sqrt(1 - rho * rho);
    p.outputs = hessian ? (selection ? 21 : 7) : gradient ? (selection ? 5 : 3) : 1;
    Rcpp::NumericMatrix result(n, p.outputs);
    workspace mem;
    auto evaluate = [&](const auto &rule) {
        for (int i = 0; i < n; ++i) {
            if (i % 1024 == 0) Rcpp::checkUserInterrupt();
            p.y = y[i];
            p.eta = eta[i];
            p.alpha = selection ? alpha[i] : 0;
            p.sign = selection ? sign[i] : 0;
            p.observed = !selection || observed[i];

            double values[21];
            if (adaptive) {
                gaussian::adaptive_problem adapted(p, mem);
                quadLik::integrate(values, rule, adapted, mem);
            } else {
                quadLik::integrate(values, rule, p, mem);
            }
            // Let the optimizer reject invalid trial points, including a
            // nonpositive integral from a rule with signed weights.
            if (!(values[0] > 0) || !std::isfinite(values[0])) {
                result(i, 0) = R_NegInf;
                for (size_t k = 1; k < p.outputs; ++k) result(i, k) = NA_REAL;
                continue;
            }
            quadLik::log_likelihood(values, p.outputs, selection ? 4 : 2);
            result(i, 0) = values[0] + p.shift;
            for (size_t k = 1; k < p.outputs; ++k) result(i, k) = values[k];
        }
    };
    if (level) evaluate(*gaussian::cached_genz_keister(1, level));
    else evaluate(gaussian::hermite_rule(order));
    return result;
}
