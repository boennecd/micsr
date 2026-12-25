# micsr 0.1-6

* `escount()` and `poisreg()` with lognormal mixing now use quadLik.
  The package requires R 4.4.0 or later.
* Fixed Gauss-Hermite quadrature remains the default. Set `adaptive = TRUE`
  to adapt the nodes. Set `genz.level` to use Genz-Keister quadrature
  with fixed or adaptive nodes.
* Use `R` to select the Gauss-Hermite order. The default is 40 for
  `poisreg()` and 16 for `escount()`. Maximum likelihood in `escount()`
  now uses the requested order throughout the fit.
* `gauss_hermite()` now uses the full precision of pi for the weights.
  Small changes in log likelihoods can result.
* For two-step sample selection, `escount()` now stores fitted values
  and residuals for selected observations only. It also uses those
  observations to estimate the second-stage covariance matrix.
* Maximum likelihood in `escount()` now integrates the second derivatives
  at the fitted coefficients. This avoids repeated evaluations of the score
  and finite differences near the correlation boundary.
