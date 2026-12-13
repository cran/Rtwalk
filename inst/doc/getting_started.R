## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 4,
  out.width = "100%"
)

## ----setup--------------------------------------------------------------------
library(Rtwalk)

## ----model--------------------------------------------------------------------
set.seed(2026)
n_obs <- 200
X <- cbind(intercept = 1, x1 = rnorm(n_obs), x2 = rnorm(n_obs))
beta_true <- c(-0.5, 1, -0.7)
y <- rbinom(n_obs, 1, plogis(X %*% beta_true))

log_posterior <- function(beta, X, y) {
  eta <- drop(X %*% beta)
  sum(y * eta - log1p(exp(eta))) - 0.5 * sum(beta^2) / 25
}

## ----init---------------------------------------------------------------------
init <- twalk_init(log_posterior, center = c(intercept = 0, x1 = 0, x2 = 0),
                   scale = 2, n_chains = 4, X = X, y = y)
init$x0

## ----run----------------------------------------------------------------------
fit <- twalk(log_posterior, n_iter = 5000,
             x0 = init$x0, xp0 = init$xp0,
             n_chains = 4, n_cores = 1, show_progress = FALSE,
             X = X, y = y)
fit

## ----summary------------------------------------------------------------------
summary(fit)

## ----plot---------------------------------------------------------------------
plot(fit)

## ----accessors----------------------------------------------------------------
coef(fit)
confint(fit)
as.matrix(fit, burnin_frac = 0.2)[c(1, 1000, 5000), ]

## ----until--------------------------------------------------------------------
fit <- twalk_until(fit, log_posterior, X = X, y = y,
                   ess = 1000, rhat = 1.01, max_iter = 1e5,
                   n_cores = 1, show_progress = FALSE)
fit$stopping[c("converged", "min_ess_bulk", "max_rhat")]

## ----efficiency---------------------------------------------------------------
twalk_efficiency(fit)

## ----ecosystem, eval = requireNamespace("posterior", quietly = TRUE) && requireNamespace("coda", quietly = TRUE)----
draws <- posterior::as_draws_array(fit, burnin_frac = 0.2)
posterior::summarise_draws(draws, "mean", "rhat", "ess_bulk")
coda::effectiveSize(coda::as.mcmc.list(fit, burnin_frac = 0.2))

