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

## ----data---------------------------------------------------------------------
set.seed(2027)
rgpd <- function(n, sigma, xi) sigma * (runif(n)^(-xi) - 1) / xi
y <- rgpd(250, sigma = 2, xi = 0.25)
summary(y)

## ----logpost------------------------------------------------------------------
log_posterior <- function(theta, y) {
  sigma <- exp(theta[["log_sigma"]])
  xi <- theta[["xi"]]
  z <- y / sigma
  if (abs(xi) < 1e-8) {
    loglik <- -length(y) * log(sigma) - sum(z)
  } else {
    u <- 1 + xi * z
    if (any(u <= 0)) return(-Inf)
    loglik <- -length(y) * log(sigma) - (1 / xi + 1) * sum(log(u))
  }
  loglik - 0.5 * theta[["log_sigma"]]^2 / 100 - 0.5 * xi^2 / 0.25
}

## ----mle----------------------------------------------------------------------
nll <- function(p) -log_posterior(c(log_sigma = p[1], xi = p[2]), y)
mle <- optim(c(0, 0.1), nll)$par
c(sigma = exp(mle[1]), xi = mle[2])

## ----run----------------------------------------------------------------------
init <- twalk_init(log_posterior, center = c(log_sigma = mle[[1]], xi = mle[[2]]),
                   scale = 0.3, n_chains = 4, y = y)

set.seed(1)
fit <- twalk(log_posterior, n_iter = 20000, x0 = init$x0, xp0 = init$xp0,
             n_chains = 4, n_cores = 1, show_progress = FALSE, y = y)
summary(fit)

## ----plot---------------------------------------------------------------------
plot(fit)

## ----shape, fig.height = 4----------------------------------------------------
draws <- as.matrix(fit, burnin_frac = 0.2)
hist(draws[, "xi"], breaks = 50, freq = FALSE, main = "",
     xlab = expression(xi), col = "grey85", border = "white")
abline(v = 0.25, lwd = 2)
abline(v = mle[[2]], lwd = 2, lty = 2)
legend("topright", c("true value", "maximum likelihood"), lwd = 2,
       lty = c(1, 2), bty = "n")
quantile(draws[, "xi"], c(0.025, 0.5, 0.975))

## ----return-------------------------------------------------------------------
sigma <- exp(draws[, "log_sigma"])
xi <- draws[, "xi"]
z1000 <- sigma / xi * (1000^xi - 1)

true_z <- 2 / 0.25 * (1000^0.25 - 1)
c(true = true_z,
  posterior_median = median(z1000),
  quantile(z1000, c(0.05, 0.95)))

## ----return-plot--------------------------------------------------------------
hist(log10(z1000), breaks = 60, freq = FALSE, main = "",
     xlab = "log10 of the 1000-observation return level",
     col = "grey85", border = "white")
abline(v = log10(true_z), lwd = 2)

