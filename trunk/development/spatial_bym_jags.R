# ------------------------------------------------------------------
# BYM model (Poisson + intrinsic CAR + unstructured noise) in JAGS
# Translation of the WinBUGS/OpenBUGS script dated 2007-07-11 (P. Bady)
# Packages: rjags (with JAGS installed), spdep
# Run time: about 1 to 2 minutes per fit
# Data    : va2000 (easting, northing, elevated72, tested72,
#           mval1000, pov1000)
# ------------------------------------------------------------------

library(rjags)
library(spdep)

# --- 1. Model ------------------------------------------------------
# JAGS has no car.normal(). We use the spectral decomposition of
# Q = D - W = V diag(lambda) V':
#   S = B z,  B = V+ diag(lambda+^-1/2),  z[k] ~ N(0, 1/tau1)
# S then follows the intrinsic CAR with precision tau1 * Q, summing
# to zero within each connected component of the graph.
bym_model <- "
model {
  for (i in 1:N) {
    y[i] ~ dpois(mu[i])
    log(mu[i]) <- logE[i] + a0c + a1 * mval.c[i] + a2 * pov.c[i] + S[i] + u[i]
    u[i] ~ dnorm(0, tau0)
    S[i] <- inprod(B[i, ], z[])
  }
  for (k in 1:K) {
    z[k] ~ dnorm(0, tau1)
  }
  # Priors (variances: see bym_priors)
  a0c ~ dnorm(0, 1.0E-5)
  a1 ~ dnorm(0, 1.0E-5)
  a2 ~ dnorm(0, 1.0E-5)
  PRIORS
  # Intercept on the scale of the uncentred covariates
  a0 <- a0c - a1 * mval.m - a2 * pov.m
}"

bym_priors <- c(
  # Original script
  gamma = "tau0 ~ dgamma(0.5, 0.0005)
  tau1 ~ dgamma(0.5, 0.0005)
  sigma0 <- 1 / sqrt(tau0)
  sigma1 <- 1 / sqrt(tau1)",
  # Half-normal on the standard deviations: no mass forced near 0
  halfnormal = "sigma0 ~ dnorm(0, 1) T(0.001, )
  sigma1 ~ dnorm(0, 0.25) T(0.001, )
  tau0 <- pow(sigma0, -2)
  tau1 <- pow(sigma1, -2)")

# --- 2. Basis of the intrinsic CAR ---------------------------------
icar_basis <- function(nb) {
  W <- nb2mat(nb, style = "B", zero.policy = TRUE)
  e <- eigen(diag(rowSums(W)) - W, symmetric = TRUE)
  ok <- e$values > 1e-8 * max(e$values)
  sweep(e$vectors[, ok, drop = FALSE], 2, sqrt(e$values[ok]), "/")
}

# Smallest distance that gives every unit at least one neighbour
min_neighbour_dist <- function(xy) {
  d <- as.matrix(dist(xy))
  diag(d) <- Inf
  max(apply(d, 1, min)) * (1 + 1e-8)
}

# --- 3. Fitting ----------------------------------------------------
fit_bym <- function(data, d2 = NULL, prior = c("gamma", "halfnormal"),
                    n.chains = 4, n.adapt = 500,
                    n.burnin = 1000, n.iter = 4000, thin = 1, seed = 1) {
  prior <- match.arg(prior)
  vars <- c("elevated72", "tested72", "mval1000", "pov1000",
            "easting", "northing")
  data <- data[complete.cases(data[vars]) & data$tested72 > 0, ]
  xy <- as.matrix(data[c("easting", "northing")])
  if (is.null(d2)) d2 <- min_neighbour_dist(xy)

  nb <- dnearneigh(xy, d1 = 0, d2 = d2)
  nv <- card(nb)
  message("d2 = ", signif(d2, 4), "; neighbours per unit: min ", min(nv),
          ", median ", median(nv), ", max ", max(nv))
  if (median(nv) > nrow(data) / 2)
    warning("Nearly complete graph: S is no longer really spatial. Reduce d2.")

  B <- icar_basis(nb)
  jdata <- list(
    N = nrow(data), K = ncol(B), B = B,
    y = data$elevated72, logE = log(data$tested72),
    mval.c = data$mval1000 - mean(data$mval1000), mval.m = mean(data$mval1000),
    pov.c = data$pov1000 - mean(data$pov1000), pov.m = mean(data$pov1000))

  set.seed(seed)
  a0.start <- log(sum(jdata$y) / sum(data$tested72))
  inits <- lapply(seq_len(n.chains), function(j) c(list(
    a0c = a0.start + rnorm(1, 0, 0.3),
    a1 = rnorm(1, 0, 0.1) / sd(data$mval1000),
    a2 = rnorm(1, 0, 0.1) / sd(data$pov1000),
    .RNG.name = "base::Mersenne-Twister", .RNG.seed = seed + j),
    if (prior == "gamma") list(tau0 = runif(1, 1, 20), tau1 = runif(1, 1, 20))
    else list(sigma0 = runif(1, 0.2, 1), sigma1 = runif(1, 0.2, 1))))

  load.module("glm", quiet = TRUE)   # block updates, much better mixing
  m <- jags.model(textConnection(sub("PRIORS", bym_priors[[prior]], bym_model)), data = jdata, inits = inits,
                  n.chains = n.chains, n.adapt = n.adapt, quiet = TRUE)
  update(m, n.burnin, progress.bar = "none")
  coda.samples(m, c("a0", "a1", "a2", "sigma0", "sigma1"),
               n.iter = n.iter, thin = thin, progress.bar = "none")
}

summarise_bym <- function(sims) {
  s <- summary(sims)
  cbind(s$statistics[, c("Mean", "SD")], s$quantiles[, c("2.5%", "50%", "97.5%")],
        Rhat = gelman.diag(sims, multivariate = FALSE)$psrf[, 1],
        n.eff = effectiveSize(sims))
}

# --- 4. Analysis ---------------------------------------------------
if (!exists("va2000") && file.exists("va2000.txt"))
  va2000 <- read.delim("va2000.txt", strip.white = TRUE)

if (exists("va2000")) {
  # Original script: d2 = 5000. But the largest distance is 673, so
  # every unit was a neighbour of every other. By default, d2 is the
  # smallest distance that gives each unit at least one neighbour.
  sims <- fit_bym(va2000)
  print(round(summarise_bym(sims), 4))
  plot(sims)

  # Sensitivity to the prior on the variances
  sims.hn <- fit_bym(va2000, prior = "halfnormal")
  print(round(summarise_bym(sims.hn), 4))
}
