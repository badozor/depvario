# ------------------------------------------------------------------
# Poisson GEE with a fixed spherical spatial correlation
# Corrected version of the script dated 2007-03-13
# Packages: gee, nlme, MASS
# Data    : va2000 (easting, northing, elevated72, tested72,
#           mval1000, pov1000)
# ------------------------------------------------------------------

library(nlme)
library(MASS)
# gee is called as gee::gee()

# --- 1. Spherical correlation --------------------------------------
# theta : range, in the units of the coordinates (projected, not lon/lat)
# nugget: share of non-spatial variance, in [0, 1)
spher_cor <- function(x, y, theta, nugget = 0) {
  stopifnot(length(x) == length(y), !anyNA(x), !anyNA(y),
            theta > 0, nugget >= 0, nugget < 1)
  h <- as.matrix(dist(cbind(x, y))) / theta
  R <- (1 - nugget) * ifelse(h < 1, 1 - 1.5 * h + 0.5 * h^3, 0)
  diag(R) <- 1
  dimnames(R) <- NULL
  R
}

# --- 2. GEE with a fixed correlation matrix ------------------------
spatial_gee <- function(formula, data, R, family = poisson(),
                        scale.fix = FALSE, scale.value = 1) {
  vars <- all.vars(formula)
  missing_vars <- setdiff(vars, names(data))
  if (length(missing_vars))
    stop("Variables not found in 'data': ", paste(missing_vars, collapse = ", "))
  if (anyNA(data[vars]))
    stop("Missing values: filter 'data' before computing R.")
  n <- nrow(data)
  if (!is.matrix(R) || any(dim(R) != n))
    stop("'R' must be an ", n, " x ", n, " matrix.")
  if (!isSymmetric(unname(R)))
    stop("'R' is not symmetric.")
  min_eig <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  if (min_eig < 1e-8)
    stop("'R' is not positive definite (duplicated coordinates?).")

  # A single cluster: all observations are correlated with each other
  data$.id <- rep(1L, n)
  environment(formula) <- environment()
  gee::gee(formula, id = .id, data = data, family = family,
           R = R, corstr = "fixed",
           scale.fix = scale.fix, scale.value = scale.value)
}

# --- 3. Coefficients with naive standard errors --------------------
# With a single cluster, the robust (sandwich) estimator is degenerate.
# Only the naive (model-based, from R) variance can be used.
coef_naive <- function(fit, level = 0.95) {
  b  <- fit$coefficients
  se <- sqrt(diag(fit$naive.variance))
  z  <- b / se
  q  <- qnorm(1 - (1 - level) / 2)
  cbind(estimate = b, se = se, z = z, p = 2 * pnorm(-abs(z)),
        lower = b - q * se, upper = b + q * se)
}

# --- 4. Estimating theta (and the nugget) --------------------------
# Marginal GLMM fitted by PQL: a single group, corSpher correlation
estimate_theta <- function(formula, data, theta0, nugget0 = 0.2) {
  data$.g <- factor(rep(1, nrow(data)))
  environment(formula) <- environment()
  fit <- MASS::glmmPQL(
    formula, random = ~ 1 | .g, data = data, family = poisson(),
    correlation = nlme::corSpher(c(theta0, nugget0),
                                 form = ~ easting + northing | .g,
                                 nugget = TRUE),
    verbose = FALSE)
  par <- coef(fit$modelStruct$corStruct, unconstrained = FALSE)
  list(theta = unname(par["range"]), nugget = unname(par["nugget"]),
       fit = fit)
}

# --- 5. Analysis ---------------------------------------------------
if (!exists("va2000") && file.exists("va2000.txt"))
  va2000 <- read.delim("va2000.txt", strip.white = TRUE)

if (exists("va2000")) {

  form <- elevated72 ~ mval1000 + pov1000 + offset(log(tested72))

  # log(0) = -Inf: units with no test are excluded
  vars <- c(all.vars(form), "easting", "northing")
  va <- va2000[complete.cases(va2000[vars]) & va2000$tested72 > 0, ]

  # 5a. Model without correlation, and variogram of its residuals
  glm0 <- glm(form, data = va, family = quasipoisson())
  va$res <- residuals(glm0, type = "pearson")
  dmax <- max(dist(va[c("easting", "northing")]))
  vario <- Variogram(va$res, dist(va[c("easting", "northing")]))
  vario <- vario[vario$dist <= dmax / 2, ]
  bins <- cut(vario$dist, 15)
  gam <- tapply(vario$variog, bins, mean)
  plot(tapply(vario$dist, bins, mean), gam, ylim = c(0, max(gam, na.rm = TRUE)),
       xlab = "Distance", ylab = "Semivariance", pch = 19)

  # 5b. Range: estimated, to compare with the original value (186.65)
  est <- estimate_theta(form, va, theta0 = dmax / 4)
  print(c(theta = est$theta, nugget = est$nugget))

  # 5c. GEE, with the original value, then with the estimated values
  R_orig <- spher_cor(va$easting, va$northing, theta = 186.65)
  gee_orig <- spatial_gee(form, va, R_orig)
  R_est <- spher_cor(va$easting, va$northing, est$theta, est$nugget)
  gee_est <- spatial_gee(form, va, R_est)

  print(summary(glm0)$coefficients)
  print(coef_naive(gee_orig))
  print(coef_naive(gee_est))
}
