# ==============================================================================
# Title:       TestForGee-v3.R
# Description: Association test of one SNP with a quantitative trait in related
#              individuals (Seychelles family study): polygenic linear mixed
#              models (LMM) with a kinship matrix, compared with GEE and glm.
# Author:      Pierre Bady
# Created:     2011-10-31
# Revision:    2026-12-23 v2 (checked and ported to R 4.6.2; v2 adds the
#              comparison table of the fitting routes, part 5; v3 tests
#              the pedigreemm and hglm blocks)
# License:     GPL version 2 or newer
# Copyright (C) 2012  Pierre Bady
#
# This program is free software; you can redistribute it and/or
# modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation; either version 2
# of the License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# Developed with AI assistance (Claude, Anthropic) and actively reviewed by
# Pierre Bady.
# ==============================================================================
#
# Input objects (must exist in the workspace before sourcing part 2):
#   phenomodel : data.frame, one row per individual; columns uid, famcode,
#                IDgeno, father, mother, sex, age, pc1, bmico, dbp24co, ...
#   snptab29   : genotypes of the candidate SNPs, rows in the same order as
#                phenomodel or named by IDgeno (snpStats SnpMatrix or a
#                numeric 0/1/2 matrix)
#   kmat0      : kinship matrix Phi (diagonal 0.5) with uid as dimnames
#                (bdsmatrix, Matrix or plain matrix)
#   famstruc   : full pedigree (uid, father, mother, sexn = 1 male / 2 female,
#                famcode), including parents without phenotype
#
# Notation: Phi = kinship matrix, A = 2 * Phi = additive relationship matrix.
# Model:    y = X b + g + e,  g ~ N(0, s2g A),  e ~ N(0, s2e I),
#           h2 = s2g / (s2g + s2e).
#
# Main changes from the 2012 version (details in CHANGES_TestForGee-v3.md):
#   - 'kinship' (archived on CRAN) replaced by coxme::lmekin and kinship2.
#   - lmekin gets the kinship as a sparse Matrix with dimnames (a plain matrix
#     is matched by position, not by id, and gives wrong fits silently).
#   - Old lme4 internals (lmer_finalize, mer class, FL slot) no longer exist:
#     lmermat/pedigreemm2/relfactor replaced by lmer_kin() on lme4 >= 1.0.
#   - GEE with one cluster (id = rep(1, n)) gives a robust SE of 0: GEE is now
#     clustered by family.
#   - Permutation test (geewald.btest) removed: permuting individuals breaks
#     the family structure. Replaced by a parametric bootstrap under the null
#     LMM and by a gene-dropping test of the SNP.
#   - Bootstrap of GEE coefficients resamples whole families.
#   - poly(age, 2) basis computed once on the analysed sample.
#   - Bivariate model rewritten with lme4 (the nlme version had more random
#     effects than records and an untransposed Cholesky factor).
#   - Simulation: one draw of g with the intended variance.
#   - Unrelated code removed (glmer bootstrap example by Warton & Hui,
#     bootstrap course example, calls to undefined objects).
# ==============================================================================


# ------------------------------------------------------------------------------
# Part 0. Packages
# ------------------------------------------------------------------------------
library(Matrix)
library(nlme)
library(MASS)
library(coxme)      # lmekin (replaces kinship::lmekin)
library(kinship2)   # kinship(), kindepth()
library(gee)
library(lme4)
library(boot)
has_pkg <- function(p) requireNamespace(p, quietly = TRUE)
# Optional: snpStats (Bioconductor, SnpMatrix and IBS), hglm, pedigreemm.
# If CRAN is unreachable, pedigreemm, hglm and hglm.data install from the
# read-only CRAN mirror on GitHub (github.com/cran/<pkg>):
#   install.packages("<path to clone>", repos = NULL, type = "source")


# ------------------------------------------------------------------------------
# Part 1. Functions
# ------------------------------------------------------------------------------

## 1.1 Factor of a relationship matrix: A = L L'
## method "chol" needs A positive definite; "eigen" accepts a semi-definite
## matrix (negative eigenvalues set to 0, e.g. IBS or GRM matrices).
make_L <- function(A, method = c("chol", "eigen"), tol = 1e-8) {
  method <- match.arg(method)
  A <- as.matrix(A)
  if (method == "chol") {
    L <- t(chol(A))
  } else {
    e <- eigen(A, symmetric = TRUE)
    d <- pmax(e$values, 0)
    keep <- d > tol * max(d)
    L <- e$vectors[, keep, drop = FALSE] %*% diag(sqrt(d[keep]), sum(keep))
  }
  rownames(L) <- rownames(A)
  L
}

## 1.2 Add the columns of Z = L to the data and build the pdIdent formula
add_Z <- function(data, L, prefix = "Z") {
  stopifnot(identical(rownames(data), rownames(L)))
  colnames(L) <- paste0(prefix, seq_len(ncol(L)))
  out <- cbind(data, as.data.frame(L))
  attr(out, "zform") <- as.formula(paste("~ -1 +", paste(colnames(L), collapse = " + ")))
  out
}

## 1.3 Polygenic LMM with nlme: Z = L in a single group 'all', pdIdent
lme_kin <- function(fixed, data, A, method = "ML", L = NULL, ...) {
  A <- as.matrix(A)[rownames(data), rownames(data)]
  if (is.null(L)) L <- make_L(A)
  dz <- add_Z(data, L)
  dz$all <- factor(1)
  fit <- lme(fixed, data = dz, random = list(all = pdIdent(attr(dz, "zform"))),
             method = method, ...)
  s2g <- as.numeric(VarCorr(fit)[1, "Variance"])
  s2e <- fit$sigma^2
  fit$kin <- c(s2g = s2g, s2e = s2e, h2 = s2g / (s2g + s2e))
  fit
}

## 1.4 Polygenic LMM with lme4. For each random term on the grouping factor
## 'id' (one level per person), Z is replaced by Z (L x I_nc), so that the
## random effects get covariance A x Sigma (Sigma = nc x nc term covariance).
## (1 | uid): univariate polygenic model; (0 + trait | uid): bivariate model.
## Fixed effects, variances and logLik are those of the polygenic model;
## ranef() returns u with g = (L x I) u, not g itself.
lmer_kin <- function(formula, data, A, id = "uid", REML = FALSE) {
  ctrl <- lmerControl(check.nobs.vs.nlev = "ignore",
                      check.nobs.vs.nRE  = "ignore",
                      check.nobs.vs.rankZ = "ignore")
  data[[id]] <- factor(data[[id]])
  lf <- lFormula(formula, data = data, REML = REML, control = ctrl)
  rt <- lf$reTrms
  terms_id <- which(names(rt$cnms) == id)
  if (!length(terms_id)) stop("no random term on '", id, "'")
  lev <- levels(rt$flist[[id]])
  L <- Matrix(make_L(as.matrix(A)[lev, lev]), sparse = TRUE)
  for (j in terms_id) {
    nc <- length(rt$cnms[[j]])
    M <- kronecker(t(L), Diagonal(nc))
    rt$Ztlist[[j]] <- as(M %*% rt$Ztlist[[j]], "generalMatrix")
  }
  rt$Zt <- as(do.call(rbind, rt$Ztlist), "generalMatrix")
  lf$reTrms <- rt
  devf <- do.call(mkLmerDevfun, lf)
  opt <- optimizeLmer(devf)
  mkMerMod(environment(devf), opt, lf$reTrms, fr = lf$fr)
}

## 1.5 Kinship as a sparse symmetric Matrix with dimnames, for lmekin.
## lmekin matches a Matrix to subjects by its dimnames; a plain matrix is
## taken in the sorted order of the ids, which is wrong for ids "1","10","100".
as_kin_Matrix <- function(K, ids) {
  K <- as.matrix(K)[ids, ids]
  as(as(Matrix(K, sparse = TRUE), "symmetricMatrix"), "CsparseMatrix")
}

## h2 from lmekin. vcoef is on the scale of the matrix given in varlist:
## with varlist = A (= 2 Phi), vcoef = s2g.
lmekin_h2 <- function(fit) {
  s2g <- unlist(fit$vcoef)[1]
  c(s2g = unname(s2g), s2e = fit$sigma^2, h2 = unname(s2g / (s2g + fit$sigma^2)))
}

## LR test between two nested ML fits of lmekin
lrt_lmekin <- function(fit0, fit1) {
  stopifnot(fit0$method == "ML", fit1$method == "ML")
  stat <- 2 * (fit1$loglik - fit0$loglik)
  df <- length(fixef(fit1)) - length(fixef(fit0))
  c(LR = stat, df = df, p = pchisq(stat, df, lower.tail = FALSE))
}

## 1.6 Fast ML fit by eigen-decomposition of A (same model as lme_kin).
## V = s2 * (h2 A + (1 - h2) I); rotate by U' and profile over h2.
## Used for the bootstrap and gene-dropping tests, where lme is too slow.
kin_eigen <- function(A) {
  e <- eigen(as.matrix(A), symmetric = TRUE)
  list(U = e$vectors, d = pmax(e$values, 0))
}
lmm_eig <- function(y, X, eig) {
  yt <- crossprod(eig$U, y); Xt <- crossprod(eig$U, X); n <- length(y)
  prof <- function(h) {
    w <- 1 / (h * eig$d + (1 - h))
    XtW <- t(Xt * w)
    b <- solve(XtW %*% Xt, XtW %*% yt)
    r <- yt - Xt %*% b
    s2 <- sum(w * r^2) / n
    list(ll = -0.5 * (n * log(2 * pi * s2) - sum(log(w)) + n), b = b, s2 = s2, w = w, XtW = XtW)
  }
  h <- optimize(function(h) -prof(h)$ll, c(0, 1 - 1e-6))$minimum
  p0 <- prof(0)
  if (p0$ll > prof(h)$ll) h <- 0
  p <- prof(h)
  vb <- p$s2 * solve(p$XtW %*% Xt)
  list(beta = drop(p$b), se = sqrt(diag(vb)), h2 = h, s2 = p$s2, loglik = p$ll)
}

## 1.7 Parametric bootstrap of the LR test of one term under the null LMM
pboot_lrt <- function(y, X0, X1, eig, R = 199, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  f0 <- lmm_eig(y, X0, eig); f1 <- lmm_eig(y, X1, eig)
  lr_obs <- 2 * (f1$loglik - f0$loglik)
  mu0 <- X0 %*% f0$beta
  Lg <- eig$U %*% diag(sqrt(eig$d))
  s2g <- f0$h2 * f0$s2; s2e <- (1 - f0$h2) * f0$s2
  lr <- replicate(R, {
    ys <- drop(mu0 + sqrt(s2g) * Lg %*% rnorm(length(y)) + rnorm(length(y), 0, sqrt(s2e)))
    2 * (lmm_eig(ys, X1, eig)$loglik - lmm_eig(ys, X0, eig)$loglik)
  })
  c(LR = lr_obs, p_chisq = pchisq(lr_obs, ncol(X1) - ncol(X0), lower.tail = FALSE),
    p_boot = (1 + sum(lr >= lr_obs)) / (R + 1))
}

## 1.8 Gene dropping: simulate biallelic genotypes (0/1/2) through a pedigree
## under Mendelian transmission. Founders: allele frequency p, HWE.
gene_drop <- function(id, father, mother, p, nsim = 1000) {
  id <- as.character(id); father <- as.character(father); mother <- as.character(mother)
  father[father %in% c("0", "")] <- NA; mother[mother %in% c("0", "")] <- NA
  n <- length(id)
  ord <- order(kindepth(id, father, mother))
  fi <- match(father, id); mi <- match(mother, id)
  a1 <- a2 <- matrix(NA_integer_, n, nsim)
  for (i in ord) {
    if (is.na(fi[i]) || is.na(mi[i])) {
      a1[i, ] <- rbinom(nsim, 1, p); a2[i, ] <- rbinom(nsim, 1, p)
    } else {
      s <- runif(nsim) < 0.5; a1[i, ] <- ifelse(s, a1[fi[i], ], a2[fi[i], ])
      s <- runif(nsim) < 0.5; a2[i, ] <- ifelse(s, a1[mi[i], ], a2[mi[i], ])
    }
  }
  G <- a1 + a2; rownames(G) <- id; G
}

## Gene-dropping test of the SNP: the phenotype and covariates stay fixed,
## the SNP is replaced by genotypes simulated through the pedigree.
genedrop_test <- function(y, X0, snp, Gsim, eig) {
  wald <- function(g) { f <- lmm_eig(y, cbind(X0, snp = g), eig)
                        (f$beta["snp"] / f$se["snp"])^2 }
  w_obs <- wald(snp)
  w_sim <- apply(Gsim, 2, wald)
  c(wald = unname(w_obs), p_chisq = pchisq(unname(w_obs), 1, lower.tail = FALSE),
    p_genedrop = (1 + sum(w_sim >= w_obs)) / (ncol(Gsim) + 1))
}

## gee prints its start values: keep the console readable
gee_q <- function(expr) {
  fit <- NULL
  utils::capture.output(fit <- suppressMessages(eval.parent(substitute(expr))))
  fit
}

## 1.9 Wald tests from a gee fit (columns taken by name)
geewald.test <- function(x, method = c("robust", "naive")) {
  method <- match.arg(method)
  cf <- as.data.frame(summary(x)$coefficients)
  z <- if (method == "robust") cf[["Robust z"]] else cf[["Naive z"]]
  cf$wald <- z^2
  cf$pwald <- pchisq(cf$wald, df = 1, lower.tail = FALSE)
  cf
}

## 1.10 Bootstrap of coefficients by resampling whole families
boot_family <- function(fitfun, data, fam = "famcode", R = 200, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  rows <- split(seq_len(nrow(data)), data[[fam]])
  t0 <- fitfun(data)
  tt <- t(replicate(R, {
    s <- sample(length(rows), replace = TRUE)
    d <- data[unlist(rows[s]), ]
    d$.clus <- rep(seq_along(s), lengths(rows[s]))   # duplicated families = new clusters
    fitfun(d)
  }))
  se <- apply(tt, 2, sd)
  data.frame(t0 = t0, se = se, wald = (t0 / se)^2,
             p = pchisq((t0 / se)^2, 1, lower.tail = FALSE))
}

## 1.11 Genomic relationship matrix from 0/1/2 genotypes (n x m)
grm <- function(G) {
  p <- colMeans(G, na.rm = TRUE) / 2
  keep <- p > 0 & p < 1
  Z <- sweep(G[, keep, drop = FALSE], 2, 2 * p[keep])
  Z <- sweep(Z, 2, sqrt(2 * p[keep] * (1 - p[keep])), "/")
  Z[is.na(Z)] <- 0
  tcrossprod(Z) / sum(keep)
}


# ------------------------------------------------------------------------------
# Part 2. Data preparation
# ------------------------------------------------------------------------------
for (obj in c("phenomodel", "snptab29", "kmat0", "famstruc"))
  if (!exists(obj)) stop("object '", obj, "' not found: load the study data first")

## SNP: third column of snptab29, coded 0/1/2
snp_col <- colnames(snptab29)[3]
snp_raw <- if (inherits(snptab29, "SnpMatrix")) {
  as(snptab29[, snp_col], "numeric")[, 1]
} else snptab29[, snp_col]
if (!is.null(rownames(snptab29)) && all(phenomodel$IDgeno %in% rownames(snptab29))) {
  snp_raw <- snp_raw[match(phenomodel$IDgeno, rownames(snptab29))]
} else warning("snptab29 has no IDgeno rownames: rows assumed in phenomodel order")

auxi <- data.frame(uid = as.character(phenomodel$uid),
                   famcode = as.character(phenomodel$famcode),
                   IDgeno = as.character(phenomodel$IDgeno),
                   sex = phenomodel$sex, age = phenomodel$age,
                   pc1 = phenomodel$pc1, bmico = phenomodel$bmico,
                   y = phenomodel$dbp24co, snp = as.numeric(snp_raw),
                   stringsAsFactors = FALSE)
## na.omit only on the model variables (other columns would drop people)
auxi <- na.omit(auxi)
auxi <- auxi[auxi$uid %in% rownames(as.matrix(kmat0)), ]
auxi <- auxi[order(auxi$famcode, auxi$uid), ]   # gee needs contiguous clusters
rownames(auxi) <- auxi$uid
## Orthogonal polynomial of age computed once (fixed basis for subsets/bootstrap)
P <- poly(auxi$age, 2); auxi$age1 <- P[, 1]; auxi$age2 <- P[, 2]

ids <- rownames(auxi)
K <- as.matrix(kmat0)[ids, ids]   # Phi
A <- 2 * K                         # relationship matrix
stopifnot(isSymmetric(A), all(diag(K) >= 0.5 - 1e-8))   # Phi has diagonal (1 + F) / 2
cat("n =", nrow(auxi), "individuals in", length(unique(auxi$famcode)), "families\n")

fml  <- y ~ sex + age1 + age2 + pc1 + bmico + snp
fml0 <- y ~ sex + age1 + age2 + pc1 + bmico


# ------------------------------------------------------------------------------
# Part 3. Polygenic LMM: lmekin, lme, lmer
# ------------------------------------------------------------------------------
Akin <- as_kin_Matrix(A, ids)
lmekin1 <- lmekin(update(fml, . ~ . + (1 | uid)), data = auxi, varlist = list(Akin))
lmekin0 <- lmekin(update(fml0, . ~ . + (1 | uid)), data = auxi, varlist = list(Akin))
lmekin1
lmekin_h2(lmekin1)
lrt_lmekin(lmekin0, lmekin1)

## Same model with lme, Z = Cholesky factor (lme8) and Z = eigen factor (lme4 in 2012)
lme_chol <- lme_kin(fml, auxi, A)
lme_eig  <- lme_kin(fml, auxi, A, L = make_L(A, "eigen"))
lme_null <- lme_kin(fml0, auxi, A)
summary(lme_chol)$tTable
lme_chol$kin
anova(lme_null, lme_chol)         # LR test of the SNP (ML fits)

## REML for variance components (not for LR tests on fixed effects)
lme_reml <- lme_kin(fml, auxi, A, method = "REML")
lme_reml$kin

## Same model with lme4
lmer1 <- lmer_kin(update(fml, . ~ . + (1 | uid)), auxi, A)
lmer0 <- lmer_kin(update(fml0, . ~ . + (1 | uid)), auxi, A)
summary(lmer1)$coefficients
anova(lmer0, lmer1)

## Old-style corSymm with a random intercept per person (removed): one record
## per person makes that intercept confounded with the residual.

## PQL (MASS) = lme for a gaussian family; ML only, no likelihood (logLik NA)
dz <- add_Z(auxi, make_L(A)); dz$all <- factor(1)
pql1 <- glmmPQL(fml, random = list(all = pdIdent(attr(dz, "zform"))),
                data = dz, family = gaussian, verbose = FALSE)
summary(pql1)$tTable["snp", ]

## pedigreemm (optional). Relationship from the full pedigree, one record per person.
if (has_pkg("pedigreemm")) {
  ped_df <- pedigreemm::editPed(sire = as.character(famstruc$father),
                                dam = as.character(famstruc$mother),
                                label = as.character(famstruc$uid))
  ped3 <- with(ped_df, pedigreemm::pedigree(sire = sire, dam = dam, label = label))
  pedmm1 <- pedigreemm::pedigreemm(update(fml, . ~ . + (1 | uid)), data = auxi,
                                   pedigree = list(uid = ped3), REML = FALSE,
                                   control = lmerControl(check.nobs.vs.nlev = "ignore",
                                                         check.nobs.vs.nRE = "ignore"))
  summary(pedmm1)$coefficients
}

## hglm (optional; replaces GenABEL::polygenic_hglm, GenABEL is archived)
if (has_pkg("hglm")) {
  Xd <- model.matrix(fml, auxi)
  ## The default conv = 1e-6 stops after a few iterations with "converged"
  ## and a biased h2 (0.33 instead of 0.25 on the mock data): tighten it.
  hglm1 <- hglm::hglm(X = Xd, y = auxi$y, Z = make_L(A, "eigen"), conv = 1e-8, maxit = 500)
  c(h2 = hglm1$varRan / (hglm1$varRan + hglm1$varFix))
}


# ------------------------------------------------------------------------------
# Part 4. GEE and glm
# ------------------------------------------------------------------------------
glm3 <- glm(fml, data = auxi)

## GEE clustered by family (exchangeable and independence working correlation)
gee_exch <- gee_q(gee(fml, id = famcode, data = auxi, family = gaussian,
                corstr = "exchangeable"))
gee_ind  <- gee_q(gee(fml, id = famcode, data = auxi, family = gaussian,
                corstr = "independence"))
geewald.test(gee_exch)["snp", ]
geewald.test(gee_ind)["snp", ]

## GEE with one cluster and R = kinship correlation (2012 'gee1'): kept only as
## a demonstration. It equals GLS with h2 = 1 and its robust SE is 0.
Rkin <- cov2cor(A)                 # working correlation must have diagonal 1
gee1 <- gee_q(gee(fml, id = rep(1, nrow(auxi)), data = auxi, family = gaussian,
            corstr = "fixed", R = Rkin))
summary(gee1)$coefficients["snp", ]

rbind(glm = coef(glm3), gee_ind = coef(gee_ind), gee_exch = coef(gee_exch),
      gee_kin_1cluster = coef(gee1), lme = fixef(lme_chol))[, "snp", drop = FALSE]

## Bootstrap SE of the GEE coefficients, resampling families
bgee <- boot_family(function(d) coef(gee_q(gee(fml, id = .clus, data = d, family = gaussian,
                                         corstr = "exchangeable"))),
                    transform(auxi, .clus = as.integer(factor(famcode))),
                    R = 200, seed = 1)
bgee["snp", ]


# ------------------------------------------------------------------------------
# Part 5. Tests of the SNP that respect the family structure
# ------------------------------------------------------------------------------
eigA <- kin_eigen(A)
X0 <- model.matrix(fml0, auxi)
X1 <- model.matrix(fml, auxi)

## Comparison of the fitting routes on the same model (ML).
## glmmPQL has no likelihood (logLik NA). nlme (lme, glmmPQL) SEs include a
## factor sqrt(n / (n - p)) compared with lmekin, lmer and the eigen fit.
f1 <- lmm_eig(auxi$y, X1, eigA)
h2_vc <- function(v) v[1] / sum(v)
v_pql <- c(as.numeric(VarCorr(pql1)[1, "Variance"]), pql1$sigma^2)
cmp <- rbind(
  lmekin    = c(fixef(lmekin1)["snp"],
                sqrt(diag(as.matrix(lmekin1$var)))[match("snp", names(fixef(lmekin1)))],
                lmekin_h2(lmekin1)["h2"], lmekin1$loglik),
  lme_chol  = c(fixef(lme_chol)["snp"], summary(lme_chol)$tTable["snp", "Std.Error"],
                lme_chol$kin["h2"], logLik(lme_chol)),
  lme_eigen = c(fixef(lme_eig)["snp"], summary(lme_eig)$tTable["snp", "Std.Error"],
                lme_eig$kin["h2"], logLik(lme_eig)),
  lmer_kin  = c(fixef(lmer1)["snp"], summary(lmer1)$coefficients["snp", "Std. Error"],
                h2_vc(as.data.frame(VarCorr(lmer1))$vcov), logLik(lmer1)),
  glmmPQL   = c(fixef(pql1)["snp"], summary(pql1)$tTable["snp", "Std.Error"],
                h2_vc(v_pql), NA),
  eigen     = c(f1$beta["snp"], f1$se["snp"], f1$h2, f1$loglik))
if (exists("pedmm1"))
  cmp <- rbind(cmp, pedigreemm = c(fixef(pedmm1)["snp"],
                                   summary(pedmm1)$coefficients["snp", "Std. Error"],
                                   h2_vc(as.data.frame(VarCorr(pedmm1))$vcov), logLik(pedmm1)))
## hglm estimates the variances by h-likelihood (close to REML, not ML)
if (exists("hglm1"))
  cmp <- rbind(cmp, hglm = c(hglm1$fixef["snp"], hglm1$SeFe[match("snp", names(hglm1$fixef))],
                             hglm1$varRan / (hglm1$varRan + hglm1$varFix), NA))
colnames(cmp) <- c("snp", "se", "h2", "logLik")
round(cmp, 4)

## Parametric bootstrap of the LR test under the null LMM
pboot_lrt(auxi$y, X0, X1, eigA, R = 199, seed = 2)

## Gene dropping through the full pedigree (founders' allele frequency
## estimated from the analysed sample)
fs <- famstruc
Gsim <- gene_drop(fs$uid, fs$father, fs$mother, p = mean(auxi$snp) / 2, nsim = 999)[ids, ]
genedrop_test(auxi$y, X0, auxi$snp, Gsim, eigA)


# ------------------------------------------------------------------------------
# Part 6. Genomic matrices instead of the pedigree kinship
# ------------------------------------------------------------------------------
## GRM from the SNP table (all SNPs of snptab29; a genome-wide panel is better)
Gnum <- if (inherits(snptab29, "SnpMatrix")) as(snptab29, "numeric") else as.matrix(snptab29)
if (!is.null(rownames(Gnum)) && all(auxi$IDgeno %in% rownames(Gnum))) {
  Gnum <- Gnum[auxi$IDgeno, , drop = FALSE]
  Agrm <- grm(Gnum); dimnames(Agrm) <- list(ids, ids)
  lme_grm <- lme_kin(fml, auxi, Agrm, L = make_L(Agrm, "eigen"))
  lme_grm$kin
}

## IBS similarity (snpStats). ibsDist() is a distance: use 1 - distance, and an
## eigen factor because the matrix need not be positive definite.
if (inherits(snptab29, "SnpMatrix") && has_pkg("snpStats")) {
  S <- 1 - as.matrix(snpStats::ibsDist(snpStats::ibsCount(snptab29)))
  S <- S[auxi$IDgeno, auxi$IDgeno]; dimnames(S) <- list(ids, ids)
  lme_ibs <- lme_kin(fml, auxi, S, L = make_L(S, "eigen"))
  lme_ibs$kin
}


# ------------------------------------------------------------------------------
# Part 7. Bivariate model (two traits): genetic covariance Sigma_G x A
# ------------------------------------------------------------------------------
## The 2012 version stacked shared (KG) and trait-specific (KGE) genetic Z
## blocks in nlme: 4n random effects for 2n records, which lme refuses
## ("fewer observations than random effects"), and chol(KGE) was used without
## the transpose. Here: lme4 with an unstructured 2 x 2 genetic covariance
## (0 + trait | uid) on L, and an unstructured individual (environmental)
## covariance (0 + trait | uidE) for the two records of one person.
## The residual variance and the diagonal of the individual term are not
## separately identified: read Sigma_E + s2e I as the environmental covariance.
## y2 is a toy second trait (dbp + 10 + noise). With real data use sbp24co.
set.seed(3)
auxi$y1 <- auxi$y
auxi$y2 <- auxi$y + 10 + rnorm(nrow(auxi))
n <- nrow(auxi)
auxi2 <- rbind(auxi, auxi)
auxi2$trait <- factor(rep(c("y1", "y2"), each = n))
auxi2$yy <- c(auxi$y1, auxi$y2)
auxi2$uidE <- auxi2$uid
rownames(auxi2) <- paste(rep(ids, 2), rep(1:2, each = n), sep = "_")
mlmer1 <- lmer_kin(yy ~ trait + sex + age1 + age2 + pc1 + bmico + snp +
                     (0 + trait | uid) + (0 + trait | uidE), auxi2, A)
VarCorr(mlmer1)                               # genetic correlation = Corr of 'uid'
attr(VarCorr(mlmer1)$uid, "correlation")[1, 2]


# ------------------------------------------------------------------------------
# Part 8. Simulation check: lme (chol and eigen), lmer_kin and lmekin agree
# ------------------------------------------------------------------------------
## 10 families: 2 founders and 10 children each (120 people, 100 phenotyped)
uid <- as.character(1:120)
father <- c(rep(NA, 20), rep(1:10, 10))
mother <- c(rep(NA, 20), rep(11:20, 10))
famstruca <- data.frame(uid = uid, father = as.character(father),
                        mother = as.character(mother),
                        famcode = c(1:10, 1:10, rep(1:10, 10)),
                        stringsAsFactors = FALSE)
kmata <- kinship(famstruca$uid, famstruca$father, famstruca$mother)   # Phi, plain matrix
dimnames(kmata) <- list(uid, uid)
summary(diag(kmata))

## y = 3 - 6 x + g + e, s2g = 10, s2e = 20 (h2 = 1/3)
set.seed(4)
idc <- as.character(21:120)
Asim <- 2 * kmata[idc, idc]
g <- drop(make_L(Asim) %*% rnorm(100)) * sqrt(10)
x <- rnorm(100, 5, 5)
data0 <- data.frame(uid = idc, x = x, y = 3 - 6 * x + g + rnorm(100, 0, sqrt(20)),
                    famcode = famstruca[idc, "famcode"], row.names = idc)

sim_lme_chol <- lme_kin(y ~ x, data0, Asim)
sim_lme_eig  <- lme_kin(y ~ x, data0, Asim, L = make_L(Asim, "eigen"))
sim_lmer     <- lmer_kin(y ~ x + (1 | uid), data0, Asim)
sim_lmekin   <- lmekin(y ~ x + (1 | uid), data = data0, varlist = list(as_kin_Matrix(Asim, idc)))
sim_eig      <- lmm_eig(data0$y, model.matrix(~ x, data0), kin_eigen(Asim))
rbind(lme_chol = c(fixef(sim_lme_chol), sim_lme_chol$kin["h2"], logLik = logLik(sim_lme_chol)),
      lme_eig  = c(fixef(sim_lme_eig), sim_lme_eig$kin["h2"], logLik = logLik(sim_lme_eig)),
      lmer     = c(fixef(sim_lmer), h2 = {v <- as.data.frame(VarCorr(sim_lmer))$vcov; v[1] / sum(v)},
                   logLik = logLik(sim_lmer)),
      lmekin   = c(fixef(sim_lmekin), lmekin_h2(sim_lmekin)["h2"], logLik = sim_lmekin$loglik),
      eigen    = c(sim_eig$beta, h2 = sim_eig$h2, logLik = sim_eig$loglik))

########################## END ##########################
