# TestForGee-v3.R: review and port to R 4.6.2 (2026-12-23)

Developed with AI assistance (Claude, Anthropic) and actively reviewed by Pierre Bady.

The original 2012 script is kept as `TestForGee-v0_2012.R`.

## Tested

The script was run end to end on R 4.6.2 (2026-10-29) with mock data built by
`mock_data_TestForGee-v1.R`: 302 phenotyped people in 60 families, 5 SNPs dropped
through the pedigree. Package versions: coxme 2.2.22, kinship2 1.9.6.2,
nlme 3.1.170, lme4 2.0.6, gee 4.13.30, Matrix 1.7.5, pedigreemm 0.3-5,
hglm 2.2-1. pedigreemm, hglm and hglm.data were installed from source from
the read-only CRAN mirror on GitHub (github.com/cran), because CRAN itself is
blocked here. The full output is in
`TestForGee-v3_mock_run_R4.6.2.log`. Run time is about 11 s.

On the mock data, the ML fits agree; hglm, which is not an ML fit, differs (table printed by part 5 of the script):

| Fit | SNP effect | SE | h2 | ML logLik |
|---|---|---|---|---|
| lmekin | 0.8351 | 0.5355 | 0.2304 | -964.4271 |
| lme, Cholesky factor | 0.8353 | 0.5417 | 0.2300 | -964.4271 |
| lme, eigen factor | 0.8353 | 0.5417 | 0.2300 | -964.4271 |
| lmer_kin | 0.8353 | 0.5354 | 0.2300 | -964.4271 |
| glmmPQL | 0.8353 | 0.5417 | 0.2300 | none (NA) |
| eigen-decomposition fit | 0.8353 | 0.5354 | 0.2300 | -964.4271 |
| pedigreemm | 0.8353 | 0.5354 | 0.2300 | -964.4271 |
| hglm (h-likelihood) | 0.8229 | 0.5447 | 0.2481 | none (NA) |

glmmPQL has no likelihood, so it cannot be used for an LR test. The nlme SEs
(lme, glmmPQL) are 1.2 % larger, which matches the factor sqrt(n / (n - p)) =
sqrt(302 / 295).

The relationship matrix that pedigreemm builds from the pedigree equals
2 x kinship2::kinship exactly (largest difference 0).

hglm estimates the variances by h-likelihood, which is close to REML and not
ML: REML lme gives h2 = 0.2393 on the same data. With its default `conv = 1e-6`,
hglm stopped after 4 iterations, reported "converged" and gave h2 = 0.331
and a SNP effect of 0.762. The script now uses `conv = 1e-8, maxit = 500`
(22 iterations).

Not tested:
- the real data (phenomodel, snptab29, kmat0 and famstruc were not provided);
- snpStats, which is not yet built for R 4.6. Its SnpMatrix and IBS lines were
  checked separately on R 4.5.3.

## Errors fixed

| 2012 code | Problem | Fix |
|---|---|---|
| `kinship:::lmekin`, `makekinship` | The `kinship` package is archived. | `coxme::lmekin`, `kinship2::kinship` |
| `varlist = kmat0` | With a plain matrix, lmekin matches subjects by sorted position, not by id. Ids such as "1", "10", "100" then give a wrong fit without any warning. | The kinship is passed as a sparse `Matrix` with dimnames (`as_kin_Matrix`). |
| `lme(..., random = ~1\|uid, correlation = corSymm)` | With one record per person, the random intercept is confounded with the residual. | Removed. The Z = L model is kept. |
| `lme2 <- lme(..., data = auxi2)` (line 62) | `auxi2` was used before it was created. | Removed. |
| `lmermat`, `lmer_finalize2`, `pedigreemm2`, `relfactor`, `relfactor2` | These rely on lme4 < 1.0 internals (`FL`, `mer`, `lmer_finalize`) that no longer exist. `relfactor2` was never defined. | Replaced by `lmer_kin()`, built on the lme4 modular API (`lFormula`, `mkLmerDevfun`). |
| `lmer(... + (1\|all))` | A grouping factor with a single level cannot be fitted. | `lmer_kin(... + (1\|uid))` |
| `pedigreemm(...)` | Parents were not ordered before their offspring, and `sexn` was undefined. | `editPed()` with lmer control checks relaxed (optional block). |
| `gee(id = rep(1, n), R = 2*kmat0)` | With a single cluster the robust SE is 0 (2.9e-14 on the mock data). R is not a correlation matrix when there is inbreeding. | GEE is clustered by family (exchangeable and independence). The single-cluster fit is kept as a demonstration, with `cov2cor`. |
| `compar2.gee`, `bootcoef`, `LRtest` | These functions are undefined. | Removed. Replaced by `boot_family` and `lrt_lmekin`. |
| `polygenic_hglm` (GenABEL) | It was used before its definition. GenABEL is archived. | `hglm::hglm` with Z = L and a tighter convergence criterion. |
| `geewald.btest` | It permuted individuals, which breaks the family structure, so the test is invalid. It also had the typo `top(` and called an undefined `outcome()`. | Replaced by a parametric bootstrap LRT under the null LMM (`pboot_lrt`) and a gene-dropping test (`gene_drop`, `genedrop_test`). |
| GEE bootstrap | Individuals were resampled. | Whole families are resampled (`boot_family`). |
| `na.omit` on 15 columns | People with missing values in variables that are not in the model were dropped. | `na.omit` uses only the model variables. |
| `poly(age, 2)` | The basis was recomputed on each subset or bootstrap sample, so the coefficients could not be compared. | The basis is computed once (`age1`, `age2`). |
| IBS: `ibsDist` passed to `svd` | A distance was used as if it were a similarity. `snptab` was undefined. | Similarity = 1 − distance, factorised by eigen-decomposition. A GRM option was added. |
| Bivariate `lme` | There were 4n random effects for 2n records, which lme refuses. `chol(KGE)` was not transposed. The `random` list had two elements with the same name. | lme4 `(0 + trait \| uid)` on L (genetic covariance Σ_G ⊗ A) plus `(0 + trait \| uidE)`. |
| Simulation: `mvrnorm(100, 0, mat1*sqrt(10))` then `Z %*% U` | This summed 100 draws, so the variance was 100·√10·A instead of 10·A. | One draw: `L %*% rnorm(n) * sqrt(10)`. |
| Warton & Hui glmer bootstrap; Huber course example | Unrelated code that used undefined objects (`dataset`, `z`, `m`). | Removed. |

## Added

- v2: a comparison table of the fitting routes (part 5).
- v3: pedigreemm and hglm rows in that table; hglm convergence criterion tightened.

- `lmm_eig()`: a fast ML fit of the polygenic LMM through the eigen-decomposition of A. It reproduces lme and lmekin, and the bootstrap and gene-dropping tests use it.
- Part 8 checks on simulated data that the five fitting routes agree.
