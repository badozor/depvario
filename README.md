# depvario <img src="logo/depvario_hex.png" align="right" width="130" alt="depvario logo"/>

**depvario** is an R package for the analysis and modelling of the spatial and temporal dependence of structured data. It provides:

- **Residual variograms**: `variogram()` computes and plots the empirical semi-variogram of the deviance residuals of a fitted `glm` (`variogram.glm()`) or of any numeric vector (`variogram.default()`), and fits an exponential variogram model by non-linear least squares. Use it to check whether the residuals of a model are spatially dependent.
- **Great-circle distances**: `dist.sph()` computes the distances (in km) between sites given by latitude and longitude. `dist.sph.cond()` does the same, but only within groups of sites, such as river basins. Both are implemented in C.
- **Neighbourhoods**: `nb.select()` lists the pairs of sites that are closer than a threshold.

> **Status:** early development (version 0.1.0). The API may change.

## Installation

The package sources are in the `trunk/Rpackage` folder of this repository. A C compiler is needed: Rtools on Windows, Xcode command line tools on macOS.

```r
# install.packages("remotes")
remotes::install_github("badozor/depvario", subdir = "trunk/Rpackage")
```

## Quick start

### Variogram of model residuals

```r
library(depvario)

# simulated data: 200 sites with an exponential spatial structure
set.seed(1)
n  <- 200
xy <- cbind(x = runif(n, 0, 100), y = runif(n, 0, 100))
dis <- dist(xy)
z  <- drop(t(chol(0.8 * exp(-as.matrix(dis) / 15))) %*% rnorm(n))
cov1 <- rnorm(n)
y  <- 1 + 0.5 * cov1 + z + rnorm(n, sd = 0.3)

mod <- glm(y ~ cov1, family = gaussian)

variogram(mod, dis = dis,
          breaks = c(-0.01, seq(0, 100, by = 5)),   # distance classes of width 5
          xlim   = c(0, 100),
          subset = 1:10,                            # fit the model on classes 0-50
          start  = list(c0 = 0.1, c1 = 0.7, scal = 15))
```

The plot shows the mean semi-variance in each distance class with a confidence band, a lowess smooth and the fitted exponential model. The console shows the fitted nugget (`c0`), partial sill (`c1`) and range parameter (`scal`), and the distance at which the model reaches 90 % of the sill.

**Tips**

- Always set `subset`. It selects the distance classes (rows of the empirical variogram) used for the fit, not distances.
- Adapt `start` to the scale of your residuals.
- Give `breaks` in the units of `dis`: km with `dist.sph()`, degrees with `dist()` on raw coordinates.

### Distances between sites

```r
lat  <- c(48.8566, 45.7640, 43.2965)
long <- c(2.3522, 4.8357, 5.3698)
d <- dist.sph(lat, long, labels = c("Paris", "Lyon", "Marseille"))
round(d, 2)            # Paris-Lyon: 391.94 km

nb.select(d, thrd = 400)   # pairs of sites closer than 400 km

# distances within groups only: pairs from different groups get 1e20
dist.sph.cond(lat, long, fac = factor(c("A", "A", "B")),
              labels = c("Paris", "Lyon", "Marseille"))
```

### Typical workflow

1. Fit a model (`glm`) to site data.
2. Compute the distances between sites with `dist.sph()`.
3. Check the residuals with `variogram()`.
4. If the residuals are spatially dependent, model the dependence (GEE, mixed model with a spatial random effect, BYM model). Alternatively, use `nb.select()` to drop or group neighbouring sites.


## Future development

The `trunk/development` folder holds scripts that are not yet part of the package. They prepare extensions to the modelling of structured data:

- **Spatial dependence in the model**: GEE, mixed models with a spatial random effect, BYM models.
- **Kinship models**: regression on family data, where the relatedness of individuals enters a polygenic mixed model through the kinship matrix. `TestForGee-v3.R` tests one SNP with lmekin (coxme), lme, lmer, pedigreemm, hglm and GEE, and runs on R 4.6.2. `CHANGES_TestForGee-v3.md` lists what changed since the 2012 version (`TestForGee-v0_2012.R`) and what was tested. `mock_data_TestForGee-v1.R` builds mock data to run the script.

These scripts are work in progress: their code may change before it moves into the package.

## Documentation

Each function has a help page, for example `?variogram.glm` and `?dist.sph`. Run `help(package = "depvario")` for the full list.

## References

Spatial dependence

- Besag, J., York, J. and Mollié, A. (1991). Bayesian image restoration, with two applications in spatial statistics. *Annals of the Institute of Statistical Mathematics* 43(1), 1–20. <https://doi.org/10.1007/BF00116466>
- Cressie, N. (1993). *Statistics for Spatial Data*, revised edition. Wiley, New York.
- Zuur, A. F., Ieno, E. N., Walker, N. J., Saveliev, A. A. and Smith, G. M. (2009). *Mixed Effects Models and Extensions in Ecology with R*. Springer, New York.

GEE and mixed models

- Bates, D., Mächler, M., Bolker, B. and Walker, S. (2015). Fitting linear mixed-effects models using lme4. *Journal of Statistical Software* 67(1). <https://doi.org/10.18637/jss.v067.i01>
- Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in generalized linear mixed models. *Journal of the American Statistical Association* 88(421), 9–25. <https://doi.org/10.1080/01621459.1993.10594284>
- Lee, Y. and Nelder, J. A. (1996). Hierarchical generalized linear models. *Journal of the Royal Statistical Society, Series B* 58(4), 619–656. <https://doi.org/10.1111/j.2517-6161.1996.tb02105.x>
- Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using generalized linear models. *Biometrika* 73(1), 13–22. <https://doi.org/10.1093/biomet/73.1.13>
- Mancl, L. A. and DeRouen, T. A. (2001). A covariance estimator for GEE with improved small-sample properties. *Biometrics* 57(1), 126–134. <https://doi.org/10.1111/j.0006-341X.2001.00126.x>

Kinship models

- Henderson, C. R. (1976). A simple method for computing the inverse of a numerator relationship matrix used in prediction of breeding values. *Biometrics* 32(1). <https://doi.org/10.2307/2529339>
- Rönnegård, L., Shen, X. and Alam, M. (2010). hglm: a package for fitting hierarchical generalized linear models. *The R Journal* 2(2). <https://doi.org/10.32614/RJ-2010-009>
- Therneau, T. M. The lmekin function. Vignette of the R package coxme.
- Vazquez, A. I., Bates, D. M., Rosa, G. J. M., Gianola, D. and Weigel, K. A. (2010). Technical note: an R package for fitting generalized linear mixed models in animal breeding. *Journal of Animal Science* 88(2), 497–504. <https://doi.org/10.2527/jas.2009-1952>

## License

GPL (>= 3). Author and maintainer: Pierre Bady.

Developed with AI assistance (Claude, Anthropic) and actively reviewed by Pierre Bady.

Bug reports: <https://github.com/badozor/depvario/issues>
