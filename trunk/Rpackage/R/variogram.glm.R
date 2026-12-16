#' Variogram of the residuals of a generalized linear model
#'
#' Computes and plots the empirical semi-variogram of the deviance residuals
#' of a fitted `glm`, and fits an exponential variogram model by non-linear
#' least squares. Used to check whether the residuals are spatially
#' dependent.
#'
#' @param x a fitted model of class `glm`.
#' @param dis distances between the observations, an object of class `dist`
#'   (for instance `dist(coords)` or [dist.sph()]), with the observations in
#'   the same order as in `x`.
#' @param type type of residuals. Currently ignored: deviance residuals are
#'   always used by the `glm` method.
#' @param add.lowess logical; add a lowess smooth of the empirical
#'   semi-variances (red line).
#' @param exp.adj logical; fit and draw the exponential model (green line).
#' @param sub main title of the plot.
#' @param breaks break points of the distance classes, in the units of `dis`.
#'   By default, classes of width 5 starting at `min(dis)`.
#' @param xlim range of distances shown on the plot; also the range of the
#'   grid (step 1) used to compute the dependence distance.
#' @param verbose logical; print the `nls` summary, the dependence distance,
#'   the threshold and the sill.
#' @param gammatol fraction of the sill defining the dependence distance
#'   (default 0.9).
#' @param add.sd logical; draw a confidence band around the mean
#'   semi-variance of each class (grey).
#' @param level confidence level of that band (default 0.9).
#' @param start list of starting values `c0`, `c1` and `scal` for [nls()].
#'   Adapt them to the scale of the data.
#' @param subset indices of the **distance classes** (rows of the empirical
#'   variogram, not distances) used to fit the exponential model. The default,
#'   `2:(xlim[2] - 1)`, is expressed in distance units and often makes [nls()]
#'   fail: give it explicitly.
#' @param ... further graphical arguments passed to [plot()], such as `ylim`.
#'
#' @details
#' Each pair of observations \eqn{(i, j)} gives a half squared difference
#' \eqn{(x_i - x_j)^2 / 2}. Pairs are grouped into distance classes
#' (`breaks`), and the mean distance, mean semi-variance \eqn{\gamma(h)} and
#' number of pairs are computed for each class. The exponential model
#' \deqn{\gamma(h) = c_0 + c_1 (1 - \exp(-h / scal))}
#' is then fitted by [nls()] to the classes selected by `subset`: `c0` is the
#' nugget, `c0 + c1` the sill and `scal` the range parameter. The dependence
#' distance ("lag distance") is the smallest distance, on a grid of step 1,
#' at which the fitted model reaches `gammatol` times the sill.
#'
#' The confidence band is mean \eqn{\pm} t-quantile \eqn{\times} sd /
#' \eqn{\sqrt{n}} within each class. Pairs of a class share observations
#' and are not independent, so the band is optimistic: read it as an
#' indication of dispersion, not as a test.
#'
#' If [nls()] fails, the error is caught by [try()], its message printed, and
#' the empirical variogram is drawn without the fitted model.
#'
#' @return Called for its side effects: a plot and, when `verbose = TRUE`,
#'   printed results. Returns `NULL` invisibly.
#' @seealso [variogram()], [dist.sph()], [nls()]
#' @references
#' Cressie, N. (1993). *Statistics for Spatial Data*, revised edition. Wiley,
#' New York.
#'
#' Zuur, A. F., Ieno, E. N., Walker, N. J., Saveliev, A. A. and Smith, G. M.
#' (2009). *Mixed Effects Models and Extensions in Ecology with R*. Springer,
#' New York.
#' @examples
#' set.seed(1)
#' n <- 200
#' xy <- cbind(x = runif(n, 0, 100), y = runif(n, 0, 100))
#' dis <- dist(xy)
#' S <- 0.8 * exp(-as.matrix(dis) / 15)          # exponential covariance
#' z <- drop(t(chol(S)) %*% rnorm(n))
#' cov1 <- rnorm(n)
#' y <- 1 + 0.5 * cov1 + z + rnorm(n, sd = 0.3)
#' mod <- glm(y ~ cov1, family = gaussian)
#'
#' brk <- c(-0.01, seq(0, 100, by = 5))
#' variogram(mod, dis = dis, breaks = brk, xlim = c(0, 100),
#'           subset = 1:10,                       # classes 0-50
#'           start = list(c0 = 0.1, c1 = 0.7, scal = 15),
#'           ylim = c(0, 2.2))
#' @export
variogram.glm <-
function(x,dis,type="deviance",add.lowess=TRUE,exp.adj=TRUE,sub="Variogram",
  breaks=c(-0.01,seq(min(dis),max(dis),by=5)),xlim=c(min(dis),max(dis)),verbose=TRUE,
  gammatol=0.9,add.sd=TRUE,level=0.9,start=list(c0=0.01,c1=0.70,scal=15),
  subset= 2:c(xlim[2]-1),...){
  if(!inherits(x,"glm"))
    stop("non convenient argument")
  varexp <- function(h,c0,c1,scal)
          {f <- c0 + c1 * (1-exp(-h/scal))
           f[h==0] <- 0
           return(f)
           }
  try.test <- function(x) !inherits(x, "try-error")
  res1 <- residuals(x,type="deviance")
  z2 <- (dist(res1)**2)/2.
  distclas <- cut(dis,breaks=breaks)
  distvario1 <- tapply(dis,distclas,mean)
  vario1 <- tapply(z2,distclas,mean,na.rm=TRUE)
  nbcouples1 <- tapply(z2,distclas,length)
  vario1d <- cbind(vario1,distvario1,nbcouples1)
  vario1d <- na.omit(vario1d)
# graphique du variogramme experimental
  vario1dat <- as.data.frame(vario1d)
  varioajust1 <- try(nls(vario1 ~ varexp(distvario1,c0,c1,scal),data=vario1dat,
    start=start,subset=subset))
  if(try.test(varioajust1) & exp.adj){
    c0a <- coef(varioajust1)[1]
    c1a <- coef(varioajust1)[2]
    scala <- coef(varioajust1)[3]
    xx <- seq(0.01,xlim[2],1)
    vv <- varexp(seq(0.01,xlim[2],1),c0a,c1a,scala)
    g1a <-  c1a+c0a
    seuil1 <- gammatol*g1a
    lag1 <- sort(xx[vv >= seuil1])[1]
    }
# draw graphic
  plot(vario1d[1:nrow(vario1d),2:1],type="n",pch=20,cex=2,panel.first=c(grid()),xlim=xlim,xlab="Distance",ylab="Semivariance",...)
  if(add.sd){
    sdvario1 <- tapply(z2,distclas,sd,na.rm=TRUE)
    lwr <-  vario1-(sdvario1/sqrt(nbcouples1))*qt(1-(1-level)/2,nbcouples1-1)
    upr <-  vario1+(sdvario1/sqrt(nbcouples1))*qt(1-(1-level)/2,nbcouples1-1)
    polygon(cbind(c(distvario1,rev(distvario1)), c(lwr,rev(upr))), border = FALSE, col = grey(0.8))
    lines(distvario1,lwr,lty=2,col=grey(0.4))
    lines(distvario1,upr,lty=2,col=grey(0.4))
  }
  lines(vario1d[1:nrow(vario1d),2:1],type="b",pch=20,cex=2)
  if(add.lowess){
    w <- na.omit(data.frame(y=vario1d[1:nrow(vario1d),1],x=vario1d[1:nrow(vario1d),2]))
    lines(lowess(w$y~w$x),col="red",lwd=2)
  }
  if(verbose & try.test(varioajust1) & exp.adj){
    print(summary(varioajust1))
    cat("\nEstimated Lag distance: ",lag1,"\n",sep="")
    cat("Estimated Threshold: ",seuil1,"\n",sep="")
    cat("Theoretical gamma: ",g1a,"\n\n",sep="")
  }
  if(try.test(varioajust1) & exp.adj){
    lines(xx,vv,col="dark green",lwd=2)
    abline(h=c0a+c1a,lty=3,col="blue")
    abline(v=lag1,lty=3,col="blue")
    }
  title(sub)
}

