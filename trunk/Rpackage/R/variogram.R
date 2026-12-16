#' Empirical variogram with exponential model fit
#'
#' Generic function computing and plotting an empirical semi-variogram, for
#' example to check whether the residuals of a regression model are spatially
#' (or temporally) dependent. See [variogram.glm()] and [variogram.default()]
#' for the available methods.
#'
#' @param x an object for which a variogram is wanted: a fitted `glm` or a
#'   numeric vector.
#' @param ... arguments passed to the methods.
#' @return See the methods.
#' @seealso [variogram.glm()], [variogram.default()], [dist.sph()]
#' @export
`variogram` <-
		function (x, ...) 
{
	UseMethod("variogram")
}
