# ==============================================================================
# Title: Empty R Script
# Description: Empty R Script
# Author: Pierre BADY <pierre.bady@free.fr>
# Date: 01/12/09 21:50:18
# Revision: 01/12/09 21:50:18
# Version: 0.1
# Comments: RAS
# License: GPL version 2 or newer
# Copyright (C) 2008  Pierre BADY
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
# ==============================================================================

###################
# calcul des distances sphériques
#' Great-circle distances between geographical sites
#'
#' Computes the distances along the surface of a sphere between sites given
#' by their latitude and longitude, using the spherical law of cosines.
#'
#' @param lat,long latitudes and longitudes of the sites, in decimal degrees
#'   (or in radians if `conv = FALSE`). Same length.
#' @param conv logical; convert `lat` and `long` from degrees to radians.
#' @param R radius of the sphere. The default, 6378.137, is the equatorial
#'   radius of the Earth (WGS 84) in km, so distances are in km.
#' @param labels optional labels of the sites, stored as the `Labels`
#'   attribute of the result (needed by [nb.select()]).
#'
#' @details
#' The distance between sites \eqn{i} and \eqn{j} is
#' \deqn{d_{ij} = R \arccos(\cos\phi_i \cos\phi_j \cos(\lambda_j - \lambda_i) +
#'   \sin\phi_i \sin\phi_j)}{d = R acos(cos(lat_i) cos(lat_j) cos(long_j - long_i) + sin(lat_i) sin(lat_j))}
#' computed by the C routine `distSphere`. The law of cosines loses precision
#' for very close sites (a few metres): two identical sites can get a tiny
#' non-zero distance, or `NaN` if rounding pushes the argument of `acos`
#' above 1.
#'
#' @return An object of class `dist` (lower triangle, by columns), usable with
#'   [as.matrix()] or as the `dis` argument of [variogram()].
#' @seealso [dist.sph.cond()], [nb.select()], [variogram()]
#' @examples
#' lat  <- c(48.8566, 45.7640, 43.2965)
#' long <- c(2.3522, 4.8357, 5.3698)
#' d <- dist.sph(lat, long, labels = c("Paris", "Lyon", "Marseille"))
#' round(d, 2)    # Paris-Lyon: 391.94 km
#' @export
dist.sph <- function(lat,long,conv=TRUE,R=6378.137,labels=NULL){
  if (length(lat) != length(long))
    stop("Non convenient tabnames length")
  if(conv){
    long <- pi*long/180
    lat <- pi*lat/180
    }
  n <- length(lat)
  res <- matrix(0,n*(n-1)/2,1)
  w <- .C("distSphere",as.integer(n),as.double(lat),as.double(long),as.double(res),as.double(R))[[4]]
  attributes(w) <- NULL
  attr(w, "Labels") <- labels
  attr(w, "Size") <- n
  attr(w, "Diag") <- FALSE
  attr(w, "Upper") <- FALSE
  attr(w, "call") <- match.call()
  class(w) <- "dist"
  return(w)
}
#' Great-circle distances within groups of sites
#'
#' Same as [dist.sph()], but only pairs of sites belonging to the same group
#' get their great-circle distance. Pairs of sites in different groups get
#' the conventional distance \eqn{10^{20}}, so that they are never
#' neighbours.
#'
#' @inheritParams dist.sph
#' @param fac a factor (or integer vector) giving the group of each site, for
#'   instance the river basin of each station.
#'
#' @details
#' Computed by the C routine `distSphereCond`. Consequences of the
#' \eqn{10^{20}} convention:
#' * [nb.select()] never returns pairs of sites from different groups;
#' * with [variogram()], `breaks` and `xlim` must be given explicitly (the
#'   defaults, computed on `max(dis)`, are unusable); pairs of different
#'   groups then fall outside the classes and are ignored, giving a
#'   within-group variogram;
#' * missing values of `fac` are all coded by the same integer, so sites with
#'   a missing group are treated as one group: remove them first.
#'
#' @return An object of class `dist`.
#' @seealso [dist.sph()], [nb.select()]
#' @examples
#' lat  <- c(48.8566, 45.7640, 43.2965)
#' long <- c(2.3522, 4.8357, 5.3698)
#' dist.sph.cond(lat, long, fac = factor(c("A", "A", "B")),
#'               labels = c("Paris", "Lyon", "Marseille"))
#' @export
dist.sph.cond <- function(lat,long,fac,conv=TRUE,R=6378.137,labels=NULL){
  if (length(lat) != length(long))
    stop("Non convenient tabnames length")
  if(conv){
    long <- pi*long/180
    lat <- pi*lat/180
    }
  n <- length(lat)
  res <- matrix(0,n*(n-1)/2,1)
  w <- .C("distSphereCond",as.integer(n),as.double(lat),as.double(long),as.integer(fac),as.double(res),as.double(R))[[5]]
  attributes(w) <- NULL
  attr(w, "Labels") <- labels
  attr(w, "Size") <- n
  attr(w, "Diag") <- FALSE
  attr(w, "Upper") <- FALSE
  attr(w, "call") <- match.call()
  class(w) <- "dist"
  return(w)
}
#' Select pairs of neighbouring sites
#'
#' Lists the pairs of sites whose distance is strictly below a threshold.
#'
#' @param x a labelled `dist` object, typically from [dist.sph()] or
#'   [dist.sph.cond()] with `labels` given. The function fails if the
#'   `Labels` attribute is missing.
#' @param thrd distance threshold, in the units of `x` (km for [dist.sph()]).
#'
#' @return A data frame with columns `nb1` and `nb2`, the labels of the two
#'   sites of each pair (each pair listed once).
#' @seealso [dist.sph()], [dist.sph.cond()]
#' @examples
#' lat  <- c(48.8566, 45.7640, 43.2965)
#' long <- c(2.3522, 4.8357, 5.3698)
#' d <- dist.sph(lat, long, labels = c("Paris", "Lyon", "Marseille"))
#' nb.select(d, thrd = 400)    # Paris-Lyon and Lyon-Marseille
#' @export
nb.select <- function(x,thrd=1){
  labels <- attributes(x)$Labels
  x <- as.matrix(x)
  mlig <- matrix(labels,nc=ncol(x),nr=nrow(x))
  mcol <- matrix(labels,nc=ncol(x),nr=nrow(x),byrow=TRUE)
  w <- as.data.frame(cbind(mcol[x<thrd & lower.tri(x)],mlig[x<thrd & lower.tri(x)]))
  names(w) <- c("nb1","nb2")
  return(w)
}
