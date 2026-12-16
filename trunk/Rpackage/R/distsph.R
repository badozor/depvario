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
dyn.load("distSphere.dll")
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
nb.select <- function(x,thrd=1){
  labels <- attributes(x)$Labels
  x <- as.matrix(x)
  mlig <- matrix(labels,nc=ncol(x),nr=nrow(x))
  mcol <- matrix(labels,nc=ncol(x),nr=nrow(x),byrow=TRUE)
  w <- as.data.frame(cbind(mcol[x<thrd & lower.tri(x)],mlig[x<thrd & lower.tri(x)]))
  names(w) <- c("nb1","nb2")
  return(w)
}


require(maptools)
dist2 <- dist.sph.cond(bob$Latitude,bob$Longitude,fac=as.factor(bob$basin.km2),labels=bob$Site.code)
mapcountry <- read.shape("H:\\EFIplus\\UpdateTableWorking2\\RSIGefi\\Countries.shp")
ploymap1 <- Map2lines(mapcountry)
plot(c(-10,30),c(37,70), asp=1, type='n', xlab="longitude (in dec. deg.)", ylab="latitude (in dec. deg.)",panel.first=c(grid()))
for (j in 1:length(ploymap1)) lines(ploymap1[[j]],col="brown",lwd=1)
points(tabmod[,c("Longitude","Latitude")],pch=20,cex=2,col="black")
points(tabmod[,c("Longitude","Latitude")][as.character(nb.select(dist2,5)[,1]),],pch=20,cex=1,col="red")
points(tabmod[,c("Longitude","Latitude")][as.character(nb.select(dist2,2)[,1]),],pch=20,cex=1,col="orange")
points(tabmod[,c("Longitude","Latitude")][as.character(nb.select(dist2,1)[,1]),],pch=20,cex=1,col="green")
legend(-10,70,legend=c("calibration sites","distNB: < 1 km ","distNB: 1 - 2 km","distNB: 2 - 5 km"),col=c("black","green","orange","red"),pch=20,pt.cex=c(2,1,1,1))



