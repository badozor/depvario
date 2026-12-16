# Exemple d'utilisation de dist.sph.cond() et nb.select() (script d'analyse EFI+).
# Déplacé depuis R/distsph.R : il était exécuté au chargement du package.
# Nécessite les objets 'bob' et 'tabmod', la couche Countries.shp et le package
# maptools (retiré du CRAN en 2023) : à adapter avant usage.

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



