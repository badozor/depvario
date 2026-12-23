# ==============================================================================
# Title: TestForGee.R
# Description:
# Author:  Pierre Bady <pierre.bady@unil.ch>
# Date : 
# Version: 
# Revision: Jun 26, 2012 10:16:38 AM
# Comments: RAS
# License: GPL version 2 or newer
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
# ==============================================================================

#------------------------------------
# test avec les GEE
# 2011-10-31 by pbady
#------------------------------------

#####
#require(coxme)
#require(kinship2)
require(kinship)
require(snpStats)

#### test ####

auxi <- phenomodel[,c("sex","age","uid","famcode","IDgeno","father","mother","bmico","alcohol","smoking","nau24c","ku24c","pc1","pc2","bmi")]
auxi$y <- phenomodel[,"dbp24co"]
auxi$snp <- as(snptab29[,colnames(snptab29)[3]],"numeric")	
auxi <- na.omit(auxi)
auxi$famcode <- (as.character(auxi$famcode))
auxi$IDgeno <- (as.character(auxi$IDgeno))
auxi$father <- (as.character(auxi$father))
auxi$mother <- (as.character(auxi$mother))			

auxi <- na.omit(auxi)
rownames(auxi) <- auxi$uid

lmekin1 <-kinship:::lmekin(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi, random = ~1|as.character(uid),varlist=kmat0)

# quasi-equivalent avec lme
require(nlme)
wcor0 <- diag(rep(1,nrow(auxi)))
wcor1 <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
uid <- as.matrix(as.factor(auxi$uid))
colnames(uid)<- "uid"
rownames(uid) <- rownames(auxi)
ccor1 <- Initialize(corSymm(wcor1[lower.tri(wcor1)],fixed=TRUE),data=uid)
lme1 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi, random = ~1|uid,correlation=ccor1,method="ML")
lmekin1
summary(lme1)$tTable

lme2 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random = ~1|all,correlation=ccor1,method="ML")


# plot kinship representation
# library(kinship2)
# famstruc$sexn <- c(1,2)[match(famstruc$sexnum,c("M","F"))]
# famstruc$id <- famstruc$uid
# rownames(famstruc)<- famstruc$id
# ped2 <- kinship2:::pedigree(famstruc$uid,famstruc$father, famstruc$mother,famstruc$sexn)
# plot(ped2,cex=0.5,width=4,symbolsize=2,col=c("red","green2")[match(ped2$sex,c("male","female"))])
# title("Seychelles' family dataset")

# avec lme4
library(pedigreemm)
famstruc[unique(c(auxi$uid,auxi$father, auxi$mother)),]
ped1 <- kinship:::pedigree(famstruc$uid,famstruc$father, famstruc$mother,famstruc$sexn)
ordped1 <- order(ped1$depth)
ped3 <- pedigreemm:::pedigree(ped1$dadid[ordped1], ped1$momid[ordped1],ped1$id[ordped1])

# problème with father and mother ???
# pdg1 <- pedigreemm(y ~ sex + poly(age,2) + pc1 + bmico + snp + (1|id),data=auxi, pedigree=list(id=ped3))

#### ça marche!!! :) ####
require(gee)
require(ape)
wcor1 <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
wcor0 <- diag(rep(1,nrow(auxi)))
gee0 <- gee(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi,id=rep(1,nrow(auxi)),family=gaussian,corstr="fixed",R=wcor0)
gee1 <- gee(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi,id=rep(1,nrow(auxi)),family=gaussian,corstr="fixed",R=wcor1)
gee3 <- gee(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi,id=rep(1,nrow(auxi)),family=gaussian,corstr="independence")
gee2 <- compar2.gee(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi,family=gaussian,R=wcor1)
glm3 <- glm(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi)

# avec correlation kinship
coef(gee2)
coef(gee1)
# independent
coef(gee0)
coef(gee3)
coef(glm3)

# test avec polygenic_hglm
require(GenABEL)
auxi$id <- rownames(auxi)
hglm1 <- polygenic_hglm(y ~ sex + poly(age,2) + pc1 + bmico + snp,kinship.matrix=wcor1/2,data=auxi)



# test
lmekin1 <-kinship:::lmekin(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi, random = ~1|as.character(uid),varlist=kmat0)

require(nlme)
wcor1 <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
mat1 <- wcor1
s <- svd(mat1)
L <- s$u%*%diag(sqrt(s$d))

dfL <- as.data.frame(L)
rownames(dfL) <- rownames(wcor1)
colnames(dfL) <- paste("Z",1:ncol(dfL),sep="")
auxi2 <- cbind(auxi,dfL)

random1 <- as.formula(paste("~-1+",paste(colnames(dfL),collapse="+"),sep=""))
#lme2 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random =list(uid=pdIdent(random1)),method="ML")
#lme3 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random =list(uid=pdIdent(random1)),method="REML")

auxi2$all <-rep(1,nrow(auxi2))
lme4 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random =list(all=pdIdent(random1)),method="ML")
#lme4b <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random =list(all=pdIdent(random1)),method="REML")

mat1 <- wcor1
chol1 <- t(chol(mat1))
dfL <- as.data.frame(chol1)
rownames(dfL) <- rownames(wcor1)
colnames(dfL) <- paste("Z",1:ncol(dfL),sep="")
auxi2 <- cbind(auxi,dfL)
auxi2$all <-rep(1,nrow(auxi2))
random1 <- as.formula(paste("~-1+",paste(colnames(dfL),collapse="+"),sep=""))
lme8 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random =list(all=pdIdent(random1)),method="ML")



require(MASS)
pql1 <- glmmPQL(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi2, random =list(all=pdIdent(random1)),family=gaussian)

#### test avec lme4 ####
library(lme4)
lmer4 <-lmer(y ~ sex + poly(age,2) + pc1 + bmico + snp +  (1|all), data = auxi2)
summary(lmer4) 




lmermat <- function (formula, data, family = NULL, REML = TRUE, mat = list(), 
    control = list(), start = NULL, verbose = FALSE, subset, 
    weights, na.action, offset, contrasts = NULL, model = TRUE, 
    x = TRUE, ...) 
{
    mc <- match.call()
    lmerc <- mc
    lmerc[[1]] <- as.name("lmer")
    lmerc$mat <- NULL
    lmerc$doFit <- FALSE
    lmf <- eval(lmerc, parent.frame())
    relfac <- mat
    pnms <- names(mat)
    stopifnot(all(pnms %in% names(lmf$FL$fl)))
    asgn <- attr(lmf$FL$fl, "assign")
    for (i in seq_along(mat)) {
        tn <- which(match(pnms[i], names(lmf$FL$fl)) == asgn)
        if (length(tn) > 1) 
            stop("a mat factor must be associated with only one r.e. term")
        Zt <- lmf$FL$trms[[tn]]$Zt
        relfac[[i]] <- matfactor(mat[[i]])
        lmf$FL$trms[[tn]]$Zt <- lmf$FL$trms[[tn]]$A <- t(t(relfac[[i]]) %*% t(Zt))

    }
    ans <- do.call(if (!is.null(lmf$glmFit)) 
        lme4:::glmer_finalize
    else lme4:::lmer_finalize, lmf)
    ans <- new("pedigreemm", relfac = mat, ans)
    ans@call <- match.call()
    ans
}
matfactor <- function (mat) 
{
    chol(Matrix(mat))
}
lmermat2 <- function (formula, data, family = NULL, REML = TRUE, mat = list(), 
    control = list(), start = NULL, verbose = FALSE, subset, 
    weights, na.action, offset, contrasts = NULL, model = TRUE, 
    x = TRUE, ...) 
{
    mc <- match.call()
    lmerc <- mc
    lmerc[[1]] <- as.name("lmer")
    lmerc$mat <- NULL
    lmerc$doFit <- FALSE
    lmf <- eval(lmerc, parent.frame())
    relfac <- mat
    pnms <- names(mat)
    stopifnot(all(pnms %in% names(lmf$FL$fl)))
    asgn <- attr(lmf$FL$fl, "assign")
    for (i in seq_along(mat)) {
        tn <- which(match(pnms[i], names(lmf$FL$fl)) == asgn)
        if (length(tn) > 1) 
            stop("a mat factor must be associated with only one r.e. term")
        Zt <- lmf$FL$trms[[tn]]$Zt
        relfac[[i]] <- matfactor(mat[[i]])
        lmf$FL$trms[[tn]]$Zt <- lmf$FL$trms[[tn]]$A <- t(t(relfac[[i]]) %*% t(Zt))

    }
    ans <- do.call(if (!is.null(lmf$glmFit)) 
        lme4:::glmer_finalize
    else lme4:::lmer_finalize, lmf)
    ans <- new("pedigreemm", relfac = mat, ans)
    ans@call <- match.call()
    ans
}
lmer4mat <-lmermat(y ~ sex + poly(age,2) + pc1 + bmico + snp + (1|all), data = auxi2,mat=list(all=mat1))

lmer_finalize2 <- function (fr, FL, start, REML, verbose) 
{
    Y <- as.double(fr$Y)
    if (is.list(start) && all(sort(names(start)) == sort(names(FL)))) 
        start <- list(ST = start)
    if (is.numeric(start)) 
        start <- list(STpars = start)
    dm <- mkZt(FL, start[["ST"]])
#    if (!(length(levels(dm$flist[[1]])) < length(Y))) 
#        stop(paste("Number of levels of a grouping factor for the random effects", 
#            "must be less than the number of observations", sep = "\n"))
    dm$dd["REML"] <- as.logical(REML)
    dm$dd["verb"] <- as.integer(verbose)
    swts <- sqrt(unname(fr$wts))
    p <- dm$dd[["p"]]
    n <- length(Y)
    ans <- new(Class = "mer", env = new.env(), nlmodel = (~I(x))[[2]], 
        frame = fr$mf, call = call("foo"), flist = dm$flist, 
        X = fr$X, Zt = dm$Zt, pWt = unname(fr$wts), offset = unname(fr$off), 
        y = unname(Y), Gp = unname(dm$Gp), dims = dm$dd, ST = dm$ST, 
        A = dm$A, Cm = dm$Cm, Cx = if (length(swts)) 
            (dm$A)@x
        else numeric(0), L = dm$L, deviance = dm$dev, fixef = fr$fixef, 
        ranef = numeric(dm$dd[["q"]]), u = numeric(dm$dd[["q"]]), 
        eta = numeric(n), mu = numeric(n), resid = numeric(n), 
        sqrtrWt = swts, sqrtXWt = as.matrix(swts), RZX = matrix(0, 
            dm$dd[["q"]], p), RX = matrix(0, p, p))
    if (!is.null(stp <- start$STpars) && is.numeric(stp)) {
        STp <- .Call(mer_ST_getPars, ans)
        if (length(STp) == length(stp)) 
            .Call(mer_ST_setPars, ans, stp)
    }
    mer_finalize(ans)
}

pedigreemm2 <- function (formula, data, family = NULL,  pedigree = list(), REML=TRUE,
    control = list(), start = NULL, verbose = FALSE, subset, 
    weights, na.action, offset, contrasts = NULL, model = TRUE, 
    x = TRUE, ...) 
{
    mc <- match.call()
    lmerc <- mc
    lmerc[[1]] <- as.name("lmer")
    lmerc$pedigree <- NULL
    if (!length(pedigree)) 
        return(eval.parent(lmerc))
    stopifnot(is.list(pedigree), length(names(pedigree)) == length(pedigree), 
        all(sapply(pedigree, is, class2 = "pedigree")))
    lmerc$doFit <- FALSE
    lmf <- eval(lmerc, parent.frame())
    relfac <- pedigree
    pnms <- names(pedigree)
    stopifnot(all(pnms %in% names(lmf$FL$fl)))
    asgn <- attr(lmf$FL$fl, "assign")
    for (i in seq_along(pedigree)) {
        tn <- which(match(pnms[i], names(lmf$FL$fl)) == asgn)
        if (length(tn) > 1) 
            stop("a pedigree factor must be associated with only one r.e. term")
        Zt <- lmf$FL$trms[[tn]]$Zt
	print(head(rownames(Zt)))
        relfac[[i]] <- relfactor(pedigree[[i]], rownames(Zt))
        lmf$FL$trms[[tn]]$Zt <- lmf$FL$trms[[tn]]$A <- relfac[[i]] %*% 
            Zt
    }
    ans <- do.call(if (!is.null(lmf$glmFit)) 
        lme4:::glmer_finalize
    else lmer_finalize2, lmf)
    ans <- new("pedigreemm", relfac = relfac, ans)
    ans@call <- match.call()
    ans
}
pedmm1 <- pedigreemm(y ~ sex + poly(age,2) + pc1 + bmico + snp + (1|all), data = auxi2,pedigree=list(all=ped3),REML=FALSE)
pedmm2 <- pedigreemm2(y ~ sex + poly(age,2) + pc1 + bmico + snp + (1|all), data = auxi2,pedigree=list(all=ped3),REML=FALSE)
pedmm3 <- pedigreemm2(y ~ sex + poly(age,2) + pc1 + bmico + snp + (1|uid), data = auxi2,pedigree=list(uid=ped3),REML=FALSE)



#####
relfactor <- function (ped, labs) 
{
    stopifnot(is(ped, "pedigree"))
    if (missing(labs)) 
        return(Diagonal(x = sqrt(Dmat(ped))) %*% solve(t(as(ped, 
            "sparseMatrix"))))
    labs <- factor(labs)
    stopifnot(all(labs %in% ped@label))
    rect <- Diagonal(x = sqrt(Dmat(ped))) %*% solve(t(as(ped, 
        "sparseMatrix")), Matrix:::fac2sparse(factor(labs, levels = ped@label), 
        drop = FALSE))
    chol(crossprod(rect))
}
Lped1 <- relfactor2(ped3,labs=rownames(mat1))



# => bofff :/


### verification du test de LR
lme0 <- lme(y ~ sex + poly(age,2) + pc1 + bmico ,data=auxi2, random =list(all=pdIdent(random1)),method="ML")
anova(lme0,lme4)
LRtest(update(lmekin1,fixed.=.~.-snp,data=auxi,varlist=kmat0),lmekin1)

##### IBS distance
ibs <- ibsCount(snptab)
distance <- ibsDist(ibs)
mat1 <- as.matrix(distance)
rownames(mat1) <- substring(rownames(mat1),2,nchar(rownames(mat1)))
colnames(mat1) <- rownames(mat1)
mat1 <- mat1[rownames(auxi),rownames(auxi)]
dim(auxi)
dim(mat1)
s <- svd(mat1)
L <- s$u%*%diag(sqrt(s$d))

dfL <- as.data.frame(L)
rownames(dfL) <- rownames(auxi)
colnames(dfL) <- paste("Z",1:ncol(dfL),sep="")
auxi3 <- cbind(auxi,dfL)

random3 <- as.formula(paste("~-1+",paste(colnames(dfL),collapse="+"),sep=""))
auxi3$all <-rep(1,nrow(auxi3))
lme5 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp,data=auxi3, random =list(all=pdIdent(random3)),method="ML")

require(GenABEL)
auxi$id <- rownames(auxi)
hglm7 <- polygenic_hglm(y ~ sex + poly(age,2) + pc1 + bmico + snp,kinship.matrix=mat1/2,data=auxi)
hglm7$esth2










############################################################
bgee1 <- bootcoef(gee1,data=auxi, R=200)
sd1 <- apply(bgee1$t, 2, sd)
data.frame(t0=bgee1$t0,se=sd1,w=(bgee1$t0/sd1)**2,pw=1-pchisq((bgee1$t0/sd1)**2,df=1))



###############################################################
simparam <- function(object, num = NULL, bootstrap = FALSE){
	if (!bootstrap) {
		res <- mvrnorm(num, mu=coef(object), Sigma=vcov(object))
	}
	else {
		res <- coef(object)
	}
	res
}



####
## boot.glmm.R: R code for estimating P-values by applying the bootstrap to a GLMM likelihood ratio statistic.

## David I. Warton and Francis K. C. Hui
## School of Mathematics and Statistics
## The University of New South Wales
## Last modified: 27/7/10

## This code could be modified to calculate any other statistic by modifying the definition of “p.obs” (the observed P-value) and “ps[i]” (the P-value for the ith resample) – the key point is that the same code needs to be used to calculate each, except “p.obs” uses the original dataset (“dataset”), and “ps[i]” uses the resampled dataset (“data.i”).

## The code has been written so that it can be applied to data with the same structure as that of the supplementary file glmmeg.R:
## “dataset” is a dataframe containing:
## - “success” (the binomial counts)
## - “sample.size” (the number of trials for each count, which need not be constant)
## - “location” (the explanatory variable being used in testing, whether a continuous variable, a factor describing treatment levels, ...)
## - “species” (indicating the different species used in analysis, for which different random effects will be fitted).

## Bootstrapping GLMM's is computationally intensive - if we calculate 1000 GLMM’s, for a dataset of the size of that generated in the glmm.R supplementary file, it might take a couple of minutes to run.  For a smaller dataset (for which resampling is more likely to actually be needed), it will take less time.

####################################################################

#First calculate a test statistic for the original dataset:
n.bootstrap=100
fit  = glmer(cbind(success, sample.size - success) ~ location + (1|species), family = binomial, data=dataset)
fit2 = glmer(cbind(success, sample.size - success) ~ 1 + (1|species), family = binomial, data=dataset)
p.obs = anova(fit2, fit)$"Pr(>Chisq)"[2] # LR test
n.obs = dim(dataset)[1]

#Now generate references for bootstrap samples:
boot.ref = sample(n.obs, n.bootstrap*n.obs, replace=T)
boot.ref = matrix(boot.ref, n.obs, n.bootstrap)
p.count  = 0
eps      = 1.e-8
data.i=dataset

ps = rep(NA, n.bootstrap)

#Recalculate the test stat for each bootstrap sample:
for( i in 1:n.bootstrap )
{
	i.ref              = boot.ref[,i]
	data.i$success     = dataset$success[i.ref]
	data.i$sample.size = dataset$sample.size[i.ref]
	
	fit  = glmer(cbind(success, sample.size - success) ~ location + (1|species), binomial, data = data.i)
	fit2 = glmer(cbind(success, sample.size - success) ~ 1 + (1|species), binomial, data = data.i)
	ps[i] = anova(fit2, fit)$"Pr(>Chisq)"[2] # LR test
}
ps[is.na(ps)]=1
p.boot = mean(ps<(p.obs+eps))
print(paste("Bootstrap P-value:",p.boot))


###################"

### from: http://www.biomedicale.univ-paris5.fr/survie/enseign/cours_Bootstrap_C_Huber_web.pdf
tt<-(mean(z)-129.0)/sqrt(var(z)/m)
B<-1000
boot<-rep(0,B)
M<-mean(z)
z<-z-M+129.0
# la moyenne de z est 129 après la translation
sd<-sqrt(var(z))
for(b in 1 :B){
	bootz<-sample(z,m,replace=T)
	boot[b]<-(mean(bootz)-129.0)/sqrt(var(bootz)/m)}
boot<-sort(boot)
dds<-sum(boot<tt)/B
dds
#[1] in construction !!!
geewald.test <- function(x,method="robust",...){
	res <- as.data.frame(summary(x)$coef)
	if(method=="robust"){
		res$wald <- res[,5]**2
		res$pwald <- 1-pchisq(res$wald,df=1)
	}else if(method=="naive"){
		res$wald <- res[,3]**2
		res$pwald <- 1-pchisq(res$wald,df=1)
	}else stop("non convenient method!")
	return(res)
}
geewald.btest <- function(object,data,method="naive",R=99,...){
	fpboot <- function(obs,sim) (sum(sim >= obs) + 1)/(length(sim) + 1)
	#fpboot <- function(obs,sim) (sum(sim<obs)+1)/(length(sim)+1)
	if (missing(data)) 
		data <- object$data
	if(method=="robust"){
		func <- function(data,i,model){ 
			data.i <- data[i,]
			data.i[,outcome(model)] <- data[,outcome(model)]
			mod1 <- update(model, formula(model), data = data.i)
			summary(mod1)$coef[,5]^2
			}
	}else if(method=="naive"){
		func <- function(data,i,model){ 
			data.i <- data[i,]
			data.i[,outcome(model)] <- data[,outcome(model)]
			mod1 <- update(model, formula(model), data = data.i)
			summary(mod1)$coef[,3]^2
		}
	}else top("invalid 'method': ", method)
	w <- boot(data, func, R = R, model = object,...)
	w$call <- match.call()
	w$pboot <- sapply(1:length(w$t0),function(x,...) fpboot(w$t0[x],w$t[,x]))
	return(w)
}
b2 <- geewald.btest(gee1,data=auxi,R=99)
b2$pboot
polygenic_hglm <- function (formula, kinship.matrix, data, family = gaussian(), 
    conv = 1e-06, maxit = 100, ...) 
{
    if (!require(hglm)) 
        stop("this function requires 'hglm' package to be installed")
    if (!missing(data)) 
        if (is(data, "gwaa.data")) {
            checkphengen(data)
            data <- phdata(data)
        }
    if (!missing(data)) 
        if (!is(data, "data.frame")) 
            stop("data should be of gwaa.data or data.frame class")
    allids <- data$id
    relmat <- kinship.matrix
    relmat[upper.tri(relmat)] <- t(relmat)[upper.tri(relmat)]
    call <- match.call()
    if (inherits(try(length(formula), silent = TRUE), "try-error")) 
        formula <- as.formula(paste(as.character(call)[2], "~ 1"))
    mf <- model.frame(formula, data, na.action = na.omit, drop.unused.levels = TRUE)
    y <- model.response(mf)
    desmat <- model.matrix(formula, mf)
    phids <- rownames(data)[rownames(data) %in% rownames(mf)]
    mids <- (allids %in% phids)
    relmat <- relmat[mids, mids]
    relmat <- relmat * 2
    s <- svd(relmat)
    L <- s$u %*% diag(sqrt(s$d))
    res_hglm <- hglm(y = y, X = desmat, Z = L, family = family, 
        conv = conv, maxit = maxit, ...)
    out <- list()
    out$measuredIDs <- mids
    out$hglm <- res_hglm
    out$h2an <- list()
    tVar <- res_hglm$varRan + res_hglm$varFix
    out$esth2 <- res_hglm$varRan/tVar
    out$h2an$estimate <- c(res_hglm$fixef, out$esth2, tVar)
    names(out$h2an$estimate)[(length(out$h2an$estimate) - 1):(length(out$h2an$estimate))] <- c("h2", 
        "totalVar")
    if (is.null(res_hglm$SeFe)) {
        warning("Convergence failure HGLM!")
        out$h2an$se <- rep(NA, length(res_hglm$fixef) + 2)
    }
    else {
        out$h2an$se <- c(res_hglm$SeFe, NA, NA)
    }
    names(out$h2an$se) <- c(names(res_hglm$fixef), "h2", "totalVar")
    out$pgresidualY <- rep(NA, length(mids))
    out$pgresidualY[mids] <- y - res_hglm$fv
    out$residualY <- rep(NA, length(mids))
    out$residualY[mids] <- y - desmat %*% res_hglm$fixef
    Sigma <- tVar * out$esth2 * relmat + diag(tVar * (1 - out$esth2), 
        ncol = length(y), nrow = length(y))
    out$InvSigma <- ginv(Sigma)
    logdetSigma <- sum(log(eigen(Sigma, only.values = TRUE)$values))
    temp <- determinant(t(desmat) %*% out$InvSigma %*% desmat, 
        log = TRUE)
    out$ProfLogLik <- as.numeric(-0.5 * logdetSigma - 0.5 * t(out$residualY[mids]) %*% 
        out$InvSigma %*% out$residualY[mids] - 0.5 * temp$modulus * 
        temp$sign)
    class(out) <- "polygenic"
    out
}
##############
auxi <- phenomodel[,c("sex","age","uid","famcode","IDgeno","father","mother","bmico","alcohol","smoking","nau24c","ku24c","pc1","pc2","bmi")]
auxi$y1 <- phenomodel[,"dbp24co"]
# auxi$y2 <- phenomodel[,"sbp24co"]
auxi$y2 <- phenomodel[,"dbp24co"]+10+rnorm(nrow(phenomodel))
auxi$snp <- as(snptab29[,colnames(snptab29)[3]],"numeric")	
auxi <- na.omit(auxi)
auxi$famcode <- (as.character(auxi$famcode))
auxi$IDgeno <- (as.character(auxi$IDgeno))
auxi$father <- (as.character(auxi$father))
auxi$mother <- (as.character(auxi$mother))			
auxi <- na.omit(auxi)
rownames(auxi) <- auxi$uid


### kinship matrix
wcor1 <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
mat1 <- wcor1

K <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
K1 <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
K2 <- as.matrix(kmat0)[rownames(auxi),rownames(auxi)]*2
K0 <- matrix(0,nrow=nrow(K),ncol=ncol(K))

KG <- rbind(cbind(K,K),cbind(K,K))
rownames(KG) <- colnames(KG) <- c(paste(rownames(K),1,sep="_"),paste(rownames(K),2,sep="_"))

KGE <- rbind(cbind(K,K0),cbind(K0,K))
rownames(KGE) <- colnames(KGE) <- c(paste(rownames(K),1,sep="_"),paste(rownames(K),2,sep="_"))

### data preparation
auxi3 <- rbind(auxi,auxi)
rownames(auxi3) <- c(paste(rownames(K),1,sep="_"),paste(rownames(K),2,sep="_"))
auxi3$y <- c(auxi$y1,auxi$y2)
auxi3$all <-rep(1,nrow(auxi3))
auxi3$r01 <- as.factor(c(rep("y1",nrow(auxi)),rep("y2",nrow(auxi))))

dfLGE <- as.data.frame(chol(KGE))
rownames(dfLGE) <- rownames(KGE)
colnames(dfLGE) <- paste("GE",1:ncol(dfLGE),sep="")
auxi3 <- cbind(auxi3,dfLGE)
randomGE <- as.formula(paste("~-1+",paste(colnames(dfLGE),collapse="+"),sep=""))

# dfLG <- as.data.frame(chol(KG))
s <- svd(KG)
L <- s$u%*%diag(sqrt(s$d))
dfLG <- as.data.frame(L)
rownames(dfLG) <- rownames(KG)
colnames(dfLG) <- paste("G",1:ncol(dfLG),sep="")
auxi3 <- cbind(auxi3,dfLG)
randomG <- as.formula(paste("~-1+",paste(colnames(dfLG),collapse="+"),sep=""))

### model
mlme1 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp + r01 + 1,data=auxi3, random =list(all=pdIdent(randomG),all=pdIdent(randomGE)),method="ML")
mlme2 <- lme(y ~ sex + poly(age,2) + pc1 + bmico + snp + r01 + 1,data=auxi3, random =list(all=pdIdent(randomG)),method="ML")


#### simulation + kinship ####

### load packages
library(kinship)
library(nlme)
library(MASS)

### structure en famille
uid <- 1:120
father <- c(rep(NA,20),rep(1:10,10))
mother <- c(rep(NA,20),rep(11:20,10))
famcode <- rep(1:10,12)
famstruca <- data.frame(uid=uid,father=father, mother=mother, famcode=famcode)
rownames(famstruca) <- famstruca$uid

### matrice kinship
kmata <- kinship:::makekinship(famstruca$famcode, famstruca$uid, famstruca$father, famstruca$mother)
diag(kmata)
summary(as.vector(as.matrix(kmata)))
image(as.matrix(kmata)[rownames(famstruca),rownames(famstruca)])
rownames(kmata)

### simulation data: y= bX + Zu + e
mat1 <- as.matrix(kmata)[as.character(21:120),as.character(21:120)]*2
Z <- rep(1,100)
U <- mvrnorm(100,rep(0,100),mat1*sqrt(10))
Zu <- t(Z%*%U)
x <- rnorm(100,5,5)
y <- 3 - 60*x +Zu +rnorm(100,0,sqrt(20))

### preparation data
data0 <- data.frame(y,x)
data0$all <-rep(1,nrow(data0))
data0$id <- rownames(mat1)
rownames(data0) <-  rownames(mat1)
data0 <- cbind(data0,famstruca[rownames(mat1),])

### test lme + cholesky
chol1 <- t(chol(mat1))
dfL <- as.data.frame(chol1)
rownames(dfL) <- rownames(mat1)
colnames(dfL) <- paste("Z",1:ncol(dfL),sep="")
data1 <- cbind(data0,dfL)
random1 <- as.formula(paste("~-1+",paste(colnames(dfL),collapse="+"),sep=""))
lme1 <- lme(y ~ x,data=data1, random =list(all=pdIdent(random1)),method="ML")
lme1

### test lme + svd
s <- svd(mat1)
L <- s$u%*%diag(sqrt(s$d))
dfL <- as.data.frame(L)
rownames(dfL) <- rownames(mat1)
colnames(dfL) <- paste("Z",1:ncol(dfL),sep="")
data2 <- cbind(data0,dfL)
random2 <- as.formula(paste("~-1+",paste(colnames(dfL),collapse="+"),sep=""))
lme2 <- lme(y ~ x,data=data2, random =list(all=pdIdent(random2)),method="ML")
lme2

### test lmekin (from kinship)
lmekin1 <- lmekin(y ~ x,data=data0, random = ~1|as.character(uid),varlist=kmata)
lmekin1



########################## END! #############################
