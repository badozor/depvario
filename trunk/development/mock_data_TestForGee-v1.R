# Mock data with the structure expected by TestForGee-v1.R (for testing only).
# Developed with AI assistance (Claude, Anthropic) and actively reviewed by Pierre Bady.
set.seed(123)
nf <- 60; rows <- list(); k <- 0
for (f in 1:nf) {
  fa <- k + 1; mo <- k + 2; nk <- sample(2:5, 1)
  kids <- k + 2 + seq_len(nk); k <- k + 2 + nk
  rows[[f]] <- data.frame(uid = c(fa, mo, kids), father = c(NA, NA, rep(fa, nk)),
                          mother = c(NA, NA, rep(mo, nk)), sexn = c(1, 2, sample(1:2, nk, TRUE)),
                          famcode = f)
}
famstruc <- do.call(rbind, rows)
famstruc[] <- lapply(famstruc, function(v) if (is.numeric(v) && !is.integer(v)) v else v)
famstruc$uid <- as.character(famstruc$uid)
famstruc$father <- as.character(famstruc$father); famstruc$mother <- as.character(famstruc$mother)
rownames(famstruc) <- famstruc$uid
kmat0 <- kinship2::kinship(famstruc$uid, famstruc$father, famstruc$mother)
## 5 SNPs dropped through the pedigree
drop1 <- function(p) {
  n <- nrow(famstruc); a1 <- a2 <- integer(n)
  for (i in seq_len(n)) {
    if (is.na(famstruc$father[i])) { a1[i] <- rbinom(1, 1, p); a2[i] <- rbinom(1, 1, p) } else {
      fi <- match(famstruc$father[i], famstruc$uid); mi <- match(famstruc$mother[i], famstruc$uid)
      a1[i] <- if (runif(1) < .5) a1[fi] else a2[fi]; a2[i] <- if (runif(1) < .5) a1[mi] else a2[mi] }
  }
  a1 + a2
}
snptab29 <- sapply(c(.2, .3, .35, .4, .1), drop1)
colnames(snptab29) <- paste0("rs", 1:5)
## phenotyped: all except 15% of founders
ph <- famstruc[!(is.na(famstruc$father) & runif(nrow(famstruc)) < 0.15), ]
ph$IDgeno <- paste0("G", ph$uid)
rownames(snptab29) <- paste0("G", famstruc$uid)
n <- nrow(ph)
A <- 2 * kmat0[ph$uid, ph$uid]
g <- drop(t(chol(A)) %*% rnorm(n)) * sqrt(15)
phenomodel <- data.frame(sex = factor(ph$sexn, labels = c("M", "F")),
                         age = round(runif(n, 18, 80)), uid = ph$uid, famcode = ph$famcode,
                         IDgeno = ph$IDgeno, father = ph$father, mother = ph$mother,
                         bmico = rnorm(n, 25, 4), pc1 = rnorm(n), stringsAsFactors = FALSE)
phenomodel$dbp24co <- 60 + 2 * (phenomodel$sex == "M") + 0.15 * phenomodel$age +
  0.5 * phenomodel$bmico + g + rnorm(n, 0, sqrt(30))
phenomodel$age[sample(n, 5)] <- NA   # some missing values
