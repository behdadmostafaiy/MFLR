library(spectralMFLR)

# With a constant kernel and a single centered predictor, each fit is scalar.
t <- c(0, .15, .55, 1)
x <- c(-1, 1, -1, 1, -1, 1, -1, 1)
X <- outer(x, rep(1, length(t)))
y <- 3 + 2 * x; K <- matrix(1, 4L, 4L); mu <- .6
ctl <- mflr_control(tol = 1e-11)
one <- function(method, mu = .6, u = 1)
    mflr(X, y, t, method, mu, kernel = K, u = u, control = ctl)
sf <- one("SF"); uf <- one("UF"); en <- one("EN", u = .7)
b.sf <- uniroot(function(b) 2*(b-2) + 4*mu*b^(1/3)/3, c(0,2), tol=1e-13)$root
# The elastic net stationarity condition gives b = 2*l/(l + 2*mu/3).
l <- uniroot(function(l) (l + 2*mu/3)^2 * (l + 1.5*.7) - 4,
             c(0,2), tol=1e-13)$root
stopifnot(max(abs(coef(sf) - b.sf)) < 1e-5, max(abs(coef(uf) - 1.7)) < 1e-5,
          max(abs(coef(en) - 2*l/(l+2*mu/3))) < 1e-5,
          all(coef(one("UF",5))==0), all(coef(one("EN",5,u=1))==0),
          one("UF",5)$zero_rule$satisfied, one("EN",5,u=1)$zero_rule$satisfied,
          !uf$zero_rule$satisfied, !en$zero_rule$satisfied, !sf$zero_rule$satisfied,
          max(abs(coef(one("EN",u=0))-coef(sf))) < 1e-7,
          max(abs(predict(sf, X) - as.numeric(fitted(sf)))) < 1e-13)
null <- mflr(X, y, t, "EN", mu=.1, kernel=0*K)
stopifnot(all(predict(null,X)==mean(y)), coef_shapes(null)$rank==0, null$converged)
fails <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
stopifnot(fails(mflr(X,y,t,"SF",mu=1,kernel=-K)),
          fails(mflr(X,y,rev(t),"SF",mu=1)), fails(mflr(X,y,t,"UF",mu=1,ratio=.1)))
missing_x <- X; missing_x[1,2] <- NA
stopifnot(fails(mflr(missing_x,y,t,"SF",mu=1)))

# All eight designs have the stated rank/support; seed leaves the caller's RNG alone.
set.seed(472L); original_rng <- .Random.seed
ranks <- c(dense_shared=2,sparse_independent=3,sparse_shared=1,dense_full=6)
for (st in names(ranks)) for (de in c("columnwise","nonseparable")) {
    dat <- simulate_mflr(12, st, de, seed=9, modes=12,n_grid=17)
    stopifnot(qr(dat$beta, tol=1e-8)$rank==ranks[[st]],
              identical(which(colSums(abs(unname(dat$beta)))>0),dat$active),
              isTRUE(all.equal(dat$signal_variance / dat$noise_variance, 3)))
}
stopifnot(identical(original_rng, .Random.seed))

# Mixing the predictor coordinates cannot change the spectral fit or its predictions.
z <- simulate_mflr(26, seed=8, modes=12,n_grid=19); x0 <- z$x[,,1:2,drop=FALSE]
R <- matrix(c(.8,.6,-.6,.8),2L)
xr <- array(matrix(x0,ncol=2L) %*% R, dim(x0))
for (method in c("SF","UF","EN")) {
    a <- mflr(x0,z$y,z$grid,method,ratio=.2,kernel="sine",control=ctl)
    b <- mflr(xr,z$y,z$grid,method,ratio=.2,kernel="sine",control=ctl)
    stopifnot(a$converged,b$converged,max(abs(predict(a)-predict(b)))<2e-6,
              max(abs(coef(a)%*%R-coef(b)))<2e-5,
              max(abs(predict(a,x0[,,2:1,drop=FALSE])-predict(a)))<1e-10)
    for (metric in c("L2","RKHS")) {
        sh <- coef_shapes(a,metric,tol=1e-8)
        stopifnot(max(abs(tcrossprod(sh$shapes,sh$loadings)-coef(a)))<1e-7)
    }
}

# Independently refit every split at its training-only penalty; folds have unequal sizes.
period <- rep(2017:2020,c(7,4,8,7)); splits <- forward_splits(period,2019:2020)
kernels <- list(Sobolev="sobolev",short=function(t) mflr_kernel(t,"gaussian",bandwidth=.18))
cv <- cv_mflr(x0,z$y,z$grid,"UF",kernels=kernels,ratios=c(.5,.2),splits=splits,control=ctl)
manual <- matrix(NA_real_,nrow(cv$cv),length(splits))
for (i in seq_len(nrow(manual))) for (j in seq_along(splits)) {
    a <- cv$cv[i,]; tr <- splits[[j]]$train; va <- splits[[j]]$validation
    stopifnot(max(period[tr])<min(period[va]))
    f <- mflr(x0[tr,,,drop=FALSE],z$y[tr],z$grid,"UF",
              ratio=a$ratio,kernel=kernels[[a$kernel]],control=ctl)
    manual[i,j] <- sum((z$y[va]-predict(f,x0[va,,,drop=FALSE]))^2)
}
stopifnot(max(abs(cv$fold_sse-manual))<1e-6,
          max(abs(cv$cv$mse-rowSums(manual)/15))<1e-7,
          cv$selected$mse==min(cv$cv$mse), cv$converged)

# Closed form for a scalar constant-kernel regular contrast (independent of eigensolver signs).
fid <- c(1,1,1,2,2,2,3,3); yn <- y+c(.3,-.1,.2,-.25,.1,.4,-.2,.3)
ci <- mflr_contrast(X,yn,rep(1,4),b=2,grid=t,kernel=K,method="UF",
                    fold_id=fid,control=ctl)
q <- res <- plug <- numeric(8)
for (k in unique(fid)) {
    tr <- which(fid!=k); va <- which(fid==k); s <- length(tr)
    dx <- x[tr]-mean(x[tr]); dy <- yn[tr]-mean(yn[tr]); v <- mean(dx^2)
    slope <- max(0,mean(dx*dy)-s^(-2/3)/2)/v
    plug[va] <- slope; q[va] <- (x[va]-mean(x[tr]))/(v+1/s)
    res[va] <- yn[va]-mean(yn[tr])-(x[va]-mean(x[tr]))*slope
}
stopifnot(max(abs(ci$score-q))<1e-10, abs(ci$estimate-mean(plug+q*res))<1e-5,
          abs(ci$std_error-sqrt(mean((q*res)^2)/8))<1e-5)

# Reference at the precision of the manuscript's two application columns.
source(system.file("examples", "applications.R", package = "spectralMFLR"))
app <- application_rmse()
stopifnot(identical(app$method, rep(c("SF","UF","EN"),2L)),
          identical(round(app$RMSE[app$application=="acetone"],5),c(.13116,.13107,.13121)),
          identical(round(app$RMSE[app$application=="ozone"],3),c(13.378,13.384,13.346)))
