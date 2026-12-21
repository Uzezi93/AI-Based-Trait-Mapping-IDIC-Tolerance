# Two-environment REML/GLS with kinship and paired residual covariance.
G <- readRDS(Sys.getenv("IDIC_GRM_RDS", unset = file.path(
  Sys.getenv("IDIC_ANALYSIS_ROOT", unset = getwd()),
  "SNP_Based_Genomic_Heritability/genomic_relationship_matrix.rds"
)))
rownames(G) <- colnames(G) <- normalize_id(rownames(G))
stopifnot(nrow(G) == 372L, length(attr(G, "marker_ids")) == 5302L, !anyDuplicated(rownames(G)))
kin_cache <- new.env(parent=emptyenv())
kinship_test <- function(wide) {
  n <- nrow(wide)
  X0 <- model.matrix(~ PC1 + PC2 + PC3 + PC4, wide)
  X <- cbind(X0, Genotype=wide$Genotype)
  YY <- cbind(wide$Value_z_Control,wide$Value_z_Fe)
  ids <- wide$IID
  cache_key <- digest::digest(list(ids, YY), algo="xxhash64")
  rotate <- function(y, vectors) crossprod(vectors,y)
  inverse_chol <- function(t) {
    L <- matrix(c(exp(t[1]),t[2],0,exp(t[3])),2,2)
    tcrossprod(L)
  }
  whitening <- function(par, e, model, Y) {
    A <- inverse_chol(par[1:3]); B <- inverse_chol(par[4:6])
    v1 <- A[1,1]*e+B[1,1]; v2 <- A[2,2]*e+B[2,2]; v12 <- A[1,2]*e+B[1,2]
    first <- sqrt(v1); second <- sqrt(pmax(v2-v12^2/v1,.Machine$double.eps)); cross <- v12/first
    d <- ncol(model)
    D <- rbind(cbind(model/first,matrix(0,n,d)),
               cbind(-model*(cross/(first*second)),model/second))
    target <- c(Y[,1]/first,(Y[,2]-cross*Y[,1]/first)/second)
    list(model=D,y=target, logdet=2*sum(log(first)+log(second)))
  }
  if (!exists(cache_key, kin_cache, inherits=FALSE)) {
    eig <- eigen(G[ids,ids], symmetric=TRUE)
    lam <- pmax(eig$values,0)
    yr <- rotate(YY,eig$vectors); xr <- rotate(X0,eig$vectors)
    loss <- function(par) {
      m <- whitening(par,lam,xr,yr)
      fit <- lm.fit(m$model,m$y)
      if(fit$rank < ncol(m$model)) return(1e30)
      m$logdet + 2*sum(log(abs(diag(qr.R(fit$qr))))) + sum(fit$residuals^2)
    }
    start <- c(log(.3),0,log(.3),log(.9),cov(YY)[1,2],log(.7))
    opt <- optim(start, loss, method="L-BFGS-B",lower=c(-12,-3,-12,-6,-3,-6),
                 upper=c(2,3,2,2,3,2),control=list(maxit=400,factr=1e5))
    if (opt$convergence != 0L) stop("Joint null fit did not converge: ", opt$message)
    assign(cache_key,list(eig=eig,yr=yr,par=opt$par),kin_cache)
  }
  null <- get(cache_key,kin_cache)
  m <- whitening(null$par,pmax(null$eig$values,0),rotate(X,null$eig$vectors),null$yr)
  fit <- lm.fit(m$model,m$y)
  stopifnot(fit$rank==ncol(m$model))
  covb <- chol2inv(chol(crossprod(m$model)))
  cols <- c(ncol(X),2*ncol(X))
  beta <- fit$coefficients[cols]; V <- covb[cols,cols]
  stats <- function(estimate,se) wald_summary(unname(estimate),unname(se^2))
  list(control=stats(beta[1],sqrt(V[1,1])),fe=stats(beta[2],sqrt(V[2,2])),
       interaction=stats(diff(beta),sqrt(V[1,1]+V[2,2]-2*V[1,2])))
}
