
get_low_dim_params_mix <- function(Rtilda, pd, dim = 5){
  p <- ncol(Rtilda)
  pc <- p - pd
  trace_R <- sum(diag(Rtilda))
  r <- dim
  if (dim >= p){
    stop("dim should be less than the original dimension")
  }
  firstreigs <- RSpectra::eigs_sym(Rtilda, k = dim, which = "LA")
  lambdas <- firstreigs$values
  rotmat <- firstreigs$vectors
  sigma2 <- (trace_R - sum(lambdas))/(p - dim)
  sig <- sqrt(sigma2)
  L <- rotmat%*%diag(sqrt(lambdas - sigma2), nrow = r, ncol = r)

  L1 <- L[1:pd,]
  L2 <- L[(pd+1):p,]

  svdL2 <- svd(L2, nu = pc)

  d <- svdL2$d

  if (r < pc){
    d <- c(d, rep(0, pc - r))
  }

  scale_mu <- d/sqrt(d^2 + sigma2)

  scale_mu <- scale_mu[1:min(pc, r)]

  Lmu <- sweep(L1 %*% svdL2$v, STATS = scale_mu, FUN = "*", MARGIN = 2)

  scale_L1 <- sqrt(1 - scale_mu^2)

  Ltilda <- sweep(L1 %*% svdL2$v, STATS = scale_L1, FUN = "*", MARGIN = 2)

  if (nrow(Ltilda) < ncol(Ltilda)){
    svdLtilda <- svd(Ltilda)
    Ltilda <- sweep(svdLtilda$u, STATS = svdLtilda$d, FUN = "*", MARGIN = 2)
  }


  return(list(sig = sig, Ltilda = Ltilda, Lmu = Lmu, U = svdL2$u, d = d))
}



MixGCClassifier <- function(x, cl, discrete_idx, continuous_idx, maps = TRUE, r, dcdfs = "empirical", spline_cv = T, deriv_method = "kernel_density", ...){
  if (any(discrete_idx %in%continuous_idx)){
    stop("No overlapping features between continuous and discrete feature sets!")
  }

  if (length(discrete_idx) + length(continuous_idx) != ncol(x)){
    stop("Continous features and discrete features should constitude all features.")
  }

  cv <- spline_cv
  cl <- factor(cl)
  cl_lvs <- levels(cl)
  nk <- as.vector(table(cl)[cl_lvs])
  names(nk) <- cl_lvs
  K <- length(nk)
  fits <- list()
  if (isFALSE(maps)) {
    mapped_data_d <- x[,discrete_idx]
  } else {
    if (isTRUE(maps)) {
      maps <- lapply(x[,discrete_idx], function(x) sort(unique(x)))
      mapped_data_d <- DGCPCA::discrete_mapping(x[,discrete_idx], maps)
    } else if (is.list(maps)) {
      mapped_data_d <- DGCPCA::discrete_mapping(x[,discrete_idx], maps)
    } else {
      stop("maps must be logical or a list of vectors.")
    }
  }

  pd <- ncol(mapped_data_d)

  data_c <- x[,continuous_idx]

  mapped_data <- matrix(0, nrow = nrow(x), ncol = ncol(x))
  mapped_data[,continuous_idx] <- as.matrix(data_c)
  mapped_data[,discrete_idx] <- as.matrix(mapped_data_d)




  if (dcdfs == "empirical"){
    for (k in cl_lvs) {
      fits[[k]] <- MixGCFit(mapped_data_d[cl==k,],data_c[cl == k,], ...)
      fits[[k]]$low_dim_par <- get_low_dim_params_mix(fits[[k]]$corr, pd, dim = r)
      yc <- data_c
      fits[[k]]$yc <- yc
      if (deriv_method == "spline"){
      splineres <- list()
      for (j in 1:ncol(data_c)) {
        yc[,j] <- qnorm(fits[[k]]$ccdfs[[j]](data_c[,j]))
        splineres[[j]] <- smooth.spline(x = data_c[,j], y = yc[,j], cv = cv)
      }
      fits[[k]]$csplines <- splineres}
    }
  } else if (is.list(dcdfs)){
    for (k in cl_lvs) {
      fits[[k]] <- MixGCFit(mapped_data_d[cl==k,],data_c[cl == k,], Fhats_d = cdfs[[k]], ...)
      fits[[k]]$low_dim_par <- get_low_dim_params_mix(fits[[k]]$corr, pd, dim = r)

      yc <- data_c
      fits[[k]]$yc <- yc
      if (deriv_method == "spline"){
      splineres <- list()
      for (j in 1:ncol(data_c)) {
        yc[,j] <- qnorm(fits[[k]]$ccdfs[[j]](data_c[,j]))
        splineres[[j]] <- smooth.spline(x = data_c[,j], y = yc[,j], cv = cv)
      }
      fits[[k]]$csplines <- splineres}
    }
  } else if (dcdfs == "multinomial-dirichlet"){
    alpha <- list()
    supp <- list()
    for (j in 1:ncol(mapped_data_d)){
      # browser()
      supp[[j]] <- sort(unique(mapped_data_d[,j]))
      nkc <- table(mapped_data_d[,j], cl)
      init_a <- as.vector(table(mapped_data_d[,j])/nrow(mapped_data_d))
      init_a <- init_a * length(init_a)
      obj_f <- function(a){
        K*sum(lgamma(a)) - K*lgamma(sum(a)) + sum(lgamma(sum(a) + nk)) - sum(lgamma(a + nkc))}
      alpha[[j]] <- optim(par = init_a, fn = obj_f, method = "L-BFGS-B", lower = 1e-5)$par
      names(alpha[[j]]) <- rownames(nkc)
      # probs <- probs/sum(probs)
      # overall_cdfs[[j]] <- stepfun(x = as.numeric(rownames(nkc)), y = c(0, cumsum(probs)), right = FALSE)
    }

    for (k in cl_lvs) {
      cdfs <- list()
      # browser()
      for (j in 1:ncol(mapped_data_d)){
        # cats <- sort(unique(mapped_data))
        suppkj <- sort(unique(mapped_data_d[cl==k, j]))
        nc <- table(mapped_data_d[cl == k, j])[match(supp[[j]], suppkj)]
        nc[is.na(nc)] <- 0
        nc <- as.vector(nc)
        alpha_pos <- nc + alpha[[j]]
        probs <- alpha_pos/sum(alpha_pos)
        cdfs[[j]] <- stepfun(x = supp[[j]], y = c(0, cumsum(probs)[-length(probs)], 1), right = FALSE)
      }
      fits[[k]] <- MixGCFit(mapped_data_d[cl==k,],data_c[cl == k,],Fhats_d = cdfs, ...)
      fits[[k]]$low_dim_par <- get_low_dim_params_mix(fits[[k]]$corr, pd, dim = r)

      yc <- data_c
      fits[[k]]$yc <- yc
      if (deriv_method == "spline"){
      splineres <- list()
      for (j in 1:ncol(data_c)) {
        yc[,j] <- qnorm(fits[[k]]$ccdfs[[j]](data_c[,j]))
        splineres[[j]] <- smooth.spline(x = data_c[,j], y = yc[,j], cv = cv)
      }

      fits[[k]]$csplines <- splineres}
    }
  } else {
    stop("cdfs must be empirical, multinomial-dirichlet or a list")
  }

  res <- list()
  res$fits <- fits
  res$didx <- discrete_idx
  res$cidx <- continuous_idx
  res$mapped_data <- mapped_data
  res$cl <- cl
  res$r<- r
  res$deriv_method
  class(res) <- "MixGCClassifier"
  return(res)

}




get_bounds_mix <- function(x, pmfs, cdfs, Lmu, sc){
  x <- unlist(x)
  p <- length(x)
  sc <- sc[1:ncol(Lmu)]
  if (length(pmfs) != p){
    stop("The list of pmfs should be the same length of vector x")
  }

  if (length(cdfs) != p){
    stop("The list of cdfs should be the same length of vector x")
  }

  pmf_vals <- rep(0, p)
  cdf_vals <- rep(0, p)

  for (j in 1:p){
    # browser()
    pmf_vals[j] <- pmfs[[j]](x[j])
  }

  for (j in 1:p){
    cdf_vals[j] <- cdfs[[j]](x[j])
  }

  return(list(lbounds = qnorm(cdf_vals - pmf_vals) - as.vector(Lmu%*%sc),
              ubounds = qnorm(cdf_vals)- as.vector(Lmu%*%sc),
              zero_prob = any(pmf_vals == 0),
              pmf_log_sum = sum(log(pmf_vals))))

}


predict.MixGCClassifier <- predict.DGCClassifier <- function(x, newdata, gr = T, hess = "explicit", deriv_method = "spline", ...){
  if (missing(newdata)) {
    newdata <- x$mapped_data
  }

  res <- list()
  res$class <- rep(NA, nrow(newdata))
  res$probs <- matrix(0, nrow = nrow(newdata), ncol = nlevels(x$cl))
  colnames(res$probs) <- levels(x$cl)

  res$mk <- rep(NA, nrow(newdata))

  cl_lvs <- levels(x$cl)
  K <- length(cl_lvs)
  pik <- table(x$cl)/length(x$cl)

    res$logLikk <- matrix(-Inf, nrow = nrow(newdata), ncol = K)
    colnames(res$logLikk) <- cl_lvs
    for (i in 1:nrow(newdata)){
      # browser()

      xd <- newdata[i, x$didx]
      xc <- newdata[i, x$cidx]
      pc <- length(xc)


      yc <- matrix(0, nrow= pc, ncol = K)
      colnames(yc) <- cl_lvs
      for (k in cl_lvs){
      yc[,k] <- sapply(1:pc, function(j) qnorm(x$fits[[k]]$ccdfs[[j]](xc[j])))
      }

      sc <- sapply(cl_lvs,function(k) t(x$fits[[k]]$low_dim_par$U)%*%yc[,k])
      colnames(sc) <- cl_lvs



      bounds <- lapply(cl_lvs, function(k) get_bounds_mix(xd, pmfs = DGCPCA:::pmf_hat(x$fits[[k]]$dcdfs), cdfs = x$fits[[k]]$dcdfs, Lmu = x$fits[[k]]$low_dim_par$Lmu, sc = sc[,k]))
      names(bounds) <- cl_lvs

      zero_probs <- sapply(cl_lvs, function(x) bounds[[x]]$zero_prob)
      pmf_log_sums <- sapply(cl_lvs, function(x) bounds[[x]]$pmf_log_sum)
      # browser()
      res$mk[i] <-cl_lvs[which.max(pmf_log_sums)]

      nonzero_cl <- cl_lvs[!zero_probs]

      if (length(nonzero_cl) == 0) {
        # In this case this newdata[i,] cannot be classified.
        res$probs[i, ] <- rep(0, K)
      } else if (length(nonzero_cl) == 1) {
        res$class[i] <- nonzero_cl
        res$probs[i,] <- rep(0, K)
        res$probs[i, nonzero_cl] <- 1
      } else {
        # more than 1 class has nonzero prob
        for (k in nonzero_cl){

          d <- x$fits[[k]]$low_dim_par$d
          sig <- x$fits[[k]]$low_dim_par$d^2
          logLikkc <- -(pc/2)*log(2*pi) - (pc/2)*sum(d^2+sig^2) - sum(sc^2)/2
          svdLtilda <- svd(x$fits[[k]]$low_dim_par$Ltilda)
if (deriv_method == "spline"){
          log_abs_der <- sapply(1:pc, function(j) log(abs(predict(x$fits[[k]]$csplines[[j]], xc[j], deriv = 1)$y)))
} else if (deriv_method == "kernel_density"){
  log_abs_der <- sapply(1:pc, function(j) log(x$fits[[k]]$cpdfs[[j]](xc[j])) - log(2*pi)/2 - yc[j,k]^2/2)
} else {
  stop("Invalid deriv_method.")
}

          init_y <- qnorm(pnorm(bounds[[k]]$lbounds) + runif(n = length(xd)) * (pnorm(bounds[[k]]$ubounds) - pnorm(bounds[[k]]$lbounds)))

          if (any(init_y == Inf) > 0) {
            init_y[init_y == Inf] <- bounds[[k]]$lbounds[init_y == Inf]
          }

          if (any(init_y == -Inf) > 0) {
            init_y[init_y == -Inf] <- bounds[[k]]$ubounds[init_y == -Inf]
          }



          yz_samples_k <- DGCClassification:::gibbs_yz(init_y = init_y, lbounds = bounds[[k]]$lbounds, ubounds = bounds[[k]]$ubounds, rotmat = svdLtilda$u, sig = x$fits[[k]]$low_dim_par$sig, lambdas = (svdLtilda$d)^2 + (x$fits[[k]]$low_dim_par$sig)^2, burnin = 0, num_sample = 1)

          res$logLikk[i, k] <- DGCClassification:::get_log_Lik_Laplace(bounds = bounds[[k]], L = x$fits[[k]]$low_dim_par$Ltilda, sig = x$fits[[k]]$low_dim_par$sig, hess = hess, init_z = yz_samples_k$z_sample[1,], gr = gr) + logLikkc + sum(log_abs_der)

        }
        # browser()
        for (k in nonzero_cl){
          res$probs[i, k] <- pik[k]/sum(exp(res$logLikk[i,nonzero_cl] - res$logLikk[i, k])*as.vector(pik[nonzero_cl]))
        }

        # res$probs[i, base_cl] <- pik[base_cl]/sum(ratios*pik)
        res$class[i] <- cl_lvs[which.max(res$probs[i,])]
      }
      # print(i)




    #

  }

  return(res)
}




