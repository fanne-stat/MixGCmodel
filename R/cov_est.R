kendall_tau_mix <- function(q, rho){
  if (length(q) < 2){
    return(0)
  }
  nu <- length(q) -1
  term1 <- 2/pi*asin(rho)
  term2 <- 2*sum(q[-1]*diff(q)) - 1
  if (abs(rho > 1)){
    stop("rho must be between -1 and 1")
  }
  if (rho == -1){
    return(-1 + term2)
  } else if (rho == 1){
    return(1 - term2)
  } else {
    w <- sqrt(2) * qnorm(q)
    tphi <- rho/sqrt(1 - rho^2)

    I3 <- rep(0,nu)

    for (v in 1:nu){
      funz <- function(z) {
        (pnorm(w[v+1] - z) - pnorm(w[v] + z))*pnorm(z*tphi)*dnorm(z)
      }
      I3[v] <- integrate(funz, lower = 0, upper = (w[v+1] - w[v])/2)$value
    }
    term3 <- -4*sum(I3)
    return(term1 + term2 + term3)
  }
}


mix_rho_solving <- function(mapped_data_d, data_c, probs, nearPDproj = T, ncores = 2){
  res <- list()
  # probs <- list()
  pd <- ncol(mapped_data_d)
  pc <- ncol(data_c)
  n <- nrow(mapped_data_d)

  kendall_tau_mat <- matrix(0, nrow = pd, ncol= pc)
  for (i in 1:pd){
    for(j in 1:pc){
      kendall_tau_mat[i,j] <- DGCPCA:::fast_kendall(mapped_data_d[,i], data_c[,j])
    }
  }
  res$kendalltau <- kendall_tau_mat

  sigmahat_tau <- bigstatsr::FBM(pd, pc, init = 1)
  cl <- parallel::makeCluster(ncores)
  doParallel::registerDoParallel(cl)
  foreach(i = 1:pd, .combine = 'c', .export = c('kendall_tau_mix')) %:%
    foreach(j = 1:pc, .combine = 'c', .export = c('kendall_tau_mix'))%dopar%{
      # browser()
      tau_rho_equi <- function(x) {

        kendall_tau_mix(q = probs[[i]], x) - kendall_tau_mat[i,j]
      }
      # tau_rho_fixed_point <- function(x) {
      #
      #   - kendall_tau_multi(p1 = probs[[i]], p2 = probs[[j]], x) - kendalltau[i,j] + x
      # }
      margin_epsilon <- 0.001
      epsilon_tau <- 1e-8
      if (abs(kendall_tau_mat[i,j]) < epsilon_tau){
        sigmahat_tau[i,j] <- 0}
      else{
        if (sign(tau_rho_equi(-1)) * sign(tau_rho_equi(1)) < 0){
          init_rho <- sin(kendall_tau_mat[i,j]*pi/2)
          # if (abs(init_rho) > (1 - margin_epsilon)){
          #   init_rho <- sign(init_rho)*0.5
          # }
          finit <- tau_rho_equi(init_rho)
          if (abs(finit) < 1e-6){
            sigmahat_tau[i,j] <- init_rho
          } else {
            sign_init <- sign(finit)
            if (sign(init_rho) > 0) interval_rho <- c(-0.1, 1)
            # if (sign(init_rho) > 0 & sign_init < 0) interval_rho <- c(init_rho, 1 - margin_epsilon)
            if (sign(init_rho) < 0) interval_rho <- c(-1,0.1)
            # if (sign(init_rho) < 0 & sign_init < 0) interval_rho <- c(init_rho, 0)
            sigmahat_tau[i,j] <- uniroot(tau_rho_equi, interval = interval_rho)$root
          }}
        else {
          if (sign(tau_rho_equi(-1)) > 0){
            sigmahat_tau[i,j] <- -1
          }
          if (sign(tau_rho_equi(1)) < 0){
            sigmahat_tau[i,j] <- 1
          }
        }}
    }
  tau_corr <- sigmahat_tau[]
  if (nearPDproj){
    tau_corr <- Matrix::nearPD(tau_corr)$mat
  }
  res$tau_corr <- as.matrix(tau_corr)
  parallel::stopCluster(cl)
  return(res)
}
