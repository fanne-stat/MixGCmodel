#' @import foreach

ecdf_ss <- function(data){
  data;
  n <- length(data)
  ecdf1 <- ecdf(data)
  cdfss <- function(x) {
    n/(n+2)*ecdf1(x) + 1/(n+2)
  }
  return(cdfss)
}

Fhat_ss <- function(data){
  # returns a list of empirical cdfs. The list is of the same length of ncol(data)
  ecdfs <- list()

  for (j in 1:ncol(data)){
    ecdfs[[j]] <- ecdf_ss(data[,j])
  }
  return(ecdfs)
}

kernel_pdf_est <- function(data){
  data;
  bw <- bw.nrd0(data)
  kernel_density <- function(x) {
    mean(dnorm(x, mean = data, sd = bw))
  }
  return(kernel_density)
}

PDFhat <- function(data){
  kpdfs <- list()
  for (j in 1:ncol(data)){
    kpdfs[[j]] <- kernel_pdf_est(data[,j])
  }
  return(kpdfs)
}



MixGCFit <- function(mapped_data_d, data_c, Fhats_d, Fhats_c, nearPDproj = T, ncores = 2,...){
  if (missing(Fhats_d)){
    Fhats_d <- DGCPCA:::Fhat(mapped_data_d)
  }

  if (missing(Fhats_c)){
    Fhats_c <- Fhat_ss(data_c)
  }


  pd <- ncol(mapped_data_d)
  pc <- ncol(data_c)
  n <- nrow(mapped_data_d)

  probs <- list()

  for (j in 1:pd){
    probs[[j]] <- c(0, Fhats_d[[j]](knots(Fhats_d[[j]])))
  }

  off_cor_est_res <- mix_rho_solving(mapped_data_d, data_c, probs, nearPDproj = F, ncores = ncores)
  # browser()

  d_cor_est_res <- DGCPCA:::dcoca_corr_rho_solving(mapped_data_d, probs, nearPDproj = F, ncores = ncores)

  kendallmat_c <- DGCPCA:::fast_kendall(data_c)
  c_cor <- sin(pi*kendallmat_c/2)

  kendalltau <- rbind(cbind(d_cor_est_res$kendalltau, off_cor_est_res$kendalltau),
                    cbind(t(off_cor_est_res$kendalltau),kendallmat_c))

  tau_corr <- rbind(cbind(d_cor_est_res$tau_corr, off_cor_est_res$tau_corr),
                       cbind(t(off_cor_est_res$tau_corr),c_cor))

  if (nearPDproj){
    tau_corr <- Matrix::nearPD(tau_corr)$mat
  }
  tau_corr <- as.matrix(tau_corr)





  res <- list()



  res$mapped_data_d <- mapped_data_d
  res$data_c <- data_c
  res$tau <- kendalltau
  res$corr <- tau_corr
  res$dcdfs <- Fhats_d
  res$ccdfs <- Fhats_c
  res$cpdfs <- PDFhat(data_c)

  class(res) <- "MixGCFit"
  return(res)


}


