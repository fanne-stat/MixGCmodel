indic_dat <- read.csv("~/Downloads/All_Script_Str(1-42)Frac(51-52)Mor(53-124)-1-116.csv")

table(indic_dat$class)

indic_6g <- indic_dat[indic_dat$class %in% c(1,3,4,5,6,11),]

nrow(indic_6g)

table(indic_6g$class)


uniq_num <- sapply(indic_6g[,-ncol(indic_6g)], function(x) length(unique(x)))
sort(uniq_num)


indic_6g_d_idx <- which(uniq_num < 100)
indic_6g_d_idx

indic_6g_d <- indic_6g[,indic_6g_d_idx]

indic_6g_c_idx <- which(uniq_num > 100)

indic_6g_c <- indic_6g[,indic_6g_c_idx]

# test <- MixGCFit(indic_6g_d, indic_6g_c, ncores = 4)

overlapping_mat <- function(x, cl, discrete_idx, continuous_idx, r, deriv_method, ...){
  distinct_cl <- unique(cl)
  overlap_mat <- diag(length(distinct_cl))
  misclassification_mat <- diag(length(distinct_cl))
  colnames(overlap_mat) <- distinct_cl
  rownames(overlap_mat) <- distinct_cl
  for (i in 1:(length(distinct_cl)-1)){
    for (j in (i+1):length(distinct_cl)){
      print(c(i,j))
      x_bicl <- x[cl %in% distinct_cl[c(i,j)],]
      bicl <- cl[cl %in% distinct_cl[c(i,j)]]
      fit_ij <- MixGCClassifier(x_bicl, cl = bicl, discrete_idx = discrete_idx, continuous_idx = continuous_idx, r = r, ...)
      preds <- predict.MixGCClassifier(fit_ij, hess = "approx", deriv_method = deriv_method)
      misclassification_mat[i,j] <- mean(bicl != preds$class)
      misclassification_mat[j,i] <- overlap_mat[i,j]
      overlap_mat[i,j] <- mean(preds$class[bicl == distinct_cl[i]] != distinct_cl[i])
      overlap_mat[j,i] <- mean(preds$class[bicl == distinct_cl[j]] != distinct_cl[j])

    }
  }
  return(list(overlap_mat, misclassification_mat))

}

