#' Sample the Full Conditional Distribution of the Latent Space
#'
#' @description
#' Extracts the full conditional distribution \eqn{f(\eta_i \mid Z_i, y_i)} of
#' the latent variables given the observed indicators and the structural outcome
#' from a fitted \code{\link{TSQLEM}} object via Metropolis-Hastings (MH) MCMC
#' or Sampling Importance Resampling (SIR).
#'
#' @param object A fitted \code{\link{TSQLEM}} object.
#' @param nsim An integer specifying the number of retained draws per subject
#'   (default \code{10000}).
#' @param individual_index An optional integer vector specifying which rows
#'   (individuals) to sample. Defaults to \code{NULL} (all subjects).
#' @param method A character string specifying the sampling algorithm:
#'   \code{"MH"} (Metropolis-Hastings, default) or \code{"SIR"} (Sampling
#'   Importance Resampling).
#' @param mh_burnin An integer specifying the burn-in period for the MH
#'   algorithm (default \code{2000}).
#' @param mh_tune_c A positive numeric scaling factor for the MH proposal
#'   covariance (default \code{1.0}; tune to target an acceptance rate of
#'   roughly \code{0.23} to \code{0.44}).
#' @param y_override Optional numeric scalar overriding the observed outcome
#'   \eqn{y_i} for all selected individuals (default \code{NULL}, using the
#'   observed outcome). Useful for counterfactual comparisons (e.g.,
#'   comparing \code{y_override = 0} vs. \code{y_override = 1}).
#'
#' @return A named list (indexed by character row numbers) where each element is
#'   a list containing:
#'   \itemize{
#'     \item \code{y_observed}: The outcome value used for that subject.
#'     \item \code{marginal_means}: Stage-1 empirical Bayes latent score vector
#'       \eqn{\hat{\eta}_i = E[\eta_i \mid Z_i]}.
#'     \item \code{Means}: Mean vector
#'       \eqn{E[\eta_i \mid Z_i, y_i]}.
#'     \item \code{Draws}: An \code{nsim x p} matrix of retained
#'        draws.
#'     \item \code{mh_accept_rate}: MH acceptance rate (\code{NA} when
#'       \code{method = "SIR"}).
#'       \item \code{Summary}: A data frame summarizing each latent factor's
#'       \code{Marginal_Mean}, conditional \code{Mean}, \code{SD}, \code{Median},
#'       and 95\% equal-tailed credible bounds (\code{Lower_95}, \code{Upper_95}).
#'   }
#'
#' @importFrom MASS mvrnorm
#' @importFrom Matrix nearPD
#' @importFrom stats dbinom dgamma dpois dnbinom plogis pnorm quantile rnorm runif sd
#'
#' @seealso \code{\link{TSQLEM}}
#'
#' @export
#'
#' @examples
#' # 1. Prepare the data
#' library(psych)
#' data(bfi)
#' df <- na.omit(bfi[, c(1:25, 26)])
#'
#' # 2. Define measurement model
#' model_cfa <- '
#'   Agree =~ A1 + A2 + A3 + A4 + A5
#'   Cons  =~ C1 + C2 + C3 + C4 + C5
#'   Extra =~ E1 + E2 + E3 + E4 + E5
#'   Neuro =~ N1 + N2 + N3 + N4 + N5
#'   Open  =~ O1 + O2 + O3 + O4 + O5'
#'
#' # 3. Fit TSQLEM model
#' Fit <- TSQLEM(df = df,
#'               y_name = "gender",
#'               lav_syn_cfa = model_cfa,
#'               cfa_estimator = "ML",
#'               family = "binomial",
#'               link = "probit",
#'               probit_exact = TRUE)
#'
#' # 4. Sample full conditional latent distributions for selected individuals
#' mcmc_results <- CondLatent(Fit,
#'                            nsim = 100, # Increase to > 1000
#'                            individual_index = c(10, 376, 1057),
#'                            method = "MH",
#'                            mh_burnin = 30, # Increase
#'                            mh_tune_c = 1.25)
#'
#' print(mcmc_results)
#'
#' # Counterfactual density plot for individual 10 (y = 0 vs. y = 1)
#' 
#' cf0 <- CondLatent(Fit, nsim = 1000, mh_burnin = 300, individual_index = 10,
#'                   y_override = 0, mh_tune_c = 1.25)
#' cf1 <- CondLatent(Fit, nsim = 1000, mh_burnin = 300, individual_index = 10,
#'                   y_override = 1, mh_tune_c = 1.25)
#' 
#'
#' d0 <- density(cf0[["10"]]$Draws[, "Agree"])
#' d1 <- density(cf1[["10"]]$Draws[, "Agree"])
#' plot(d0, col = "firebrick", lwd = 2,
#'      xlim = range(c(d0$x, d1$x)), ylim = range(c(d0$y, d1$y)),
#'      xlab = "Agreeableness", ylab = "Density",
#'      main = "Counterfactual Conditional Density (Individual 10)")
#' lines(d1, col = "steelblue", lwd = 2)
#' legend("topright", legend = c("y = 0", "y = 1"),
#'        col = c("firebrick", "steelblue"), lwd = 2, bty = "n")
CondLatent <- function(object, nsim = 10000, individual_index = NULL,
                       method = "MH", mh_burnin = 2000, mh_tune_c = 1.0,
                       y_override = NULL) {
  if (!inherits(object, "TSQLEM")) stop("Error: 'object' must be a fitted TSQLEM object.")
  y_vec     <- if (is.null(y_override)) object$y else rep_len(as.numeric(y_override), length(object$y))
  betahat   <- object$beta_hat
  phi       <- object$dispersion_hat
  family    <- object$family
  link      <- object$link
  scores_ml <- object$scores
  acov_ml   <- object$cov_scores
  
   
  if (min(eigen(acov_ml)$values) <= 0) {
    acov_ml <- as.matrix(Matrix::nearPD(acov_ml, corr = FALSE, base.matrix = TRUE)$mat)
  }
  
  

  if (is.null(individual_index)) individual_index <- seq_len(nrow(scores_ml))
  
  results_list <- list()
  
  # -----------------------------------------------------------------
  # 
  # -----------------------------------------------------------------
  calc_log_lik <- function(eta_matrix, y_val) {
    X <- cbind(1, eta_matrix)
    linear_pred <- X %*% betahat
    
    
    if (link == "logit")       { mu <- pmin(pmax(plogis(linear_pred), 1e-12), 1 - 1e-12) }
    else if (link == "probit") { mu <- pmin(pmax(pnorm(linear_pred),  1e-12), 1 - 1e-12) }
    else if (link == "log")    { mu <- pmax(exp(pmin(pmax(linear_pred, -25), 25)), 1e-8) }
    
    if (family == "binomial") {
      return(dbinom(y_val, size = 1, prob = mu, log = TRUE))
    } else if (family == "gamma") {
      return(dgamma(y_val, shape = 1/phi, scale = mu*phi, log = TRUE))
    } else if (family == "poisson") {
      return(dpois(y_val, lambda = mu, log = TRUE))
    } else if (family %in% c("negbin", "negative.binomial")) {
      return(dnbinom(y_val, size = phi, mu = mu, log = TRUE))
    }
  }
  
  # -----------------------------------------------------------------
  # 
  # -----------------------------------------------------------------
#
  num_lv         <- ncol(scores_ml)
  proposal_sigma <- mh_tune_c * acov_ml
  inv_acov       <- solve(acov_ml)
  log_det_c      <- as.numeric(determinant(acov_ml, logarithm = TRUE)$modulus)
  log_norm_c     <- -0.5 * (num_lv * log(2 * pi) + log_det_c)
  chol_prop      <- chol(proposal_sigma)
  
  for (i in individual_index) {
    
    # 
    y_i <- y_vec[i]
    eta_hat_i <- scores_ml[i, , drop = FALSE]
   
    
    if (method == "SIR") {
      # ===============================================================
      # ===============================================================
      eta_draws <- as.matrix(MASS::mvrnorm(n = nsim, mu = eta_hat_i, Sigma = acov_ml))
      log_w <- calc_log_lik(eta_draws, y_i)
      
      max_log_w <- max(log_w)
      w <- exp(log_w - max_log_w) 
      
      sum_w <- sum(w)
      if (sum_w == 0 || is.na(sum_w)) {
        W_normalized <- rep(1/nsim, nsim)
      } else {
        W_normalized <- w / sum_w
      }
      
      resample_indices <- sample(1:nsim, size = nsim, replace = TRUE, prob = W_normalized)
      conditional_draws <- eta_draws[resample_indices, , drop = FALSE]
      accept_rate <- NA 
      
    } else if (method == "MH") {
      # ===============================================================
      # ===============================================================
      total_iter <- nsim + mh_burnin
      conditional_draws <- matrix(NA, nrow = total_iter, ncol = num_lv)
      
      curr_eta <- matrix(eta_hat_i, nrow=1)
      conditional_draws[1, ] <- curr_eta
    
      accept_count <- 0

      
 
      log_prior_1 <- function(v) {
      d <- as.numeric(v) - as.numeric(eta_hat_i)
      log_norm_c - 0.5 * as.numeric(crossprod(d, inv_acov %*% d))
      }
      curr_log_lik    <- calc_log_lik(curr_eta, y_i)
      curr_log_prior  <- log_prior_1(curr_eta)
      curr_log_target <- curr_log_lik + curr_log_prior
      

      
      for (s in 2:total_iter) {
        # 
        prop_eta <- curr_eta + matrix(rnorm(num_lv) %*% chol_prop, nrow = 1)
        
        prop_log_lik    <- calc_log_lik(prop_eta, y_i)
        prop_log_prior  <- log_prior_1(prop_eta)
        prop_log_target <- prop_log_lik + prop_log_prior
        
        log_alpha <- prop_log_target - curr_log_target
        
          if (is.finite(log_alpha) && log(runif(1)) < log_alpha) {
          curr_eta <- prop_eta
          curr_log_target <- prop_log_target
          accept_count <- accept_count + 1
        }
        
        conditional_draws[s, ] <- curr_eta
      }
      
      # 
      accept_rate <- accept_count / (total_iter - 1) 
      conditional_draws <- conditional_draws[(mh_burnin + 1):total_iter, , drop = FALSE]
      colnames(conditional_draws) <- colnames(scores_ml)
      names(eta_hat_i) <- colnames(scores_ml)
    }
    colnames(conditional_draws) <- colnames(scores_ml)
    names(eta_hat_i) <- colnames(scores_ml)
    
    q_mat <- apply(conditional_draws, 2, stats::quantile, probs = c(0.025, 0.5, 0.975))
    summary_df <- data.frame(
      Marginal_Mean = as.numeric(eta_hat_i),
      Mean          = colMeans(conditional_draws),
      SD            = apply(conditional_draws, 2, stats::sd),
      Median        = q_mat[2, ],
      Lower_95      = q_mat[1, ],
      Upper_95      = q_mat[3, ],
      row.names     = colnames(scores_ml)
    )
    
    results_list[[as.character(i)]] <- list(
      y_observed     = y_i,
      marginal_means = as.numeric(eta_hat_i),
      Means          = colMeans(conditional_draws),
      Summary        = summary_df,
      Draws          = conditional_draws,
      mh_accept_rate = accept_rate
    )
  }
  
  class(results_list) <- "CondLatent"
  return(results_list)
}




#' Print Method for CondLatent Objects
#'
#' @param x An object returned by \code{\link{CondLatent}}.
#' @param digits Minimum number of significant digits to print (default \code{4}).
#' @param show_draws Logical; if \code{FALSE} (default), suppresses printing
#'   raw draws. If \code{TRUE}, prints the first 6 rows of each individual's
#'   \code{Draws} matrix.
#' @param ... Additional arguments (currently unused).
#'
#' @return Invisibly returns \code{x}.
#' @export
print.CondLatent <- function(x, digits = 4, show_draws = FALSE, ...) {
  for (id in names(x)) {
    item <- x[[id]]
    acc_str <- if (!is.na(item$mh_accept_rate)) {
      sprintf(" | MH Accept Rate: %.3f", item$mh_accept_rate)
    } else {
      " | Method: SIR"
    }
    cat(sprintf("\n--- Individual %s (y = %s%s) ---\n", id, item$y_observed, acc_str))
    print(round(item$Summary, digits = digits))
    if (isTRUE(show_draws)) {
      n_show <- min(6L, nrow(item$Draws))
      cat(sprintf("\nDraws (first %d rows):\n", n_show))
      print(round(item$Draws[seq_len(n_show), , drop = FALSE], digits = digits))
    }
  }
  cat("\nNote: Full draws are stored in each individual's '$Draws' matrix.\n")
  invisible(x)
}



