#' Sample the Full Conditional Distribution of the Latent Space
#'
#' @description Extracts the full conditional distribution of the latent variables given the observed indicators and the structural outcome via Markov Chain Monte Carlo (MCMC).
#' 
#' @param df A data frame containing the observed indicators and the outcome variable. Must contain complete cases.
#' @param y_name A character string specifying the name of the outcome variable.
#' @param betahat A numeric vector of the estimated structural parameters (output from TSQLEM).
#' @param phi A numeric scalar for the dispersion parameter (output from TSQLEM). Defaults to 1 for binomial/poisson.
#' @param family A character string specifying the GLM family.
#' @param link A character string specifying the link function.
#' @param scores A matrix of the Stage 1 empirical Bayes expected latent scores (output from TSQLEM).
#' @param cov_scores A matrix of the Stage 1 conditional covariance of the latent space (output from TSQLEM).
#' @param nsim An integer specifying the number of retained MCMC draws. Defaults to 10000.
#' @param individual_index A numeric vector specifying which rows (individuals) to sample. Defaults to all rows.
#' @param method A character string specifying the sampling algorithm: `"MH"` (Metropolis-Hastings) or `"SIR"` (Sampling Importance Resampling).
#' @param mh_burnin An integer specifying the burn-in period for the MH algorithm.
#' @param mh_tune_c A numeric tuning scalar to adjust the MH acceptance rate (target 0.23 to 0.44).
#'
#'
#' @return A list of individual-level data containing the conditional distribution of the latent space given the observed data, MCMC draws, and the MH acceptance rate.
#' @importFrom MASS mvrnorm
#' @importFrom mvtnorm dmvnorm
#' @importFrom stats dbinom dgamma dpois dnbinom plogis runif
#' 
#' @seealso \code{\link{TSQLEM}}
#' 
#' @export

#' @examples
#' \donttest{
#' # 1. PREP THE DATA
#' # ==========================================
#' library(psych)
#' data(bfi)
#' df <- na.omit(bfi[, c(1:25, 26)]) # Must be complete cases
#'
#' # 2. DEFINE MEASUREMENT MODEL
#' # ==========================================
#' model_cfa <-  '
#'   Agree =~ A1 + A2 + A3 + A4 + A5
#'   Cons  =~ C1 + C2 + C3 + C4 + C5
#'   Extra =~ E1 + E2 + E3 + E4 + E5
#'   Neuro =~ N1 + N2 + N3 + N4 + N5
#'   Open  =~ O1 + O2 + O3 + O4 + O5'
#'
#' # 3. RUN TSQLEM ALGORITHM
#' # ==========================================
#' Fit <- TSQLEM(df = df,
#'               y_name = "gender",
#'               lav_syn_cfa = model_cfa,
#'               B = 5000,
#'               num.it = 20,
#'               tol = 10^-5,
#'               cfa_estimator = "ML",
#'               family = "binomial",
#'               link = "probit",
#'               DebiasBern = TRUE,
#'               probit_exact = TRUE)
#'
#' print(Fit$beta_hat)
#' 
#' # 4. SAMPLE FULL CONDITIONAL LATENT DISTRIBUTIONS
#' # ==========================================
#' # Extract counterfactual/conditional densities for individuals 10, 376, and 1057
#' mcmc_results <- CondLatent(df = df,
#'                                y_name = "gender",
#'                                betahat = Fit$beta_hat,
#'                                phi = Fit$dispersion_hat, # Inherits 1 for binomial
#'                                family = "binomial",
#'                                link = "probit",
#'                                scores = Fit$scores,
#'                                cov_scores = Fit$cov_scores,
#'                                nsim = 10^4,
#'                                individual_index = c(10, 376, 1057),
#'                                method = "MH",
#'                                mh_burnin =3000,
#'                                mh_tune_c = 1.25)
#'
#' # Review acceptance rates and the mean of the conditional distributions 
#' print(mcmc_results[["10"]]$mh_accept_rate)
#' print(mcmc_results[["10"]]$conditional_means)
#' }

CondLatent <- function(df,y_name,betahat, phi = 1, family,link,scores,cov_scores, 
                           nsim = 10000, 
                           individual_index = NULL, 
                           method = "MH", # Options: "SIR" or "MH"
                           mh_burnin = 2000, mh_tune_c = 1.0) {
  
  if (anyNA(df)) {
    stop("Error: The input data frame 'df' contains missing values. Please remove or impute missing data to ensure complete cases before running this function.")
  }
  ##
  ##
  if (!(y_name %in% colnames(df))) {
    stop(paste("The response variable", y_name, "was not found in the dataset."))
  }
  
  # Extract to 'y' internally 
  df$y <- as.numeric(df[[y_name]])
  
  # If binomial, ensure it is  0/1 (converts things like 1/2)
  if (family == "binomial") {
    unique_vals <- sort(unique(df$y))
    if (length(unique_vals) == 2 && !all(unique_vals == c(0, 1))) {
      df$y <- ifelse(df$y == unique_vals[2], 1, 0)
      message(paste("Note: Binomial response", y_name, "was automatically converted to 0/1."))
    }
  }
  
  ###
  ###
  acov_ml   <-  cov_scores
  scores_ml <-  scores
  
  if (min(eigen(acov_ml)$values) <= 0) {
    acov_ml <- as.matrix(Matrix::nearPD(acov_ml, corr = FALSE, base.matrix = TRUE)$mat)
  }
  
  
  if (is.null(individual_index)) individual_index <- 1:nrow(df)
  
  results_list <- list()
  
  # -----------------------------------------------------------------
  # 
  # -----------------------------------------------------------------
  calc_log_lik <- function(eta_matrix, y_val) {
    X <- cbind(1, eta_matrix)
    linear_pred <- X %*% betahat
    
    if (link == "logit") { mu <- plogis(linear_pred) } 
    else if (link == "probit") { mu <- pnorm(linear_pred) } 
    else if (link == "log") { mu <- exp(linear_pred) }
    
    if (family == "binomial") {
      return(dbinom(y_val, size = 1, prob = mu, log = TRUE))
    } else if (family == "gamma") {
      return(dgamma(y_val, shape = 1/phi, scale = mu*phi, log = TRUE))
    } else if (family == "poisson") {
      return(dpois(y_val, lambda = mu, log = TRUE))
    } else if (family %in% c("negbin", "negative.binomial")) {
      return(dnbinom(y_val, size = 1/phi, mu = mu, log = TRUE))
    }
  }
  
  # -----------------------------------------------------------------
  # 
  # -----------------------------------------------------------------
  for (i in individual_index) {
    
    # CRITICAL FIX: Coerce y from ordered factor to raw numeric
    y_i <- as.numeric(as.character(df$y[i]))
    eta_hat_i <- scores_ml[i, , drop = FALSE]
    num_lv <- length(eta_hat_i)
    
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
      
      curr_log_lik <- calc_log_lik(curr_eta, y_i)
      curr_log_prior <- mvtnorm::dmvnorm(curr_eta, mean = eta_hat_i, sigma = acov_ml, log = TRUE)
      curr_log_target <- curr_log_lik + curr_log_prior
      
      accept_count <- 0
      proposal_sigma <- mh_tune_c * acov_ml
      
      for (s in 2:total_iter) {
        # 
        prop_eta <- matrix(MASS::mvrnorm(n = 1, mu = curr_eta[1,], Sigma = proposal_sigma), nrow=1)
        
        prop_log_lik <- calc_log_lik(prop_eta, y_i)
        prop_log_prior <- mvtnorm::dmvnorm(prop_eta, mean = eta_hat_i, sigma = acov_ml, log = TRUE)
        prop_log_target <- prop_log_lik + prop_log_prior
        
        log_alpha <- prop_log_target - curr_log_target
        
        if (log(runif(1)) < log_alpha) {
          curr_eta <- prop_eta
          curr_log_target <- prop_log_target
          accept_count <- accept_count + 1
        }
        
        conditional_draws[s, ] <- curr_eta
      }
      
      # Adjusted off-by-one error
      accept_rate <- accept_count / (total_iter - 1) 
      conditional_draws <- conditional_draws[(mh_burnin + 1):total_iter, , drop = FALSE]
      colnames(conditional_draws) <- colnames(scores_ml)
      names(eta_hat_i) <- colnames(scores_ml)
    }
    colnames(conditional_draws) <- colnames(scores_ml)
    names(eta_hat_i) <- colnames(scores_ml)
    
    results_list[[as.character(i)]] <- list(
      y_observed = y_i,
      marginal_means = eta_hat_i,
      conditional_means = colMeans(conditional_draws),
      conditional_draws = conditional_draws,
      mh_accept_rate = accept_rate
    )
  }
  
  return(results_list)
}








