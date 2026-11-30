#' Two-Stage Quasi-Likelihood Estimation for Generalized Structural Equation Models
#'
#' @description Fits high-dimensional generalized structural equation models (GSEMs) 
#' utilizing a Two-Stage Quasi-Likelihood Expectation-Maximization (TSQLEM) framework.
#' 
#' 
#' @details 
#' The algorithm operates in two modular stages:
#' \enumerate{
#'   \item \strong{Stage 1:} Fits a measurement model using \code{lavaan} to extract 
#'         latent factor scores and their conditional covariance matrix.
#'   \item \strong{Stage 2:} Employs marginal quasi-likelihood estimating equations 
#'         via an iteratively reweighted least squares (IRLS) scheme, utilizing either 
#'         exact analytical integration or Monte Carlo simulations.
#' }
#' 
#' For Gamma and Negative Binomial models, extra dispersion parameters are estimated 
#' internally via profile working models using standard variance parameterizations:
#' \itemize{
#'   \item \strong{Gamma:} Modeled with Var(y) = dispersion * mean^2.
#'   \item \strong{Negative Binomial:} Modeled with Var(y) = mean + (mean^2 / dispersion).
#' }
#' 
#' Supported outcome distributions and link functions include:
#' \itemize{
#'   \item \code{family = "binomial"}: paired with \code{link = "logit"} or \code{link = "probit"}
#'   \item \code{family = "poisson"}: paired with \code{link = "log"}
#'   \item \code{family = "negbin"}: paired with \code{link = "log"}
#'   \item \code{family = "gamma"}: paired with \code{link = "log"}
#' }
#'
#' @param df A data frame containing the observed indicators and the outcome variable. Rows with missing values are omitted internally.
#' @param y_name A character string specifying the name of the outcome variable in the dataset (must be binary for binomial families).
#' @param lav_syn_cfa A character string specifying the measurement model syntax in `lavaan` format.
#' @param B An integer specifying the number of Monte Carlo draws for the E-step when simulation is required (default = 2000).
#' @param start_beta A numeric vector of initial starting values for the structural parameters. Defaults to `NA` (auto-initialized).
#' @param num.it An integer specifying the maximum number of iterations. Defaults to `20`.
#' @param tol A numeric value specifying the convergence tolerance threshold. Defaults to `10^-5`.
#' @param cfa_estimator A character string specifying the `lavaan` estimator for Stage 1. Defaults to `"ML"`.
#' @param family A character string specifying the generalized linear model family (`"binomial"`, `"poisson"`, `"gamma"`, `"negbin"`). Defaults to `"binomial"`.
#' @param link A character string specifying the link function (`"logit"`, `"probit"`, `"log"`). Defaults to `"logit"`.
#' @param DebiasBern A logical indicating whether to apply a second-order Delta Method correction to debias weights for Bernoulli outcomes when MC simulations are utilized. Defaults to `TRUE`.
#' @param probit_exact A logical indicating whether to use exact analytical integration for the probit link. Defaults to `TRUE`.
#'
#'
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{beta_hat}: The final estimated structural parameters.
#'   \item \code{dispersion_hat}: The estimated dispersion parameter (applicable to Gamma/Negative Binomial).
#'   \item \code{BREAK}: An integer indicating if the algorithm did not converge  (1) or ran normally (0).
#'   \item \code{Num.it}: The number of iterations completed.
#'   \item \code{eb_beta}: The empirical Bayes starting values extracted during initialization.
#'   \item \code{beta_history}: A matrix tracking parameter estimates across iterations.
#'   \item \code{gradient_history}: A vector tracking the gradient norm across iterations.
#'   \item \code{scores}: A matrix containing the Stage 1 empirical Bayes expected latent factor scores for each complete case. 
#'   \item \code{cov_scores}: A matrix representing the approximate conditional covariance of the latent space, extracted from the measurement model.
#'   \item \code{V_beta}: The conditional variance-covariance matrix of the estimated structural parameters not accounting for Stage-1 uncertainties.
#'   \item \code{converged}: TRUE/FALSE indicating convergence. 
#' }
#' 
#' @seealso \code{\link{CondLatent}}
#' 
#' @importFrom lavaan cfa lavInspect lavPredict
#' @importFrom Matrix nearPD
#' @importFrom stats glm lm pnorm dnorm optimize rnorm na.omit coef predict Gamma binomial poisson
#' @author Mohammad W. Hattab
#' @references 
#' Hattab, M. W. (2026). A Two Stage Quasi-Likelihood Estimation Method for High Dimensional Generalized Structural Equation Models. arXiv:2608.16017. \doi{10.48550/arXiv.2608.16017}
#' @export
#' @examples
#' #PREP THE DATA
#' # ==========================================
#' library(psych)
#' data(bfi)
#' df <- na.omit(bfi[, c(1:25, 26)])
#' model_cfa <- '
#'    Agree =~ A1 + A2 + A3 + A4 + A5
#'    Cons  =~ C1 + C2 + C3 + C4 + C5
#'    Extra =~ E1 + E2 + E3 + E4 + E5
#'    Neuro =~ N1 + N2 + N3 + N4 + N5
#'    Open  =~ O1 + O2 + O3 + O4 + O5'
#'
#' Fit <- TSQLEM(df = df,
#'               y_name = "gender",
#'               lav_syn_cfa = model_cfa,
#'               cfa_estimator = "ML",
#'               family = "binomial",
#'               link = "probit",
#'               probit_exact = TRUE)
#'
#' print(Fit)
#' coef(Fit)
#' vcov(Fit) # Stage-2 conditional covariance
#' summary(Fit)
#' # Account for Stage-1 uncertainty via nonparametric bootstrap
#' # (Increase R_boot >= 500 and set ncores > 1 in practice)
#' boot_Fit <- boot_covTSQLEM(Fit, R_boot = 20, ncores = 1, seed = 2022)
#' summary(Fit, Vcov = boot_Fit)
TSQLEM = function(df,y_name, lav_syn_cfa, B=2000, start_beta=NA, num.it=20, tol=10^-5, cfa_estimator="ML", family="binomial", link="logit", DebiasBern=TRUE, probit_exact=TRUE) {         
  if (!is.data.frame(df)) stop("Error: 'df' must be a data frame.")
  if (!is.character(lav_syn_cfa)) stop("Error: 'lav_syn_cfa' must be a character string.")
  BREAK <- 0
  
  df <- na.omit(df) 
  valid_links <- list(
    binomial = c("logit", "probit"),
    poisson  = "log",
    negbin   = "log",
    gamma    = "log"
  )
  if (!family %in% names(valid_links)) {
    stop("Error: 'family' must be one of 'binomial', 'poisson', 'negbin', or 'gamma'.")
  }
  if (!link %in% valid_links[[family]]) {
    stop(sprintf("Error: link '%s' is not supported for family '%s'.", link, family))
  }
  
  
  # =================================================================
  # 
  # =================================================================
  if (!(y_name %in% colnames(df))) {
    stop(paste("The response variable", y_name, "was not found in the dataset."))
  }
  
  #
  df_clean <- df
  df$y <- as.numeric(df[[y_name]])
  
  # If binomial, ensure it is  0/1 (converts things like 1/2)
  if (family == "binomial") {
    unique_vals <- sort(unique(df$y))
    if (length(unique_vals) == 2 && !all(unique_vals == c(0, 1))) {
      df$y <- ifelse(df$y == unique_vals[2], 1, 0)
      message(paste("Note: Binomial response", y_name, "was automatically converted to 0/1."))
    }
  }
  
  
  # =================================================================
  # 
  # =================================================================
  
  #  
  fit_ml <- try(lavaan::cfa(lav_syn_cfa, data = df, std.lv = TRUE, estimator = cfa_estimator, 
                    se="none", test="none", baseline=FALSE, h1=FALSE), silent=TRUE)
  
  # 
  if(inherits(fit_ml, "try-error") || !lavaan::lavInspect(fit_ml, "converged")) {
    fit_ml <- try(lavaan::cfa(lav_syn_cfa, data = df, std.lv = TRUE, estimator = "ML", 
                      control = list(iter.max = 5000, rel.tol = 1e-3),
                      se="none", test="none", baseline=FALSE, h1=FALSE), silent=TRUE)
  }
  
  
  if(inherits(fit_ml, "try-error") || !lavaan::lavInspect(fit_ml, "converged")) {
    warning("Measurement model failed to converge.")
    return(list(BREAK=1))
  }
  
  # 
  scores_obj <- try(lavaan::lavPredict(fit_ml, method = "regression", acov = TRUE), silent=TRUE)
  
  # 
  if(inherits(scores_obj, "try-error")) {
    scores_obj <- try(lavaan::lavPredict(fit_ml, method = "Bartlett", acov = TRUE), silent=TRUE)
  }
  
  if(inherits(scores_obj, "try-error")) {
    warning("Factor score extraction failed.")
    return(list(BREAK=1))
  }
  
  acov_ml   <- attr(scores_obj, "acov")[[1]]
  scores_ml <- as.matrix(scores_obj)
  
  lv_names <- colnames(scores_ml)
  scores_ml <- matrix(as.numeric(scores_ml), nrow = nrow(scores_ml))
  colnames(scores_ml) <- lv_names
  
  if (min(eigen(acov_ml)$values) <= 0) {
    acov_ml <- as.matrix(Matrix::nearPD(acov_ml, corr = FALSE, base.matrix = TRUE)$mat)
  }
  
  #  GLM 
  glm_fit <- try(glm(df$y ~ scores_ml, family = if(family=="gamma") Gamma(link=link) else if(family%in%c("poisson","negbin")) poisson(link=link) else binomial(link=link)), silent=TRUE)
  
  if(!inherits(glm_fit, "try-error") && !any(abs(coef(glm_fit)) > 15, na.rm=TRUE)) {
    
    eb_beta <- as.numeric(coef(glm_fit))
    eb_beta[is.na(eb_beta)] <- 0 
    dispersion_hat <- summary(glm_fit)$dispersion 
    
  } else {
    
    #  Linear Model (OLS)
    lm_fit <- try(lm(df$y ~ scores_ml), silent=TRUE)
    
    if(!inherits(lm_fit, "try-error")) {
      
      eb_beta <- as.numeric(coef(lm_fit))
      eb_beta[is.na(eb_beta)] <- 0
      
      # Extract
      ols_sigma2 <- summary(lm_fit)$sigma^2 
      mean_mu <- mean(predict(lm_fit))
      
      if (family %in% c("binomial", "poisson")) {
        dispersion_hat <- 1
      } else if (family == "gamma") {
        # Gamma dispersion phi = Var(y) / E(y)^2
        dispersion_hat <- ols_sigma2 / pmax(mean_mu^2, 1e-4) 
        
      } else if (family == "negbin") {
        
       
        disp_denom <- pmax(ols_sigma2 - mean_mu, 1e-4)
        dispersion_hat <- (mean_mu^2) / disp_denom 
      }
      
    } else {
      
      # 
      # If even OLS fails, start safely at 0.
      eb_beta <- rep(0, ncol(scores_ml) + 1)
      dispersion_hat <- 1
      
    }
  }
  
  
  # =================================================================
  
  c_N <- nrow(df); y <- as.numeric(df$y)
  beta_hat <- if(all(is.na(start_beta))) {eb_beta} else {start_beta}
  
  beta_history <- matrix(NA, nrow = num.it + 1, ncol = length(beta_hat))
  beta_history[1, ] <- beta_hat
  # Initialize Gradient Tracker
  gradient_history <- rep(NA, num.it + 1)
  etaold <- 0; it <- 1; not.converged <- TRUE  
  

  if (link %in% c("log")) {
    
    # 
    p <- ncol(scores_ml)
    Sigma_aug <- matrix(0, nrow = p + 1, ncol = p + 1)
    Sigma_aug[2:(p+1), 2:(p+1)] <- acov_ml
    X_obs <- cbind(1, scores_ml)
    
    while(it <= num.it & not.converged){
      
      # 
      latent_var_eta <- as.numeric(t(beta_hat) %*% Sigma_aug %*% beta_hat)
      latent_var_eta <- pmin(latent_var_eta, 50)
      # 
      linear_pred <- as.numeric(X_obs %*% beta_hat)
      mu0 <- exp(linear_pred + 0.5 * latent_var_eta)
      
      # 
      shift_term <- matrix(as.numeric(Sigma_aug %*% beta_hat), nrow = c_N, ncol = p + 1, byrow = TRUE)
      D0 <- as.numeric(mu0)*(X_obs + shift_term)
      
      # 
      vars <- (mu0^2) * (exp(latent_var_eta) - 1)
      
      if (family == "gamma") {
        # 
        mgf_scale <- exp(latent_var_eta) 
        
        profile_working_model_gamma <- function(log_phi) {
          # 
          V_guess <- (exp(log_phi) * (mu0^2) * mgf_scale) + vars
          sum(log(V_guess)) + sum((y - mu0)^2 / pmax(V_guess, 1e-8))
        }
        opt_res <- try(optimize(profile_working_model_gamma, interval = c(-20, 20)), silent=TRUE)
        if (!inherits(opt_res, "try-error")) dispersion_hat <- exp(opt_res$minimum)
        
        # 
        V0 <- (dispersion_hat * (mu0^2) * mgf_scale) + vars
      } else {
        V0 <- mu0 + vars
      }
      
      # 
      if (family == "negbin") {
        # 
        mgf_scale <- exp(latent_var_eta) 
        
        profile_working_model_negbin <- function(log_theta) {
          theta <- exp(log_theta)
          # 
          V_guess <- mu0 + ((mu0^2 * mgf_scale) / theta) + vars
          sum(log(V_guess)) + sum((y - mu0)^2 / pmax(V_guess, 1e-8))
        }
        opt_res <- try(optimize(profile_working_model_negbin, interval = c(-20, 20)), silent=TRUE)
        if (!inherits(opt_res, "try-error")) dispersion_hat <- exp(opt_res$minimum)
        
        # 
        V0 <- mu0 + ((mu0^2 * mgf_scale) / dispersion_hat) + vars
      }
      
      
      W <- 1 / pmax(V0, 1e-8)
      
      # 
      QL_gradient <- as.numeric(t(D0) %*% (W * (y - mu0)))
      QL_hessian  <- t(D0) %*% (D0 * W) 
      gradient_history[it] <- sum(QL_gradient^2)
      
      lambda   <- 1e-4
      raw_step <- try(as.numeric(qr.solve(QL_hessian + diag(lambda, p + 1), QL_gradient)), silent=TRUE)
      
      #
      while(inherits(raw_step, "try-error") && lambda < 10) {
        lambda <- lambda * 10
        raw_step <- try(as.numeric(qr.solve(QL_hessian + diag(lambda, p + 1), QL_gradient)), silent=TRUE)
      }
      
 
      if(inherits(raw_step, "try-error")) { 
        warning("Structural model step failed.  Returning initial estimates.")
        BREAK <- 1; break 
      }
      
      current_loss <- sum(QL_gradient^2)
      # 
      step_size <- 1.0
      max_halvings <- 5
      halving_iter <- 0
      new_beta <- beta_hat
      
      # 
      while (halving_iter <= max_halvings) {
        
        proposed_beta <- beta_hat + (step_size * raw_step)
        
        # 
        test_latent_var  <- pmin(max(0, as.numeric(t(proposed_beta) %*% Sigma_aug %*% proposed_beta)), 50)
        test_linear_pred <- as.numeric(X_obs %*% proposed_beta)
        
        #
        # 
        safe_exponent <- pmin(test_linear_pred + 0.5 * test_latent_var, 50)
        test_mu0 <- exp(safe_exponent)
        
        # 
        # 
        # NEW:
        test_D0   <- test_mu0 * (X_obs + matrix(as.numeric(Sigma_aug %*% proposed_beta), c_N, p + 1, byrow = TRUE))
        test_vars <- (test_mu0^2) * (exp(test_latent_var) - 1)
        test_V0   <- if (family == "gamma") {
          dispersion_hat * test_mu0^2 * exp(test_latent_var) + test_vars
        } else if (family == "negbin") {
          test_mu0 + (test_mu0^2 * exp(test_latent_var)) / dispersion_hat + test_vars
        } else {
          test_mu0 + test_vars
        }
        new_loss  <- sum(as.numeric(crossprod(test_D0, (y - test_mu0) / pmax(test_V0, 1e-8)))^2)
        if (is.finite(new_loss) && new_loss <= current_loss * (1 + 1e-6)) {
          new_beta <- proposed_beta # Step is stable, accept it!
          break
        } else {
          # 
          step_size <- step_size / 2
          halving_iter <- halving_iter + 1
        }
      }
      
      # 
      if (halving_iter > max_halvings) {
        new_beta <- beta_hat + (0.01 * raw_step)
      }
      # =================================================================
      

      eta <- as.numeric(D0 %*% new_beta)
      if (it > 5 && sum((eta - etaold)^2) < tol * (sum(eta^2) + 1e-8)) not.converged <- FALSE        
      beta_hat <- new_beta; etaold <- eta; it <- it + 1; beta_history[it, ] <- beta_hat    }
    
    
    latent_var_eta <- pmin(as.numeric(t(beta_hat) %*% Sigma_aug %*% beta_hat), 50)
    mu0        <- exp(as.numeric(X_obs %*% beta_hat) + 0.5 * latent_var_eta)
    shift_term <- matrix(as.numeric(Sigma_aug %*% beta_hat), nrow = c_N, ncol = p + 1, byrow = TRUE)
    D0         <- mu0 * (X_obs + shift_term)
    vars       <- (mu0^2) * (exp(latent_var_eta) - 1)
    mgf_scale  <- exp(latent_var_eta)
    V0 <- if (family == "gamma") {
      (dispersion_hat * mu0^2 * mgf_scale) + vars
    } else if (family == "negbin") {
      mu0 + ((mu0^2 * mgf_scale) / dispersion_hat) + vars
    } else {
      mu0 + vars
    }
    W           <- 1 / pmax(V0, 1e-8)
    QL_gradient <- as.numeric(crossprod(D0, W * (y - mu0)))
    QL_hessian  <- crossprod(D0, D0 * W)
    

  } else if (link == "probit" && probit_exact == TRUE) {
    

    p <- ncol(scores_ml)
    Sigma_aug <- matrix(0, nrow = p + 1, ncol = p + 1)
    Sigma_aug[2:(p+1), 2:(p+1)] <- acov_ml
    X_obs <- cbind(1, scores_ml)
    
    while(it <= num.it & not.converged){
      

      latent_var_eta <- as.numeric(t(beta_hat) %*% Sigma_aug %*% beta_hat)
      latent_var_eta <- pmin(latent_var_eta, 50) # 

      linear_pred <- as.numeric(X_obs %*% beta_hat)
      s <- sqrt(1 + latent_var_eta)
      v_star <- linear_pred / s
      mu0 <- pnorm(v_star)
      mu0_safe <- pmin(pmax(mu0, 1e-7), 1 - 1e-7)
      

      shift_term <- as.numeric(Sigma_aug %*% beta_hat)
      term1 <- X_obs / s
      term2 <- outer(linear_pred, shift_term) / (s^3)
      D0 <- as.vector(dnorm(v_star)) * (term1 - term2)
      

      V0 <- mu0_safe * (1 - mu0_safe)
      W <- 1 / pmax(V0, 1e-8)
      

      QL_gradient <- as.numeric(t(D0) %*% (W * (y - mu0)))
      QL_hessian  <- t(D0) %*% (D0 * W) 
      gradient_history[it] <- sum(QL_gradient^2)
      
      lambda   <- 1e-4
      raw_step <- try(as.numeric(qr.solve(QL_hessian + diag(lambda, p + 1), QL_gradient)), silent=TRUE)
      

      while(inherits(raw_step, "try-error") && lambda < 10) {
        lambda <- lambda * 10
        raw_step <- try(as.numeric(qr.solve(QL_hessian + diag(lambda, p + 1), QL_gradient)), silent=TRUE)
      }
      

      if(inherits(raw_step, "try-error")) { 
        warning("Structural model step failed. Returning initial estimates.")
        BREAK <- 1; break 
      }
      
      current_loss <- -sum(y * log(mu0_safe) + (1 - y) * log(1 - mu0_safe))
      
      step_size <- 1.0
      max_halvings <- 5
      halving_iter <- 0
      new_beta <- beta_hat
      
      while (halving_iter <= max_halvings) {
        
        proposed_beta <- beta_hat + (step_size * raw_step)
        
        raw_latent_var <- as.numeric(t(proposed_beta) %*% Sigma_aug %*% proposed_beta)
        test_latent_var <- max(0, raw_latent_var)
        
        test_linear_pred <- as.numeric(X_obs %*% proposed_beta)
        test_s <- sqrt(1 + test_latent_var)
        
        v_star <- pmax(pmin(test_linear_pred / test_s, 20), -20) 
        
        test_mu <- pnorm(v_star)
        test_mu_safe <- pmin(pmax(test_mu, 1e-7), 1 - 1e-7)
        
        new_loss <- -sum(y * log(test_mu_safe) + (1 - y) * log(1 - test_mu_safe))

        if (is.finite(new_loss) && new_loss <= current_loss + 1e-4) {
          new_beta <- proposed_beta 
          break
        } else {
          step_size <- step_size / 2
          halving_iter <- halving_iter + 1
        }
      }
      
      if (halving_iter > max_halvings) {
        new_beta <- beta_hat + (0.01 * raw_step)
      }

   
      eta <- as.numeric(D0 %*% new_beta)
      if (it > 5 && sum((eta - etaold)^2) < tol * (sum(eta^2) + 1e-8)) not.converged <- FALSE        
      beta_hat <- new_beta; etaold <- eta; it <- it + 1; beta_history[it, ] <- beta_hat
    }
    
    latent_var_eta <- pmin(as.numeric(t(beta_hat) %*% Sigma_aug %*% beta_hat), 50)
    linear_pred    <- as.numeric(X_obs %*% beta_hat)
    s              <- sqrt(1 + latent_var_eta)
    v_star         <- linear_pred / s
    mu0            <- pnorm(v_star)
    mu0_safe       <- pmin(pmax(mu0, 1e-7), 1 - 1e-7)
    D0             <- as.vector(dnorm(v_star)) * (X_obs / s - outer(linear_pred, as.numeric(Sigma_aug %*% beta_hat)) / s^3)
    W              <- 1 / pmax(mu0_safe * (1 - mu0_safe), 1e-8)
    QL_gradient    <- as.numeric(crossprod(D0, W * (y - mu0)))
    QL_hessian     <- crossprod(D0, D0 * W)
    
  
  } else {
    p <- ncol(scores_ml)
    group_idx <- rep(1:c_N, each = B) 
    
    LL    <- t(chol(as.matrix(acov_ml))) 
    noise <- t(LL %*%  matrix(rnorm(c_N * B * p), ncol = c_N * B))
    X_stacked <- cbind(1, scores_ml[group_idx, , drop = FALSE] + noise)
    rm(noise); gc()
    
    while(it <= num.it & not.converged){      
      all_eta <- as.numeric(X_stacked %*% beta_hat) 
      
      if (link == "logit") { all_mu <- 1/(1+exp(-all_eta)); all_deriv <- all_mu*(1-all_mu) } 
      else { all_mu <- pnorm(all_eta); all_deriv <- dnorm(all_eta) }
      
      all_mu[all_mu < 1e-5] <- 1e-5; all_mu[all_mu > 0.99999] <- 0.99999
      D0  <- rowsum(X_stacked * all_deriv, group_idx, reorder = FALSE) / B
      mu0 <- as.numeric(rowsum(all_mu, group_idx, reorder = FALSE) / B)
      
      if(DebiasBern){
        V0 <- mu0*(1-mu0) 
       
        centered_mu <- all_mu - mu0[group_idx]
        sample_var_mu <- as.numeric(rowsum(centered_mu^2, group_idx, reorder = FALSE) / (B - 1))
        
       
        Var_mu_bar <- sample_var_mu / B
        S2_Vbar_i <- ((1 - 2 * mu0)^2) * Var_mu_bar
        
        safe_V0 <- pmax(V0, 1e-6)
        W_raw <- (1 / safe_V0) - (S2_Vbar_i / (safe_V0^3))
        W <- pmax(W_raw, 1e-6)
      } else{
        V0 <- mu0*(1-mu0) 
        W <- 1 / pmax(V0, 1e-6)}
      
      QL_gradient <- as.numeric(t(D0) %*% (W * (y - mu0)))
      QL_hessian  <- t(D0) %*% (D0 * W) 
      gradient_history[it] <- sum(QL_gradient^2)
      
      lambda   <- 1e-4
      raw_step <- try(as.numeric(qr.solve(QL_hessian + diag(lambda, p + 1), QL_gradient)), silent=TRUE)
      

      while(inherits(raw_step, "try-error") && lambda < 10) {
        lambda <- lambda * 10
        raw_step <- try(as.numeric(qr.solve(QL_hessian + diag(lambda, p + 1), QL_gradient)), silent=TRUE)
      }
      
      if(inherits(raw_step, "try-error")) { 
        warning("Structural model step failed. Returning initial estimates.")
        BREAK <- 1; break 
      }
      
        mu0_safe <- pmin(pmax(mu0, 1e-7), 1 - 1e-7)
      current_loss <- -sum(y * log(mu0_safe) + (1 - y) * log(1 - mu0_safe))
      

      step_size <- 1.0
      max_halvings <- 5
      halving_iter <- 0
      new_beta <- beta_hat
      step_eta_delta <- as.numeric(X_stacked %*% raw_step)
      
     
      while (halving_iter <= max_halvings) {
        
        proposed_beta <- beta_hat + (step_size * raw_step)
        test_eta <- all_eta + (step_size * step_eta_delta)
        if (link == "logit") { 
          test_mu <- 1 / (1 + exp(-test_eta)) 
        } else { 
          test_mu <- pnorm(test_eta) 
        }
        

        test_mu_marg <- as.numeric(rowsum(test_mu, group_idx, reorder = FALSE) / B)
        test_mu_safe <- pmin(pmax(test_mu_marg, 1e-7), 1 - 1e-7)
        

        new_loss <- -sum(y * log(test_mu_safe) + (1 - y) * log(1 - test_mu_safe))
        
  
        if (is.finite(new_loss) && new_loss <= current_loss + 1e-4) {
          new_beta <- proposed_beta #
          break
        } else {
  
          step_size <- step_size / 2
          halving_iter <- halving_iter + 1
        }
      }
      
    
      if (halving_iter > max_halvings) {
        new_beta <- beta_hat + (0.01 * raw_step)
      }

      
      eta <- as.numeric(D0 %*% new_beta)
      if (it > 5 && sum((eta - etaold)^2) < tol * (sum(eta^2) + 1e-8)) not.converged <- FALSE        
      beta_hat <- new_beta; etaold <- eta; it <- it + 1; beta_history[it, ] <- beta_hat
    }
    
    all_eta <- as.numeric(X_stacked %*% beta_hat) 
    
    if (link == "logit") { all_mu <- 1/(1+exp(-all_eta)); all_deriv <- all_mu*(1-all_mu) } 
    else { all_mu <- pnorm(all_eta); all_deriv <- dnorm(all_eta) }
    
    all_mu[all_mu < 1e-5] <- 1e-5; all_mu[all_mu > 0.99999] <- 0.99999
    D0  <- rowsum(X_stacked * all_deriv, group_idx, reorder = FALSE) / B
    mu0 <- as.numeric(rowsum(all_mu, group_idx, reorder = FALSE) / B)
    
    if(DebiasBern){
      V0 <- mu0*(1-mu0) 
      
      centered_mu <- all_mu - mu0[group_idx]
      sample_var_mu <- as.numeric(rowsum(centered_mu^2, group_idx, reorder = FALSE) / (B - 1))
      
      
      Var_mu_bar <- sample_var_mu / B
      S2_Vbar_i <- ((1 - 2 * mu0)^2) * Var_mu_bar
      
      safe_V0 <- pmax(V0, 1e-6)
      W_raw <- (1 / safe_V0) - (S2_Vbar_i / (safe_V0^3))
      W <- pmax(W_raw, 1e-6)
    } else{
      V0 <- mu0*(1-mu0) 
      W <- 1 / pmax(V0, 1e-6)}
    
    QL_gradient <- as.numeric(t(D0) %*% (W * (y - mu0)))
    QL_hessian  <- t(D0) %*% (D0 * W) 
    
  }
  
  if (not.converged) BREAK <- 1L
  if (it <= length(gradient_history) && is.na(gradient_history[it])) {
    gradient_history[it] <- sum(QL_gradient^2)
  }
  
  names(beta_hat) <- c("Intercept", lv_names)
  colnames(beta_history) <- c("Intercept", lv_names)
  
  V_beta <- try(solve(QL_hessian + diag(1e-8, ncol(QL_hessian))), silent = TRUE)
  if (inherits(V_beta, "try-error")) {
    V_beta <- matrix(NA_real_, length(beta_hat), length(beta_hat))
  } else {
    dimnames(V_beta) <- list(names(beta_hat), names(beta_hat))
  }
  
  res <- list(
    beta_hat = beta_hat, V_beta = V_beta, dispersion_hat = dispersion_hat,
    BREAK = BREAK, Num.it = (it - 1L), converged = !not.converged,
    eb_beta = eb_beta,
    beta_history = beta_history[1:it, , drop = FALSE],
    gradient_history = gradient_history[1:it],
    scores = scores_ml, cov_scores = acov_ml,
    y = y, n = c_N, family = family, link = link,
    call = match.call(),
    data = df_clean, y_name = y_name, lav_syn_cfa = lav_syn_cfa,
    B = B, num.it = num.it, tol = tol, cfa_estimator = cfa_estimator,
    DebiasBern = DebiasBern, probit_exact = probit_exact
  )
  class(res) <- "TSQLEM"
  return(res)   
}

















