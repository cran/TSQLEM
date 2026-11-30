#' Nonparametric Bootstrap Covariance for TSQLEM Objects
#'
#' @description
#' Estimates the variance-covariance matrix of the estimated structural
#' parameters in a fitted \code{\link{TSQLEM}} model via parallel nonparametric
#' bootstrap.
#'
#' @param object A fitted \code{TSQLEM} object.
#' @param R_boot Integer number of bootstrap replications (default \code{200}).
#' @param ncores Integer number of CPU cores for parallel execution via a
#'   cross-platform PSOCK cluster (default \code{1}).
#' @param seed Optional integer seed for reproducible resampling.
#' @param B Optional integer overriding the number of Monte Carlo draws inside
#'   bootstrap replicates. Defaults to \code{object$B}.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{VCOV}: The \eqn{(p+1) \times (p+1)} bootstrap covariance matrix.
#'   \item \code{SE}: Named numeric vector of bootstrap standard errors.
#'   \item \code{boot_beta}: Matrix of converged bootstrap parameter estimates
#'     (rows = replicates, columns = parameters).
#'   \item \code{n_converged}: Number of converged bootstrap replicates.
#'   \item \code{R_boot}: Total number of requested bootstrap replicates.
#' }
#'
#' @importFrom parallel makePSOCKcluster stopCluster clusterSetRNGStream clusterExport parLapply
#' @importFrom stats cov
#' @export
boot_covTSQLEM <- function(object, R_boot = 200, ncores = 1, seed = NULL, B = NULL) {
  if (!inherits(object, "TSQLEM")) {
    stop("Error: 'object' must be a fitted TSQLEM object.")
  }
  if (is.null(object$data) || is.null(object$lav_syn_cfa)) {
    stop("Error: Fitted TSQLEM object does not contain stored data or CFA syntax.")
  }
  
  # 
  if (!is.null(seed) && as.integer(ncores) <= 1L) {
    set.seed(seed)
  }
  
  df_orig       <- object$data
  n_obs         <- nrow(df_orig)
  y_name        <- object$y_name
  lav_syn_cfa   <- object$lav_syn_cfa
  B_use         <- if (is.null(B)) object$B else B
  start_beta    <- as.numeric(object$beta_hat)
  num.it        <- object$num.it
  tol           <- object$tol
  cfa_estimator <- object$cfa_estimator
  family        <- object$family
  link          <- object$link
  DebiasBern    <- object$DebiasBern
  probit_exact  <- object$probit_exact
  coef_names    <- names(object$beta_hat)
  
  one_boot <- function(b) {
    idx     <- sample.int(n_obs, n_obs, replace = TRUE)
    df_boot <- df_orig[idx, , drop = FALSE]
    
    fit_boot <- suppressMessages(suppressWarnings(try(
      TSQLEM(
        df            = df_boot,
        y_name        = y_name,
        lav_syn_cfa   = lav_syn_cfa,
        B             = B_use,
        start_beta    = start_beta,
        num.it        = num.it,
        tol           = tol,
        cfa_estimator = cfa_estimator,
        family        = family,
        link          = link,
        DebiasBern    = DebiasBern,
        probit_exact  = probit_exact
      ),
      silent = TRUE
    )))
    
    if (!inherits(fit_boot, "try-error") &&
        (is.null(fit_boot$BREAK) || fit_boot$BREAK == 0)) {
      return(as.numeric(fit_boot$beta_hat))
    }
    return(NULL)
  }
  
  ncores <- as.integer(ncores)
  if (is.na(ncores) || ncores < 1L) ncores <- 1L
  
  if (ncores == 1L) {
    boot_list <- lapply(seq_len(R_boot), one_boot)
  } else {
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = seed)
    
    fn_env <- environment(boot_covTSQLEM)
    if (exists("TSQLEM", envir = fn_env, mode = "function", inherits = TRUE)) {
      parallel::clusterExport(cl, varlist = "TSQLEM", envir = fn_env)
    }
    
    boot_list <- parallel::parLapply(cl, seq_len(R_boot), one_boot)
  }
  
  boot_list   <- Filter(Negate(is.null), boot_list)
  n_converged <- length(boot_list)
  
  if (n_converged < 2L) {
    stop("Error: Fewer than 2 bootstrap replicates converged.")
  }
  if (n_converged / R_boot < 0.90) {
    warning(sprintf(
      "Only %d / %d (%.1f%%) bootstrap replicates converged.",
      n_converged, R_boot, 100 * n_converged / R_boot
    ))
  }
  
  boot_mat <- do.call(rbind, boot_list)
  VCOV     <- stats::cov(boot_mat)
  SE       <- sqrt(pmax(diag(VCOV), 0))
  
  if (!is.null(coef_names)) {
    colnames(boot_mat) <- coef_names
    dimnames(VCOV)     <- list(coef_names, coef_names)
    names(SE)          <- coef_names
  }
  
  list(
    VCOV        = VCOV,
    SE          = SE,
    boot_beta   = boot_mat,
    n_converged = n_converged,
    R_boot      = R_boot
  )
}


#' Extract Variance-Covariance Matrix from a TSQLEM Object
#'
#' @description
#' Extracts either the covariance matrix assuming Stage-1 is known
#' (\code{conditional = TRUE}, default) or the nonparametric
#' bootstrap covariance matrix accounting for Stage-1 measurement uncertainty
#' (\code{conditional = FALSE}).
#'
#' @param object A fitted \code{TSQLEM} object.
#' @param conditional Logical; if \code{TRUE} (default), returns
#'   \code{object$V_beta} (Stage-1 known). If
#'   \code{FALSE}, runs \code{\link{boot_covTSQLEM}} to account for Stage-1
#'   uncertainty.
#' @param R_boot Integer number of bootstrap replications when
#'   \code{conditional = FALSE} (default \code{200}).
#' @param ncores Integer number of CPU cores for parallel bootstrap (default \code{1}).
#' @param seed Optional integer seed for reproducible bootstrap resampling.
#' @param ... Additional arguments passed to \code{\link{boot_covTSQLEM}}.
#'
#' @return A \eqn{(p+1) \times (p+1)} variance-covariance matrix.
#' @export
vcov.TSQLEM <- function(object, conditional = TRUE, R_boot = 200,
                        ncores = 1, seed = NULL, ...) {
  if (conditional) {
    message("Note: Returning Stage-2 conditional covariance (Stage-1 uncertainty not accounted for). Set conditional = FALSE for bootstrap covariance.")
    return(object$V_beta)
  }
  boot_covTSQLEM(object, R_boot = R_boot, ncores = ncores, seed = seed, ...)$VCOV
}


#' Extract Structural Coefficients from a TSQLEM Object
#'
#' @param object A fitted \code{TSQLEM} object.
#' @param ... Additional arguments (currently unused).
#'
#' @return A named numeric vector of estimated structural parameters.
#' @export
coef.TSQLEM <- function(object, ...) {
  object$beta_hat
}


#' Print Method for TSQLEM Objects
#'
#' @param x A fitted \code{TSQLEM} object.
#' @param digits Minimum number of significant digits to print (default \code{4}).
#' @param ... Additional arguments passed to \code{\link[base]{print.default}}.
#'
#' @return Invisibly returns \code{x}.
#' @export
print.TSQLEM <- function(x, digits = 4, ...) {
  cat("\nTSQLEM Generalized Structural Equation Model\n")
  cat("Family:", x$family, "( link =", x$link, ")   Outcome:", x$y_name, "\n")
  
  if (!is.null(x$beta_hat)) {
    cat("\nStructural Coefficients:\n")
    print.default(format(x$beta_hat, digits = digits), print.gap = 2L, quote = FALSE)
  }
  
  if (!is.null(x$dispersion_hat) && !is.na(x$dispersion_hat) &&
      x$family %in% c("gamma", "negbin")) {
    disp_label <- if (x$family == "negbin") "Theta (size)" else "Dispersion"
    cat(sprintf("\n%s: %s   ", disp_label, format(x$dispersion_hat, digits = digits)))
  } else {
    cat("\n")
  }
  
  conv_flag <- if (!is.null(x$converged)) x$converged else (x$BREAK == 0)
  cat(sprintf("n = %d   Converged: %s (%d iterations)\n\n", x$n, conv_flag, x$Num.it))
  invisible(x)
}


#' Summary Method for TSQLEM Objects
#'
#' @description
#' Prints a summary table of structural parameter estimates, standard errors,
#' \eqn{z}-statistics, \eqn{p}-values, and 95\% confidence intervals. Standard
#' errors can be computed either from the conditional covariance
#' (\code{stage1 = FALSE}, default) or by accounting for Stage-1 measurement
#' uncertainty via nonparametric bootstrap (\code{stage1 = TRUE} or by supplying
#' a pre-computed bootstrap covariance matrix via \code{Vcov}).
#'
#' @param object A fitted \code{TSQLEM} object.
#' @param Vcov Optional precomputed variance-covariance matrix (e.g., from
#'   \code{vcov(object, conditional = FALSE)} or \code{boot_covTSQLEM(object)$VCOV}).
#'   Overrides \code{stage1} when supplied.
#' @param stage1 Logical; if \code{FALSE} (default), uses conditional
#'   covariance \code{object$V_beta} (Stage-1 uncertainty not accounted for).
#'   If \code{TRUE}, runs \code{\link{boot_covTSQLEM}} to account for Stage-1
#'   uncertainty in standard errors, \eqn{p}-values, and confidence intervals.
#' @param R_boot Integer number of bootstrap replications when
#'   \code{stage1 = TRUE} (default \code{200}).
#' @param ncores Integer number of CPU cores when \code{stage1 = TRUE}
#'   (default \code{1}).
#' @param seed Optional integer seed when \code{stage1 = TRUE}.
#' @param ... Additional arguments passed to \code{\link{boot_covTSQLEM}}.
#'
#' @return Invisibly returns a list containing the coefficient matrix
#'   (\code{coefficients}) and the covariance matrix used (\code{Vcov}).
#'
#' @importFrom stats pnorm printCoefmat
#' @export
summary.TSQLEM <- function(object, Vcov = NULL, stage1 = FALSE,
                           R_boot = 200, ncores = 1, seed = NULL, ...) {
  if (!is.null(Vcov)) {
      V_use   <- if (is.list(Vcov) && !is.null(Vcov$VCOV)) Vcov$VCOV else Vcov
    se_note = NULL
  } else if (isTRUE(stage1)) {
    b_res   <- boot_covTSQLEM(object, R_boot = R_boot, ncores = ncores, seed = seed, ...)
    V_use   <- b_res$VCOV
    se_note <- sprintf(
      "Nonparametric bootstrap: (%d/%d converged).",
      b_res$n_converged, b_res$R_boot
    )
  } else {
    V_use   <- object$V_beta
    se_note <- "Standard errors are conditional only (Stage-1 uncertainty not accounted for)."
  }
  
  cat("\n--- TSQLEM Generalized Structural Equation Model ---")
  cat("\nSample Size    :", object$n)
  cat("\nOutcome        :", object$y_name)
  cat("\nFamily / Link  :", object$family, "/", object$link)
  cat("\nCFA Estimator  :", object$cfa_estimator)
  conv_flag <- if (!is.null(object$converged)) object$converged else (object$BREAK == 0)
  cat("\nConverged      :", conv_flag, sprintf("(%d iterations)", object$Num.it))
  
  if (!is.null(object$dispersion_hat) && !is.na(object$dispersion_hat) &&
      object$family %in% c("gamma", "negbin")) {
    disp_label <- if (object$family == "negbin") "Theta (size)   :" else "Dispersion     :"
    cat(sprintf("\n%s %.5f", disp_label, object$dispersion_hat))
  }
  
  est      <- object$beta_hat
  se       <- sqrt(pmax(diag(V_use), 0))
  z_val    <- est / se
  p_val    <- 2 * stats::pnorm(-abs(z_val))
  ci_lower <- est - 1.96 * se
  ci_upper <- est + 1.96 * se
  
  coef_mat <- cbind(
    Estimate     = est,
    `Std. Error` = se,
    `z value`    = z_val,
    `Pr(>|z|)`   = p_val,
    `2.5 %`      = ci_lower,
    `97.5 %`     = ci_upper
  )
  rownames(coef_mat) <- names(est)
  
  cat("\n\nStructural Coefficients:\n")
  if(!is.null(se_note ))cat("Note:", se_note, "\n\n")
  stats::printCoefmat(coef_mat, digits = 4, signif.stars = TRUE, na.print = "NA")
  cat("\n")
  
  invisible(list(coefficients = coef_mat, Vcov = V_use))
}