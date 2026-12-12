# =============================================================================
# Replicated simulation for report section 5.2
# Repeats the ITRSelect simulation R times and reports, per method:
#   test accuracy, regret, true/false positive rate, exact recovery, X3 selected
# Output: sim_results_by_rep.csv (one row per method per replicate)
#         sim_results_table.csv  (mean and Monte Carlo SE; the report table)
# =============================================================================

library(ITRSelect)

# ---- Settings -----------------------------------------------------------------
R       <- 20      # number of simulated datasets. Run R <- 2 first to time it.
n       <- 200
p       <- 1000
n_test  <- 1000     # fresh units for out-of-sample accuracy and regret
n_cores <- 11        # >1 uses parallel::mclapply (Mac/Linux only; ignored on Windows)
seed0   <- 1000     # replicate r uses seed seed0 + r

# ---- Helpers ------------------------------------------------------------------
# Indices of covariates with nonzero coefficients in the first-stage rule.
# PAL adds an intercept, so beta may have length p + 1 (intercept assumed first).
selected_set <- function(fit) {
  b <- drop(as.matrix(fit$beta1.est))
  if (length(b) == p + 1) b <- b[-1]
  which(b != 0)
}

rec_rule <- function(fit, Xmat) as.integer(drop(TR(fit, x1 = Xmat, stage = 1)))

score <- function(method, rec_train, rec_test, sel,
                  dstar_train, dstar_test, ctrue_test) {
  data.frame(
    method     = method,
    acc_train  = mean(rec_train == dstar_train),
    acc_test   = mean(rec_test == dstar_test),
    regret     = mean(abs(ctrue_test) * (rec_test != dstar_test)),
    tpr        = if (is.null(sel)) NA_real_ else mean(c(1, 2) %in% sel),
    fpr        = if (is.null(sel)) NA_real_ else sum(sel > 2) / (p - 2),
    exact      = if (is.null(sel)) NA_real_ else as.numeric(setequal(sel, c(1, 2))),
    x3_selected = if (is.null(sel)) NA_real_ else as.numeric(3 %in% sel),
    n_selected = if (is.null(sel)) NA_real_ else length(sel)
  )
}

# ---- One replicate ----------------------------------------------------------------
one_rep <- function(r) {
  set.seed(seed0 + r)
  
  # Training data (same model as the report's Section 2)
  X <- matrix(rnorm(n * p), n, p); colnames(X) <- paste0("X", 1:p)
  A <- rbinom(n, 1, 0.5)
  Y <- 1 + X[, 1] * X[, 3] + A * (X[, 1] + X[, 2]) + 0.5 * rnorm(n)
  
  # Independent test data: truth is known, so no outcomes are needed
  Xt <- matrix(rnorm(n_test * p), n_test, p); colnames(Xt) <- colnames(X)
  ctrue_test  <- Xt[, 1] + Xt[, 2]
  dstar_test  <- as.integer(ctrue_test > 0)
  dstar_train <- as.integer(X[, 1] + X[, 2] > 0)
  
  out <- list()
  add <- function(method, fit, sel_ok = TRUE) {
    out[[method]] <<- score(method, rec_rule(fit, X), rec_rule(fit, Xt),
                            if (sel_ok) selected_set(fit) else NULL,
                            dstar_train, dstar_test, ctrue_test)
  }
  
  # PAL: fit BIC first, then reuse its propensity and baseline estimates so the
  # three criteria differ only in how the penalty level is chosen (and run faster)
  fit_bic <- tryCatch(PAL.fit(y = Y, x1 = X, a1 = A, IC = "BIC"), error = function(e) e)
  if (!inherits(fit_bic, "error")) {
    add("PAL (BIC)", fit_bic)
    ctrl <- PAL.control(pi1.est = drop(fit_bic$pi1.est), h1.est = drop(fit_bic$h1.est))
    for (ic in c("CIC", "VIC")) {
      f <- tryCatch(PAL.fit(y = Y, x1 = X, a1 = A, IC = ic, control = ctrl),
                    error = function(e) e)
      if (!inherits(f, "error")) add(paste0("PAL (", ic, ")"), f)
    }
  }
  
  fit_sas <- tryCatch(SAS.fit(y = Y, x1 = X, a1 = A, step = floor(n / log(n))),
                      error = function(e) e)
  if (!inherits(fit_sas, "error")) add("SAS", fit_sas)
  
  # Reference rules (no selection metrics)
  out[["Treat all"]]  <- score("Treat all",  rep(1L, n), rep(1L, n_test), NULL,
                               dstar_train, dstar_test, ctrue_test)
  out[["Treat none"]] <- score("Treat none", rep(0L, n), rep(0L, n_test), NULL,
                               dstar_train, dstar_test, ctrue_test)
  
  cbind(rep = r, do.call(rbind, out))
}

# ---- Run ---------------------------------------------------------------------------
run <- if (n_cores > 1 && .Platform$OS.type != "windows")
  function(f) parallel::mclapply(seq_len(R), f, mc.cores = n_cores) else
    function(f) lapply(seq_len(R), function(r) { message("Replicate ", r, " of ", R); f(r) })

t0 <- Sys.time()
res <- do.call(rbind, run(one_rep))
message("Elapsed: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " minutes")

write.csv(res, "sim_results_by_rep.csv", row.names = FALSE)

# ---- Summary table: mean (Monte Carlo SE) per method ------------------------------------
methods <- c("PAL (BIC)", "PAL (CIC)", "PAL (VIC)", "SAS", "Treat all", "Treat none")
metrics <- c(acc_test = "Accuracy (test)", regret = "Regret", tpr = "True positive rate",
             fpr = "False positive rate", exact = "Exact recovery",
             x3_selected = "X3 selected", n_selected = "Covariates selected")

fmt <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("n/a")
  sprintf("%.3f (%.3f)", mean(x), sd(x) / sqrt(length(x)))
}
tab <- do.call(rbind, lapply(methods, function(m) {
  d <- res[res$method == m, ]
  data.frame(Method = m, `Datasets used` = nrow(d),
             t(vapply(names(metrics), \(k) fmt(d[[k]]), character(1))),
             check.names = FALSE)
}))
names(tab)[-(1:2)] <- metrics
print(tab, row.names = FALSE)
write.csv(tab, "sim_results_table.csv", row.names = FALSE)

# Sanity check: with a randomized 0.5 treatment, Treat all/none should give
# accuracy near 0.50 and regret near sqrt(2) / sqrt(2 * pi) = 0.564
cat("\nExpected reference regret:", round(sqrt(2) / sqrt(2 * pi), 3), "\n")
