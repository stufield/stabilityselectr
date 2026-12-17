
.check_perm <- function(x) {
  stopifnot(
    "`x` must be a `stab_sel` object."         = is_stab_sel(x),
    "`x` must be created with `n_perm > 0`."   = x$perm_data,
    "`x` is missing permuted (null) data."     = !is.null(x$permpath_list)
  )
}

#' @importFrom stats runif
#' @noRd
.calcW <- function(p, alpha, Pw, kernel) {
  if ( is.na(Pw) && kernel != "cox" ) {
    W <- runif(p, alpha, 1.0)
  } else {
    W    <- rep(1.0, length = p)
    draw <- runif(p)
    # as per the paper (RKD: 2013-11-08)
    alpha_star <- ifelse(kernel %in% c("ridge", "lasso"), 1.0 / alpha, alpha)
    W[draw < Pw] <- alpha_star
  }
  W
}

#' Check for `stabpath_matrix` "type"
#'   internal for trapping bad objects.
#' @noRd
is_stabpath_matrix <- function(x) {
  inherits(x, "matrix") &     # it's a matrix class
    !is.null(rownames(x)) &   # has rownames (features)
    ncol(x) > 10L &           # has more than 10 iterations
    sum(is.na(x)) == 0 &      # no NAs
    sum(x < 0) == 0 &         # all in [0,1]
    sum(x > 1) == 0
}

get_cores <- function() {
  sys_ok <- grepl("linux|darwin", R.version$os)   # linux or MacOS?
  chk    <- Sys.getenv("_R_CHECK_LIMIT_CORES_")   # CRAN CHECK variable
  if ( !sys_ok ) {
    signal_info(
      "Windows detected. Continuing with `cores = 1L`."
    )
    1L
  } else if ( nzchar(chk) && chk == "TRUE" ) {
    2L   # use 2 cores in CRAN/Travis/AppVeyor
  } else if ( identical(Sys.getenv("TESTTHAT"), "true") ) {
    2L   # use 2 cores if testing
  } else {
    max(1L, parallel::detectCores() - 2L) # leave 2 cores for system
  }
}

# Restore the kinds returned by `RNGkind()`:
#   Same as the unexported `withr:::restore_rng_kind()`, copied
#   here so installation does not depend on a private withr function.
#   - `kind` is the 3 element vector from `RNGkind()`, i.e. the kind,
#      the normal kind, and the sample kind.
.restore_rng_kind <- function(kind) {
  RNGkind(kind[[1L]], normal.kind = kind[[2L]])
  sample_kind <- kind[[3L]]
  if ( identical(sample_kind, "Rounding") ) {
    # R warns that the "Rounding" sampler is non-uniform
    suppressWarnings(RNGkind(sample.kind = sample_kind))
  } else {
    RNGkind(sample.kind = sample_kind)
  }
  invisible(NULL)
}

#' Is `x` a single non-missing number in `[lo, hi]`
#' @noRd
.is_num1 <- function(x, lo = -Inf, hi = Inf, whole = FALSE) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && x >= lo && x <= hi &&
    (!whole || x == round(x))
}

#' Run `parallel::mclapply()` and stop if any worker failed
#'
#' `mclapply()` does not stop when a worker errors. It returns the
#'   `try-error` (or `NULL` if the worker died) in place of the result and
#'   gives only a warning. The caller then fails far from the cause, or
#'   worse, returns a silently wrong result. Re-throw the first worker error.
#'
#' @param X A vector to iterate over.
#' @param FUN A function applied to each element of `X`.
#' @param n_cores `integer(1)`. The number of cores.
#' @return A list of results, as for [parallel::mclapply()].
#' @noRd
.mclapply_stop <- function(X, FUN, n_cores) {
  res <- mclapply(X, FUN, mc.set.seed = FALSE, mc.cores = n_cores)
  failed <- vapply(res, function(.r) {
    inherits(.r, "try-error") || is.null(.r)
  }, NA)
  if ( any(failed) ) {
    err <- res[[which(failed)[1L]]]
    msg <- if ( inherits(err, "try-error") ) {
      conditionMessage(attr(err, "condition"))
    } else {
      "the worker process died without a result"
    }
    stop("Failed in ", value(sum(failed)), " of ", value(length(res)),
         " parallel iterations: ", msg, call. = FALSE)
  }
  res
}

#' Internal for calculating the AUC for all stability paths
#'   using the trapezoidal rule. Must use `abs()` because decreasing.
#'
#' @param x A `stabpath_matrix` entry of a `stab_path` object.
#'
#' @param values A vector of values to iterate over,
#'   typically `lambda_norm` (`lambda / max(lambda)`).
#'
#' @importFrom utils head tail
#' @noRd
calc_path_auc <- function(x, values) {
  stopifnot(
    "`x` must be a `stability path matrix`." = is_stabpath_matrix(x)
  )
  auc_trapz <- function(x, y) {
    sum(abs(diff(x)) * (head(y, -1L) + tail(y, -1L)) / 2)
  }
  apply(x, 1L, auc_trapz, x = values)
}

log_rfu <- function(x) {
  cls <- class(x)
  cols <- utils::getFromNamespace("get_analytes", "helpr")(x)
  for ( i in cols ) x[[i]] <- log10(x[[i]])
  structure(x, class = cls)
}

col_palette <- c(
  purple     = "#24135F",
  lightgreen = "#00A499",
  lightgrey  = "#707372",
  magenta    = "#840B55",
  lightblue  = "#006BA6",
  yellow     = "#D69A2D",
  darkgreen  = "#007A53",
  darkblue   = "#1B365D",
  darkgrey   = "#54585A",
  blue       = "#004C97"
)
