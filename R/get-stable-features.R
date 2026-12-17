#' Calculate Stable Features
#'
#' Returns a tibble of all features with a maximum
#'   selection probability greater than a minimum threshold.
#'
#' A "stable feature" is defined as a feature with a maximum selection
#'   probability greater than a supplied threshold. Features that satisfy
#'   this criterion are returned along with the maximum selection probability
#'   and the upper bound on the false discovery rate.
#'   This false discovery rate bound is only defined for `thresh > 0.5`,
#'   it is otherwise undefined.
#'
#' *IMPORTANT!* If you pass to the `matrix` method, there
#'   is no permutation analysis performed, i.e. no `$EmpFDR` column
#'   in the returned tibble. This calculation is time consuming
#'   and is not always desired. This method offers the
#'   user a control mechanism for the output behavior.
#'
#' @param x An `stab_sel` class object OR a matrix containing
#'   selection probabilities, i.e. the `stabpath_matrix` entry
#'   of a `stab_sel` object.
#'
#' @param thresh `numeric(1)` in \verb{[0, 1]}. the minimum
#'   selection probability threshold.
#'   In some instances this value can also be a vector, but is
#'   generally a scalar > 0.50 for [get_stable_features()].
#'
#' @param add_features `character(n)`. A string of additional features
#'   to *force* into the resulting table, irrespective of their
#'   threshold. Used mostly in the S3 plot method to see a given
#'   stability path of a feature not meeting a threshold cutoff.
#'   Must be exact string match.
#'
#' @param warn `logical(1)`. Should warnings be triggered if no stable
#'   features were found at the specified threshold OR if the
#'   FDR upper bound is undefined at thresholds `<= 0.5`?
#'
#' @return A 2-3 column tibble containing maximum selection
#'   probabilities, AUC, and FDR upper bounds (when appropriate),
#'   see `Details`.
#'
#' @seealso [stability_selection()]
#' @author Stu Field
#'
#' @examples
#' # logistic regression
#' n_feat      <- 20
#' n_samples   <- 100
#' x           <- matrix(rnorm(n_feat * n_samples), n_samples, n_feat)
#' colnames(x) <- paste0("feat", "_", head(letters, n_feat))
#' y           <- sample(1:2, n_samples, replace = TRUE)
#'
#' stab_sel <- stability_selection(x, y, r_seed = 101)
#'
#' # Stable features at `thresh =`
#' get_stable_features(stab_sel, 0.75)
#'
#' get_stable_features(stab_sel, c(0.75, 0.9))
#' @export
get_stable_features <- function(x, thresh, add_features, warn) {
  UseMethod("get_stable_features")
}

#' @noRd
#' @export
get_stable_features.default <- function(x, thresh, add_features, warn) {
  stop(
    "Couldn't find a S3 method for this class object: ",
    value(class(x)),
    call. = FALSE
  )
}

#' @noRd
#' @export
get_stable_features.stab_sel <- function(x, thresh = 0.75,
                                         add_features = NULL,
                                         warn = interactive()) {

  # pass thru to S3 matrix method
  df <- get_stable_features(
    x$stabpath_matrix,
    thresh       = thresh,
    add_features = add_features,
    warn         = warn
  )

  # the next part is key:
  # it only happens in the `get_stable_features.stab_sel()` method.
  # in the `get_stable_features.matrix()` method we do *not*
  # calculate empirical FDRs; this saves time when not desired and
  # provides a method to control the behavior
  if ( x$perm_data ) {
    df <- lapply(df, function(pi_df) {
        if ( nrow(pi_df) == 0L ) {
          pi_df$EmpFDR <- NULL
        } else {
          denom <- seq_len(nrow(pi_df)) # unsure which is correct
          denom <- nrow(pi_df)          # use this for now (sgf)
          pi_df$EmpFDR <- calc_emp_fdr(x,
                                       thresh_seq = pi_df$MaxSelectProb,
                                       warn = FALSE) / denom
        }
        pi_df
      })
  }
  df
}

#' The S3 matrix method
#'
#' **This is the main workhorse**
#'
#' @importFrom dplyr filter arrange desc mutate row_number
#' @importFrom tibble as_tibble
#' @noRd
#' @export
get_stable_features.matrix <- function(x, thresh = 0.75,
                                       add_features = NULL,
                                       warn = interactive()) {

  if ( !is_stabpath_matrix(x) ) {
    stop(
      "The object `x` passed to `get_stable_features()` does not appear to be ",
      "a 'stabpath_matrix'-like object (", value(class(x)), ") ...\n",
      "Are you sure this is a matrix of stability paths?", call. = FALSE
    )
  }
  if ( !is.numeric(thresh) || length(thresh) == 0L || anyNA(thresh) ||
       any(thresh < 0 | thresh > 1) ) {
    stop(
      "`thresh` must be numeric in [0, 1] with no missing values.",
      call. = FALSE
    )
  }

  base_fn <- function(x, pi, add_features) {
    # within this function internal, thresh == pi
    df <- data.frame(MaxSelectProb = apply(x, 1, max)) |> rn2col("feature")
    df <- dplyr::arrange(df, desc(MaxSelectProb)) |>
      dplyr::filter(MaxSelectProb >= pi | feature %in% add_features)

    if ( nrow(df) == 0L ) {
      if ( warn ) {
        warning(
          "No stable features at `thresh = ", value(round(pi, 3L)), "`",
          call. = FALSE)
      }
      df$FDR_bound <- numeric(0)
    } else if ( pi <= 0.5 ) {
      if ( warn ) {
        warning("FDR upper bound not defined for `thresh <= 0.5`",
                call. = FALSE)
      }
      df$FDR_bound <- NA_real_
    } else {
      df$FDR_bound <- seq_len(nrow(df)) / nrow(x)^2 / (2 * pi - 1)
    }
    as_tibble(df)
  }

  setNames(thresh, paste0("thresh_", thresh)) |>
    lapply(base_fn, x = x, add_features = add_features)
}
