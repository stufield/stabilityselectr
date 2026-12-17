
#' @describeIn calc_emp_fdr
#'   Plot the permutation paths for a `stab_sel` object.
#'   These paths are the stability selection paths
#'   of the `n` class scrambled permutations, i.e. the null.
#'
#' @param which `integer(1)`. Which of the null hypothesis
#'   permuted stability paths to plot.
#'
#' @examples
#' # Plot the permuted data individually
#' plot_permuted_data(ss, 3L)   # choose 3rd permutation
#' @importFrom graphics plot
#' @export
plot_permuted_data <- function(x, which = NULL, ...) {
  stopifnot(
    "`x` must be a `stab_sel` object." = is_stab_sel(x),
    "`x` must have permuted data. Please set `n_perm`." = x$perm_data
  )
  L <- length(x$permpath_list)
  if ( is.null(which) ) {
    if ( !interactive() ) {
      stop("Please pass `which =` in a non-interactive session.",
           call. = FALSE)
    }
    idx <- readline(
             paste(
               "Which of the", L, "permuted null stability",
               "paths do you want to plot (integer)? "
             )
           )
    which <- as.numeric(idx)
  }
  if ( length(which) != 1L || is.na(which) || which < 1 || which > L ||
       which != round(which) ) {
    stop( "Must choose a single whole number in [1, ", L, "].", call. = FALSE)
  }
  x$lambda          <- x$perm_lambda
  x$stabpath_matrix <- x$permpath_list[[which]]
  # No further permutations of the null: skip the (slow) empirical FDR
  #   in `summary()` and the permutation cutoff lines in the plot
  x$perm_data       <- FALSE
  plot(x, add_perm = FALSE, ...)
}
