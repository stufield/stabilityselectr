# Changelog

## stabilityselectr (development version)

- 

## stabilityselectr 0.3.0

### Breaking changes

No function is removed or renamed, and no signature changes. These calls
used to run (or gave a wrong result) and now stop with an error, or give
a different result:

| Call | Before | Now |
|----|----|----|
| [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md) with `n_iter = 0`, or a non-whole `n_iter` or `n_perm` | Ran 2 iterations and divided by 0 (`NaN`), or ran | Error |
| [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md) with `x` that has no, empty, or duplicated column names | An object that [`summary()`](https://rdrr.io/r/base/summary.html), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and [`get_stable_features()`](https://stufield.github.io/stabilityselectr/dev/reference/get_stable_features.md) could not use | Error |
| [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md) with `alpha` outside (0, 1\] (not PCA), `Pw` outside \[0, 1\], or `n_perm < 0` | Ran | Error |
| [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md) with `y` of the wrong length, for the PCA kernels | Ran | Error |
| [`get_stable_features()`](https://stufield.github.io/stabilityselectr/dev/reference/get_stable_features.md), [`summary()`](https://rdrr.io/r/base/summary.html), [`calc_emp_fdr()`](https://stufield.github.io/stabilityselectr/dev/reference/calc_emp_fdr.md), and the plots with `thresh` that is `NA`, below 0, or above 1 | An empty or odd table | Error |
| [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md) with `k` of 1, not whole, or at least half the samples, or a bad `n_iter` | `k = 1` ran; a large `k` gave a 1-row table of nonsense | Error |
| [`plot_permuted_data()`](https://stufield.github.io/stabilityselectr/dev/reference/calc_emp_fdr.md) with no `which`, not interactive | A different, unclear error | Error with a clear message |
| An error in a parallel iteration of [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md), [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md), or [`progeny_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/progeny_cluster.md) | A warning from `mclapply()`, then an unclear error or a wrong result | Error with the first worker message |
| [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md) when the global environment has objects named `p`, `x1`, `alpha`, … | The global objects were used in place of the internal ones | The internal ones are used; the results differ |
| `stability_selection(kernel = "cox")` when `glmnet()` stops early | Error “non-conformable arrays” | A result, with the warning |
| [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a `pclust` object | Clusters sorted as `k=10`, `k=2`, …; CI95 drawn on the null | Clusters in the order of `k`; CI95 on the progeny only |

### Bug fixes

- [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
  used the user’s own objects in place of its internal variables if they
  had the same name (`p`, `x1`, `x2`, `y1`, `y2`, `alpha`, `Pw`,
  `kernel`, `lambda_seq`, `standardize`, …) in the global environment.
  The paths were then wrong, or `glmnet()` failed with an unclear
  message. `calc_stability_paths()` no longer uses
  [`attach()`](https://rdrr.io/r/base/attach.html), so only its own
  variables are used. The search path is not changed.
- An error in a parallel iteration of
  [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md),
  [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md)
  or
  [`progeny_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/progeny_cluster.md)
  was only a warning from
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html).
  The call then failed later with an unclear message
  (`length of 'dimnames' [2] not equal to array extent`), or returned a
  wrong result:
  [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md)
  with a `k` that is too large gave a 1-row table of nonsense. These now
  stop with the first worker error.
- [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
  with `n_perm > 0` failed (“subscript out of bounds”) if `y` is a
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object,
  as the permutation only handled objects of class `matrix`. A response
  with 1 column also lost its shape when permuted.
- `stability_selection(kernel = "cox")` added a `p x 1` matrix to the
  `p x lambda` paths if `glmnet()` stopped early (“solutions for larger
  lambdas returned”) or failed, and gave “non-conformable arrays”. A fit
  that stops or fails now counts as “nothing selected” for the lambdas
  it did not solve, and gives the warning as before.
- [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
  printed “Timing stopped at: …” when an iteration failed, as
  [`system.time()`](https://rdrr.io/r/base/system.time.html) does on an
  error. It now uses
  [`proc.time()`](https://rdrr.io/r/base/proc.time.html), so only the
  error is given.
- [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md)
  failed with a small `n_iter` (or if a sample was never put in some
  cluster) because [`table()`](https://rdrr.io/r/base/table.html)
  dropped the empty clusters. It now always has all `k` columns.
- `n_iter = 0` in
  [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
  and
  [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md)
  ran 2 iterations (`seq(0)`, `1:0`) and divided by 0. It is now an
  error.
- [`plot.pclust()`](https://stufield.github.io/stabilityselectr/dev/reference/progeny_cluster.md)
  sorted the clusters alphabetically (`k=10` before `k=2`) for the
  default `clust_iter = 2:10`, and drew the CI95 of the progeny scores
  on the null scores. The x-axis is now in order of `k`, and only the
  progeny scores have the error bars.
- The legend of
  [`plot.stab_sel()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
  had 1 column, in place of 2 or 3, for exactly 24 or 36 labeled
  features.
- `plot.stab_sel(add_perm = TRUE)` failed (“replacement has 5 rows”) if
  some empirical FDR breaks are not reached by `emp_thresh`, or repeat a
  threshold. Only the reached, distinct breaks are now drawn.
- [`plot_permuted_data()`](https://stufield.github.io/stabilityselectr/dev/reference/calc_emp_fdr.md)
  now checks `which` (it gave “subscript out of bounds”, or an error in
  a non-interactive session), and no longer computes the empirical FDR
  for the plot. It passed an unknown `plot_perm` argument, in place of
  `add_perm`.

### Input checks

- [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
  now stops, with a clear message, if `x` has no, empty, or duplicated
  column names (the result could not be used with
  [`get_stable_features()`](https://stufield.github.io/stabilityselectr/dev/reference/get_stable_features.md)),
  if `y` is missing for a supervised kernel, if the length of `y` is not
  `nrow(x)`, or if `n_iter`, `n_perm`, `alpha` (in (0, 1\]) or `Pw`
  (`NA` or in \[0, 1\]) is out of range. `alpha` for the PCA kernels is
  still the number of components.
- [`get_stable_features()`](https://stufield.github.io/stabilityselectr/dev/reference/get_stable_features.md)
  (and so [`summary()`](https://rdrr.io/r/base/summary.html),
  [`calc_emp_fdr()`](https://stufield.github.io/stabilityselectr/dev/reference/calc_emp_fdr.md)
  and the plots) now errors if `thresh` is not numeric in \[0, 1\] or
  has a missing value. `thresh = NA` and `thresh > 1` returned an empty
  table.
- [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md)
  now checks `k` (a whole number, at least 2 and less than half the
  samples) and `n_iter`.
  [`progeny_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/progeny_cluster.md)
  now requires `size` (with `n_iter`) and a numeric `clust_iter` without
  missing values.

### Dependencies

- **glmnet** (\>= 5.2) is now required. The stopping point of its solver
  changed between 5.0 and 5.2, so the borderline selections of the `cox`
  kernel differ for the same `r_seed`, and the `cox` snapshot tests fail
  with 5.0.
- [`plot.pclust()`](https://stufield.github.io/stabilityselectr/dev/reference/progeny_cluster.md)
  checks that **patchwork** is installed and gives a clear message if
  not.
- `.restore_rng_kind()` is now a copy in the package of the unexported
  `withr:::restore_rng_kind()`, in place of a lookup with
  [`getFromNamespace()`](https://rdrr.io/r/utils/getFromNamespace.html)
  when the package is built. Its result is unchanged (and is tested
  against the **withr** function).

### Internal

- `.calc_l1()`, `.calc_lasso()`, `.calc_ridge()` and `.calc_cox()` each
  define one function for the fit of a half of the data and call it for
  both halves, in place of repeating the code. The results are
  unchanged.

## stabilityselectr 0.2.0

- Bug fixes
  - fixed trapezoidal AUC calculation in the S3
    [`summary()`](https://rdrr.io/r/base/summary.html) method; previous
    AUCs were incorrect (also affected the plot routine)
  - fixed integer x and y axes in
    [`plot_emp_fdr()`](https://stufield.github.io/stabilityselectr/dev/reference/calc_emp_fdr.md)
  - fixed unicode symbols in the S3 plot method via
    [`bquote()`](https://rdrr.io/r/base/bquote.html); previously failed
    during R CMD check
- Reproducibility
  - reworked seed handling for multi-core runs
  - [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
    now sets the seed within `mclapply()`, as in
    [`stability_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_cluster.md)
    and
    [`progeny_cluster()`](https://stufield.github.io/stabilityselectr/dev/reference/progeny_cluster.md);
    parallel and serial results now match
  - unit tests updated for the new seed behavior
- Changes
  - modified default `alpha` and `Pw` in
    [`stability_selection()`](https://stufield.github.io/stabilityselectr/dev/reference/stability_selection.md)
    to match the docs
  - simplified `FDRbound` calculation in
    [`get_stable_features()`](https://stufield.github.io/stabilityselectr/dev/reference/get_stable_features.md)
  - removed the scales dependency from the plot routine
  - cleaned up
    [`plot_emp_fdr()`](https://stufield.github.io/stabilityselectr/dev/reference/calc_emp_fdr.md);
    fixed ggplot `linewidth` warning
  - cleaned up internal permutation checks
- Docs
  - cleaned up examples, references, vignettes, and spelling;
    re-rendered README
- CI
  - bumped GHA `actions/checkout` v3 -\> v7
  - corrected GHA runner to `macos-latest`

## stabilityselectr 0.1.0

- Development …
  - major structural changes
  - speed improvement
  - converge function parameters
  - general improved user experience

## stabilityselectr 0.0.2

- Release to public GitHub

## stabilityselectr 0.0.1.9000

- Structural package development …

## stabilityselectr 0.0.1 🎉

- Initial release! 🥳
