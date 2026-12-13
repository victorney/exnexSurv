#' Deprecated alias for EXNEX fitting
#'
#' `exnex_surv()` is deprecated in favour of [pooling_surv()]. It emits a
#' deprecation message and fits with `pooling = "exnex"`.
#'
#' @inheritParams pooling_surv
#' @return An object of class `pooling_surv` with `pooling = "exnex"`.
#' @examples
#' \donttest{
#' d <- simulate_data(n = 20, K = 3, censoring_rate = 0.2, seed = 1)
#' fit <- exnex_surv(Surv(time, event) ~ group, data = d,
#'                   iter = 200, warmup = 100, verbose = FALSE)
#' }
#' @export
exnex_surv <- function(x, ...) {
  args <- list(...)
  if ("pooling" %in% names(args) && !identical(args$pooling, "exnex")) {
    stop('`exnex_surv()` only supports pooling = "exnex". Use `pooling_surv()` instead.', call. = FALSE)
  }
  args$pooling <- "exnex"

  message(
    "exnex_surv() is deprecated; use pooling_surv() instead. ",
    "Fitting with pooling = 'exnex'."
  )
  do.call(pooling_surv, c(list(x), args))
}
