#' @export
#' @noRd
print.grasps <- function(x, digits = 4L, ...) {
  penalty <- x[["penalty"]]
  n <- x[["n"]]
  cat(if (is.null(penalty)) "grasps fit" else paste0("grasps fit (", penalty, ")"),
      "\n", sep = "")

  dimensions <- c(
    if (!is.null(n)) paste("Observations:", n),
    paste("Variables:", ncol(x[["hatOmega"]])),
    paste("Groups:", length(unique(x[["membership"]])))
  )
  cat(paste(dimensions, collapse = " | "), "\n", sep = "")

  alpha <- format(x[["alpha"]], digits = digits, trim = TRUE)
  lambda <- format(x[["lambda"]], digits = digits, trim = TRUE)
  cat("Selected alpha: ", alpha, " | Selected lambda: ", lambda, "\n", sep = "")
  cat("ADMM converged: ", x[["converged"]], "\n", sep = "")

  lla_converged <- x[["lla.converged"]]
  if (!is.null(lla_converged) && !is.na(lla_converged)) {
    cat("Iterative LLA converged: ", lla_converged, "\n", sep = "")
  }

  invisible(x)
}
