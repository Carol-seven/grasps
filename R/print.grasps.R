#' @export
#' @noRd

print.grasps <- function(x, digits = 4L, ...) {

  penalty <- x[["penalty"]]

  title <- if (is.null(penalty)) {
    "grasps fit"
  } else {
    sprintf("grasps fit (%s)", penalty)
  }

  n <- x[["n"]]

  dimensions <- c(if (!is.null(n)) paste("Observations:", n),
                  sprintf("Variables: %d", ncol(x[["hatOmega"]])),
                  sprintf("Groups: %d", length(unique(x[["membership"]]))))

  alpha <- format(x[["alpha"]], digits = digits, trim = TRUE)

  lambda <- format(x[["lambda"]], digits = digits, trim = TRUE)

  lla_converged <- x[["lla.converged"]]

  lines <- c(
    title,
    paste(dimensions, collapse = " | "),
    sprintf("Selected alpha: %s | Selected lambda: %s", alpha, lambda),
    sprintf("ADMM converged: %s", x[["converged"]]),
    if (!is.null(lla_converged) && !is.na(lla_converged)) {
      sprintf("Iterative LLA converged: %s", lla_converged)
    }
  )

  cat(lines, sep = "\n")
  invisible(x)
}
