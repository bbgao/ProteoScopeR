# Run from the source directory after installing dependencies.
required <- c("testthat", "pkgload", "imputeLCMD", "limma", "proDA", "MSstats", "msqrob2")
absent <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent)) stop("Install validation dependencies first: ", paste(absent, collapse = ", "))
pkgload::load_all(".", quiet = TRUE)
stopifnot(as.character(utils::packageVersion("ProteoScopeR")) == "1.0.0")
testthat::test_local(".", stop_on_failure = TRUE, stop_on_warning = TRUE)
dir.create("validation", showWarnings = FALSE)
writeLines(capture.output(utils::sessionInfo()), "validation/sessionInfo.txt")
message("Test suite completed. Inspect skips and run R CMD build/check and Docker before publication.")
