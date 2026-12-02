# SDS207 | Group 04-P | Serikov Almat, 240183054
# Full reproduction. Run Rscript RUN_ALL.R or source this file in R/RStudio.
# Locate the package even when the current working directory differs.
run_project <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  script <- grep("^--file=", args, value = TRUE)
  source_paths <- lapply(sys.frames(), function(e) e$ofile)
  source_paths <- Filter(function(x) is.character(x) && length(x) == 1L,
                         source_paths)
  root <- if (length(source_paths)) {
    dirname(normalizePath(tail(source_paths, 1)[[1]], mustWork = TRUE))
  } else if (length(script)) {
    dirname(normalizePath(sub("^--file=", "", script[1]), mustWork = TRUE))
  } else getwd()
  stopifnot(file.exists(file.path(root, "code", "03_Posterior_Computation.R")))
  user_lib <- path.expand(Sys.getenv("R_LIBS_USER"))
  if (nzchar(user_lib)) {
    libs <- strsplit(user_lib, .Platform$path.sep, fixed = TRUE)[[1]]
    .libPaths(c(libs[dir.exists(libs)], .libPaths()))
  }
  fallback <- file.path(path.expand("~"), "R", "SDS207-library")
  if (dir.exists(fallback)) .libPaths(c(.libPaths(), fallback))
  needed <- c("posterior", "loo")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "),
     ". Run source('INSTALL_PACKAGES.R') from the extracted project folder first.")
  output <- file.path(root, "outputs")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  previous <- getwd(); on.exit(setwd(previous), add = TRUE)
  setwd(output)
  if (!file.copy(file.path(root, "data", "student_lifestyle_dataset.csv"),
                 "student_lifestyle_dataset.csv", overwrite = TRUE))
    stop("Could not copy the input dataset into outputs/.")
  run_one <- function(name) {
    cat("\nRunning", name, "\n")
    # Separate environments prevent one member's variables overwriting another's.
    source(file.path(root, "code", name), local = new.env(parent = globalenv()),
           echo = FALSE, encoding = "UTF-8")
  }
  for (name in c("01_EDA.R", "02_Model_Priors.R", "03_Posterior_Computation.R",
                 "04_Model_Checking.R", "05_Report_Extras.R")) run_one(name)
  capture.output(sessionInfo(), file = "Reproduction_Session_Info.txt")
  writeLines(c(paste("Input MD5:", tools::md5sum("student_lifestyle_dataset.csv")),
    paste("posterior version:", packageVersion("posterior")),
    paste("loo version:", packageVersion("loo"))), "Reproduction_Environment.txt")
  cat("\nFULL ANALYSIS COMPLETED. Results:", output, "\n")
}
run_project()
