# Install into a writable personal library; no administrator rights required.
user_lib <- path.expand(Sys.getenv("R_LIBS_USER"))
if (!nzchar(user_lib)) user_lib <- file.path(path.expand("~"), "R", "SDS207-library")
# R_LIBS_USER can contain multiple library paths; use its first component.
user_lib <- strsplit(user_lib, .Platform$path.sep, fixed = TRUE)[[1]][1]
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(user_lib) || file.access(user_lib, 2) != 0)
  stop("Choose a writable user_lib directory in INSTALL_PACKAGES.R.")
.libPaths(c(user_lib, .libPaths()))
install.packages(c("posterior", "loo"), lib = user_lib,
                 repos = "https://cloud.r-project.org")
cat("Installed packages into:", user_lib, "\n")
