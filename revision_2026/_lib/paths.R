# Resolve the roots the revision scripts need, without hardcoding anything.
#
# These scripts were written against a temporary scratchpad directory that no longer
# exists, and several hardcoded the authoring machine's project path. Both are replaced
# by the three functions below.
#
#   source("revision_2026/_lib/paths.R")
#   B  <- nmd_proj()                       # project root
#   D  <- file.path(nmd_proj(), "nmd_fig_data")
#   SP <- nmd_revision_out()               # shared intermediates between numbered steps
#
# Resolution: environment variable first, then the default.
#   NMD_PROJ          project root        default "." (so: run from the project root)
#   NMD_REVISION_OUT  intermediates       default <proj>/revision_2026/_out

nmd_proj <- function() {
  p <- Sys.getenv("NMD_PROJ")
  if (nzchar(p)) p else "."
}

# Shared intermediates. The numbered chains (R1-2c-ii runs 00 -> 13) pass data between
# steps through this directory, so every step must resolve the SAME one or a later step
# silently reads an older vintage -- or nothing at all.
nmd_revision_out <- function(create = TRUE) {
  d <- Sys.getenv("NMD_REVISION_OUT")
  if (!nzchar(d)) d <- file.path(nmd_proj(), "revision_2026", "_out")
  if (create && !dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

nmd_fig_data <- function() {
  d <- file.path(nmd_proj(), "nmd_fig_data")
  if (!dir.exists(d))
    warning("nmd_fig_data() does not resolve: ", normalizePath(d, mustWork = FALSE),
            "\n  Run from the project root, or set NMD_PROJ.", call. = FALSE,
            immediate. = TRUE)
  d
}
