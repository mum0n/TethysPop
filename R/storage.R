# storage.R
# Output path resolution inside the shared Tethys lakehouse namespace.
#
# The lakehouse root is taken from the R option "tethys.lakehouse" or the
# environment variable TETHYS_LAKEHOUSE. Absolute paths pass through. Relative
# paths that escape the TethysPop namespace raise an error.

#' Resolve an output path inside the TethysPop lakehouse namespace.
#'
#' @param path Relative or absolute destination path.
#' @param lakehouse_root Optional lakehouse root overriding the option and
#'   environment variable.
#' @return Normalized absolute path.
#' @export
resolve_output_path = function(path, lakehouse_root = NULL) {
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    stop("path must be a single character string")
  }
  value = trimws(path)
  if (!nzchar(value)) {
    stop("output path cannot be empty")
  }
  if (.is_absolute_path(value)) {
    return(suppressWarnings(normalizePath(value, winslash = "/", mustWork = FALSE)))
  }
  root = lakehouse_root
  if (is.null(root)) {
    root = getOption("tethys.lakehouse", default = NULL)
  }
  if (is.null(root)) {
    root = Sys.getenv("TETHYS_LAKEHOUSE", unset = "")
    if (!nzchar(root)) {
      root = NULL
    }
  }
  if (is.null(root)) {
    stop("lakehouse root not configured: set options(tethys.lakehouse=...) or TETHYS_LAKEHOUSE")
  }
  normalize_no_warn = function(p) {
    suppressWarnings(normalizePath(p, winslash = "/", mustWork = FALSE))
  }
  namespace = file.path(root, "TethysPop")
  resolved = normalize_no_warn(file.path(namespace, value))
  namespace_norm = normalize_no_warn(namespace)
  prefix = paste0(namespace_norm, "/")
  if (!(resolved == namespace_norm || startsWith(resolved, prefix))) {
    stop(sprintf("relative output path must remain inside %s: %s", namespace_norm, path))
  }
  if (resolved == namespace_norm) {
    stop(sprintf("relative output path must name a file or directory inside %s: %s",
                 namespace_norm, path))
  }
  resolved
}

# Detect absolute paths on both POSIX and Windows without relying on the
# host platform.
.is_absolute_path = function(path) {
  # Drive letter, POSIX root, or a UNC path (two leading backslashes).
  grepl("^([A-Za-z]:[\\\\/]|/)", path) | grepl("^\\\\\\\\", path)
}
