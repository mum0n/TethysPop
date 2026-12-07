# config.R
# Strict, typed accessors for TOML configuration files.
#
# The parser supports the TOML subset used by TethysPop configuration files:
# comments, [section] and [section.sub] headers, quoted strings, numbers,
# booleans, and flat arrays. Unsupported constructs (inline tables, dates,
# multi-line strings) raise an explicit error rather than being guessed.
#
# Configuration values are stored as a named list of sections, each a named
# list of keys. Missing sections and keys raise errors naming the file.

# ------------------------------------------------------------------
# Internal parsing helpers
# ------------------------------------------------------------------

# Remove a comment from a line while respecting quoted strings.
.strip_toml_comment = function(line) {
  in_single = FALSE
  in_double = FALSE
  n = nchar(line)
  if (n == 0L) {
    return(line)
  }
  for (i in seq_len(n)) {
    ch = substr(line, i, i)
    if (ch == "'" && !in_double) {
      in_single = !in_single
    } else if (ch == "\"" && !in_single) {
      in_double = !in_double
    } else if (ch == "#" && !in_single && !in_double) {
      return(substr(line, 1L, i - 1L))
    }
  }
  line
}

# Assign a value at a nested path such as c("theta_control", "log_m").
# When `key` is NULL only the section path is created.
.set_nested = function(cfg, path, key = NULL, value = NULL) {
  head = path[1]
  if (length(path) == 1L) {
    if (is.null(cfg[[head]])) {
      cfg[[head]] = list()
    }
    if (!is.null(key)) {
      cfg[[head]][[key]] = value
    }
    return(cfg)
  }
  sub = cfg[[head]]
  if (is.null(sub)) {
    sub = list()
  }
  cfg[[head]] = .set_nested(sub, path[-1], key, value)
  cfg
}

.parse_toml_value = function(raw, where) {
  value = trimws(raw)
  if (!nzchar(value)) {
    stop(sprintf("Empty TOML value in %s", where))
  }
  if (grepl("^\"[^\"]*\"$", value)) {
    return(substr(value, 2L, nchar(value) - 1L))
  }
  if (grepl("^'[^']*'$", value)) {
    return(substr(value, 2L, nchar(value) - 1L))
  }
  if (value %in% c("true", "false")) {
    return(value == "true")
  }
  if (grepl("^\\[.*\\]$", value)) {
    inner = trimws(substr(value, 2L, nchar(value) - 1L))
    if (!nzchar(inner)) {
      return(list())
    }
    parts = strsplit(inner, ",", fixed = TRUE)[[1]]
    vals = lapply(trimws(parts), .parse_toml_value, where = where)
    types = vapply(vals, function(v) class(v)[1], character(1))
    if (length(unique(types)) == 1L && types[1] %in% c("numeric", "logical", "character")) {
      return(unlist(vals, use.names = FALSE))
    }
    return(vals)
  }
  number = suppressWarnings(as.numeric(value))
  if (!is.na(number) && grepl("^[-+]?[0-9]+(\\.[0-9]*)?([eE][-+]?[0-9]+)?$", value)) {
    return(number)
  }
  stop(sprintf("Unsupported TOML value '%s' in %s", value, where))
}

# ------------------------------------------------------------------
# Public parsing API
# ------------------------------------------------------------------

#' Parse a TOML configuration file.
#'
#' @param path Path to a TOML file.
#' @return Named list of sections; each section is a named list of keys.
#' @export
parse_file = function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    stop("path must be a single character string")
  }
  if (!file.exists(path)) {
    stop(sprintf("Configuration file not found: %s", path))
  }
  lines = readLines(path, warn = FALSE)
  cfg = list()
  section_parts = character(0)
  for (i in seq_along(lines)) {
    line = trimws(.strip_toml_comment(lines[i]))
    if (!nzchar(line)) {
      next
    }
    if (grepl("^\\[.*\\]$", line)) {
      header = trimws(substr(line, 2L, nchar(line) - 1L))
      if (!nzchar(header)) {
        stop(sprintf("Empty section header at %s:%d", path, i))
      }
      section_parts = strsplit(header, ".", fixed = TRUE)[[1]]
      cfg = .set_nested(cfg, section_parts)
      next
    }
    eq = regexpr("=", line, fixed = TRUE)
    if (eq < 0L) {
      stop(sprintf("Expected 'key = value' at %s:%d, got '%s'", path, i, line))
    }
    key = trimws(substr(line, 1L, eq - 1L))
    raw_value = substr(line, eq + 1L, nchar(line))
    if (!nzchar(key)) {
      stop(sprintf("Empty key at %s:%d", path, i))
    }
    where = sprintf("%s line %d", path, i)
    cfg = .set_nested(cfg, section_parts, key, .parse_toml_value(raw_value, where))
  }
  cfg
}

#' Require a configuration section.
#'
#' @param cfg Parsed configuration list.
#' @param key Section name.
#' @param where Context string used in the error message.
#' @return The section list.
#' @export
require_section = function(cfg, key, where = "configuration") {
  if (is.null(cfg[[key]])) {
    stop(sprintf("Missing required section [%s] in %s", key, where))
  }
  cfg[[key]]
}

#' Require a key within a configuration section.
#'
#' @param section Section list.
#' @param key Key name.
#' @param where Context string used in the error message.
#' @return The value.
#' @export
require_key = function(section, key, where = "configuration") {
  if (is.null(section[[key]])) {
    stop(sprintf("Missing required key '%s' in %s", key, where))
  }
  section[[key]]
}

#' Load a finite scalar numeric value.
#' @export
load_float = function(section, key, where = "configuration") {
  value = require_key(section, key, where)
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
    stop(sprintf("'%s' in %s must be a finite scalar number", key, where))
  }
  as.numeric(value)
}

#' Load a scalar integer value.
#' @export
load_int = function(section, key, where = "configuration") {
  value = load_float(section, key, where)
  if (value != round(value)) {
    stop(sprintf("'%s' in %s must be an integer, got %s", key, where, value))
  }
  as.integer(value)
}

#' Load a scalar logical value.
#' @export
load_bool = function(section, key, where = "configuration") {
  value = require_key(section, key, where)
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(sprintf("'%s' in %s must be a boolean", key, where))
  }
  value
}

#' Load a finite numeric vector.
#' @export
load_reals = function(section, key, where = "configuration") {
  value = require_key(section, key, where)
  if (!is.numeric(value) || length(value) < 1L || any(!is.finite(value))) {
    stop(sprintf("'%s' in %s must be a finite numeric vector", key, where))
  }
  as.numeric(value)
}

#' Load an integer vector.
#' @export
load_ints = function(section, key, where = "configuration") {
  value = load_reals(section, key, where)
  if (any(value != round(value))) {
    stop(sprintf("'%s' in %s must contain integers", key, where))
  }
  as.integer(value)
}

# ------------------------------------------------------------------
# Domain validators
# ------------------------------------------------------------------

#' Require a strictly positive value.
#' @export
positive = function(x, where = "value") {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x <= 0)) {
    stop(sprintf("%s must be strictly positive", where))
  }
  x
}

#' Require a non-negative value.
#' @export
non_negative = function(x, where = "value") {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0)) {
    stop(sprintf("%s must be non-negative", where))
  }
  x
}

#' Load a scalar fraction and require it to lie in [0, 1].
#' @export
unit_range_ok = function(section, key, where = "configuration") {
  value = load_float(section, key, where)
  if (value < 0 || value > 1) {
    stop(sprintf("'%s' in %s must lie in [0, 1], got %s", key, where, value))
  }
  value
}
