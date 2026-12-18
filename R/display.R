# Display helpers shared by the print methods (1.1.1 compact output). They
# mirror Stata's estimation-table layout: a 78-column table with a 13-column
# label stub, values in 9-wide general format, and counts with commas.

# a value in a w-wide general format: up to 7 significant digits (Stata %9.0g)
fmt_g <- function(v, w = 9L) {
  if (is.null(v) || !length(v) || is.na(v) || !is.finite(v)) {
    return(formatC(".", width = w))
  }
  s <- ""
  for (d in 7:1) {
    s <- sprintf("%.*g", d, v)
    if (nchar(s) <= w) break
  }
  formatC(s, width = w)
}

# a value in a fixed format of width w (Stata %9.2f etc.); NA shows "."
fmt_f <- function(v, digits, w = 9L) {
  if (is.null(v) || !length(v) || is.na(v) || !is.finite(v)) {
    return(formatC(".", width = w))
  }
  formatC(v, format = "f", digits = digits, width = w)
}

# a count with thousands separators
fmt_n <- function(n, w = 10L) {
  if (is.null(n) || !length(n) || is.na(n)) return(formatC(".", width = w))
  formatC(as.numeric(n), format = "d", big.mark = ",", width = w)
}

# a number for running text: t_d-style fixed decimals, "." when missing
txt_f <- function(v, digits = 2L) {
  if (is.null(v) || !length(v) || is.na(v) || !is.finite(v)) return(".")
  formatC(v, format = "f", digits = digits)
}

hl_top <- function() strrep("-", 78L)
hl_mid <- function(stub = 13L) paste0(strrep("-", stub), "+", strrep("-", 77L - stub))

# header line: left text, then "label = value" from column 49
hdr_line <- function(left, label = NULL, value = NULL) {
  if (is.null(label)) return(left)
  paste0(formatC(left, width = -48L, flag = "-"),
         formatC(label, width = -18L, flag = "-"), "= ",
         formatC(value, width = 10L))
}

# place strings at 1-based columns (Stata _col()), padding with spaces
at_cols <- function(...) {
  parts <- list(...)
  s <- ""
  for (p in parts) {
    col <- p[[1]]; txt <- p[[2]]
    if (nchar(s) < col - 1L) s <- paste0(s, strrep(" ", col - 1L - nchar(s)))
    s <- paste0(s, txt)
  }
  s
}

# one table row: right-aligned label, a rule, then values (Stata _med2s_trow).
# fmt: one function per value (the last one repeats); n: a trailing count.
trow <- function(label, vals, fmt = list(fmt_g), n = NULL) {
  s <- paste0(formatC(label, width = 12L), " |")
  for (j in seq_along(vals)) {
    f <- fmt[[min(j, length(fmt))]]
    s <- paste0(s, "  ", f(vals[[j]]))
  }
  if (!is.null(n)) s <- paste0(s, " ", fmt_n(n))
  s
}

# truncate a line to w characters
trunc_line <- function(s, w = 78L) {
  if (nchar(s) <= w) s else paste0(substr(s, 1L, w - 3L), "...")
}

say <- function(...) cat(sub("[ ]+$", "", paste0(...)), "\n", sep = "")

# a one-line note, wrapped at 78 columns when it is longer
note <- function(...) {
  for (l in strwrap(paste0(...), width = 79L)) say(l)
}
