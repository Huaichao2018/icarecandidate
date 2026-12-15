# Run from the package root:  Rscript tools/build_web.R
# Embeds the package's own R sources into docs/index.html.
files <- c(file.path("R", paste0(c("0_utils", "1_ops", "3_search", "5_derive",
                                   "6_plan", "10_presets"), ".R")), "tools/web/web_run.R")
js_string <- function(f) {
  s <- paste(readLines(f, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  s <- gsub("<", "\\u003c", s, fixed = TRUE)
  paste0("\"", s, "\"")
}
src <- paste0("[", paste(vapply(files, js_string, ""), collapse = ",\n"), "]")
html <- paste(readLines("tools/web/template.html", encoding = "UTF-8"), collapse = "\n")
at <- regexpr("__RSRC__", html, fixed = TRUE)
html <- paste0(substr(html, 1, at - 1), src, substr(html, at + 8, nchar(html)))
writeLines(html, "docs/index.html", useBytes = TRUE)
