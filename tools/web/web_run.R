# Thin wrapper used by the web page. All computation is done by derive_candidates().
web_run <- function(cols, arity, ops, transforms, dedupe, min_coverage, max_features,
                    infile = "/tmp/in.csv", outdir = "/tmp") {
  x <- read.csv(infile, check.names = FALSE, na.strings = c("", "NA"), encoding = "UTF-8")
  res <- lapply(arity, function(a) derive_candidates(
    x[cols], arity = a, ops = ops, transforms = transforms, dedupe = dedupe,
    min_coverage = min_coverage, max_features = max_features, verbose = FALSE))
  book <- do.call(rbind, lapply(res, derive_book))
  cat_ops <- derive_ops()
  book$description <- cat_ops$description[match(book$op, cat_ops$name)]
  out <- do.call(cbind, c(list(x), res))
  write.csv(out, file.path(outdir, "out.csv"), row.names = FALSE)
  write.csv(book, file.path(outdir, "book.csv"), row.names = FALSE)
}
