set.seed(2024)

## The second line of a wrapped legend label, i.e. the "AUC ..." half.
roc_line2 <- function(x) strsplit(x, "\n", fixed = TRUE)[[1]][2]

## ---------------------------------------------------------------- data ----
n <- 160
base <- data.frame(a = rlnorm(n), b = rlnorm(n), c = rlnorm(n))
y <- as.integer(base$a / base$b > 1)
d <- derive_candidates(base, ops = "ratio", verbose = FALSE)

lp <- log(base$a / base$b)
time <- rexp(n, exp(lp - mean(lp)) * 0.7)
status <- rbinom(n, 1, 0.75)

## ------------------------------------------------------------ table_one ----
test_that("table_one covers every variable and levels", {
  dat <- data.frame(
    age = rnorm(80, 60, 8),
    bmi = rlnorm(80, log(24), 0.2),
    sex = sample(c("F", "M"), 80, TRUE),
    grp = sample(c("Control", "Case"), 80, TRUE)
  )
  t1 <- table_one(dat, group = "grp")

  expect_true(all(c("variable", "level", "overall", "Control", "Case",
                    "p", "test") %in% names(t1)))
  ## age and bmi are continuous (one row each), sex contributes two
  expect_equal(sum(t1$variable == "age"), 1)
  expect_equal(sum(t1$variable == "bmi"), 1)
  expect_equal(sum(t1$variable == "sex"), 2)
  ## continuous rows carry an empty level
  expect_equal(t1$level[t1$variable == "age"], "")
  ## within-group percentages sum to 100
  ctrl <- t1[t1$variable == "sex", "Control"]
  pct <- as.numeric(sub(".*\\((.*)%\\)", "\\1", ctrl))
  expect_equal(sum(pct), 100, tolerance = 1e-6)
})

test_that("table_one picks the summary statistic from the distribution", {
  dat <- data.frame(norm = rnorm(200), skew = rlnorm(200),
                    grp = rep(c("A", "B"), 100))
  t1 <- table_one(dat, group = "grp", vars = c("norm", "skew"))
  ## a normal variable is reported as mean (SD): one bracketed number
  expect_true(grepl("^\\S+ \\(\\S+\\)$", t1$overall[t1$variable == "norm"]))
  ## a log-normal one is reported as median (Q1, Q3): two comma-separated
  expect_true(grepl("^\\S+ \\(\\S+, \\S+\\)$",
                    t1$overall[t1$variable == "skew"]))
  ## and the test follows the summary: t test for one, rank test for the other
  expect_equal(t1$test[t1$variable == "norm"], "t test")
  expect_equal(t1$test[t1$variable == "skew"], "Wilcoxon")
})

test_that("table_one can be forced onto one statistic and run without groups", {
  dat <- data.frame(v = rlnorm(60), grp = rep(c("A", "B"), 30))
  t1 <- table_one(dat, group = "grp", vars = "v", continuous = "mean_sd")
  expect_equal(t1$test, "t test")
  expect_true(grepl("^\\S+ \\(\\S+\\)$", t1$overall))

  t2 <- table_one(dat, vars = "v")
  expect_false("p" %in% names(t2))
  expect_equal(nrow(t2), 1)
})

test_that("table_one formats small p-values the way a paper prints them", {
  expect_equal(.fmt_p(1e-6), "<0.001")
  expect_equal(.fmt_p(0.0234), "0.023")
  expect_equal(.fmt_p(NA), "")
})

## --------------------------------------------------------------- plot_roc ----
test_that("the ROC legend reports the same AUC as the screen", {
  p <- plot_roc(d, y)
  labs <- levels(p$data$label)
  expect_length(labs, 3L)
  for (i in seq_along(labs)) {
    ## labels are wrapped over two lines: name, then "AUC x (lo-hi)"
    nm <- strsplit(labs[i], "\n", fixed = TRUE)[[1]][1]
    auc <- as.numeric(sub("^AUC ([0-9.]+).*$", "\\1", roc_line2(labs[i])))
    expect_equal(auc, .auc_pair(as.numeric(d[[nm]]), y), tolerance = 5e-4)
  }
})

test_that("the legend label carries the name and the interval on two lines", {
  ## a deliberately imperfect score, so the interval branch is the one taken
  rc <- .roc_curve(c(1, 2, 3, 4, 5, 6, 7, 8), c(0, 0, 0, 1, 0, 1, 1, 1))
  expect_equal(rc$auc, 0.9375)
  lb <- .roc_label("a_div_b", rc, ci = TRUE)
  expect_equal(length(strsplit(lb, "\n", fixed = TRUE)[[1]]), 2L)
  expect_true(startsWith(lb, "a_div_b\n"))
  expect_match(roc_line2(lb), "^AUC [0-9.]+ \\([0-9.]+-[0-9.]+\\)$")

  ## without the interval the second line is the bare area, still on its own
  ## line so that the legend box keeps its width
  expect_equal(roc_line2(.roc_label("a_div_b", rc, ci = FALSE)), "AUC 0.938")
})

test_that("a ROC curve starts at the origin and ends at the top right", {
  rc <- .roc_curve(as.numeric(d$a_div_b), y)
  expect_equal(rc$curve$fpr[1], 0)
  expect_equal(rc$curve$tpr[1], 0)
  expect_equal(rc$curve$fpr[nrow(rc$curve)], 1)
  expect_equal(rc$curve$tpr[nrow(rc$curve)], 1)
  ## a perfect separator reaches full sensitivity before any false positive
  expect_equal(rc$auc, 1)
})

test_that("the ROC area is invariant to ties being collapsed", {
  ## heavy ties: a three-level score
  s <- rep(c(1, 2, 3), each = 20)
  yy <- rep(c(0, 1, 1), each = 20)
  rc <- .roc_curve(s, yy)
  expect_equal(rc$auc, .auc_pair(s, yy), tolerance = 1e-12)
  ## one step per distinct score plus the origin
  expect_equal(nrow(rc$curve), 4L)
})

test_that("plot_roc accepts a bare vector and honours top_n", {
  p <- plot_roc(as.numeric(d$a_div_b), y)
  expect_equal(nlevels(p$data$label), 1L)

  p2 <- plot_roc(d, y, top_n = 2)
  expect_equal(nlevels(p2$data$label), 2L)
})

test_that("plot_roc marks the Youden operating point from a cut point", {
  ct <- cutoff_diagnosis(d, y, candidates = "a_div_b")
  p <- plot_roc(d, y, candidates = "a_div_b", cut = ct)
  ## the second layer is the point layer
  expect_equal(nrow(p$layers[[length(p$layers)]]$data), 1L)
  expect_equal(p$layers[[length(p$layers)]]$data$tpr, ct$sensitivity)
})

test_that("plot_roc annotates the paired comparison against a reference", {
  cands <- names(d)[1:3]
  p <- plot_roc(d, y, candidates = cands, p_ref = cands[3])
  labs <- levels(p$data$label)
  with_p <- grepl(" vs ", labs)
  expect_equal(sum(with_p), 2L)
  expect_true(all(grepl(paste0("vs ", cands[3]), labs[with_p])))
  expect_true(all(grepl("^p[<=]", sub(".*\\n", "", labs[with_p]))))
})

test_that("plot_roc rejects a p_ref that was not plotted", {
  expect_error(plot_roc(d, y, candidates = "a_div_b", p_ref = "nope"),
               "is not one of the plotted candidates")
})

## ---------------------------------------------------------------- plot_km ----
test_that("the log-rank statistic matches survival::survdiff", {
  g <- cut(lp, breaks = 3)
  p <- plot_km(time, status, g)
  sd <- survival::survdiff(survival::Surv(time, status) ~ g)
  expect_equal(attr(p, "logrank")$statistic, sd$chisq, tolerance = 1e-8)
  expect_equal(attr(p, "logrank")$df, sum(sd$obs > 0) - 1L)
  expect_equal(attr(p, "logrank")$p.value,
               stats::pchisq(sd$chisq, sum(sd$obs > 0) - 1L,
                             lower.tail = FALSE))
})

test_that("a curve for a supplied group factor is drawn per level", {
  g <- factor(rep(c("low", "high"), each = n / 2))
  p <- plot_km(time, status, g)
  expect_equal(nlevels(p$data$strata), 2L)
  ## every curve starts at survival 1
  one <- p$data[p$data$time == 0, ]
  expect_true(all(one$surv == 1))
})

test_that("median survival is where the curve crosses 0.5", {
  g <- cut(lp, breaks = 2)
  p <- plot_km(time, status, g)
  med <- attr(p, "median")
  expect_true(all(is.finite(med)))
  for (lv in names(med)) {
    z <- p$data[p$data$strata == lv, ]
    z <- z[order(z$time), ]
    expect_equal(z$surv[z$time == med[[lv]]][1], z$surv[z$surv <= 0.5][1])
  }
})

test_that("the combined figure with a risk table returns a drawable grob", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  res <- plot_km(time, status, cut(lp, breaks = 3), risk_table = TRUE)
  ## a grob, not a list: the whole point is that ggsave() and grid.draw()
  ## accept it, so the figure can leave a top-level script
  expect_true(grid::is.grob(res))
  expect_s3_class(res, "gTree")
  ## the numbers travel as attributes
  nr <- attr(res, "n_at_risk")
  expect_s3_class(nr, "data.frame")
  expect_true(all(c("time", "strata", "n") %in% names(nr)))
  expect_true(all(nr$n >= 0))
  nr <- nr[order(nr$strata, nr$time), ]
  for (lv in unique(nr$strata)) {
    z <- nr[nr$strata == lv, ]
    expect_true(all(diff(z$n) <= 0))
  }
  expect_true(is.list(attr(res, "logrank")))
  expect_true(is.numeric(attr(res, "median")))
})

test_that("the at-risk figure can be written by ggsave()", {
  skip_if_not_installed("ggplot2")
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f), add = TRUE)
  res <- plot_km(time, status, cut(lp, breaks = 3), risk_table = TRUE,
                 draw = FALSE)
  expect_silent(ggplot2::ggsave(f, res, width = 5, height = 4, dpi = 72))
  expect_gt(file.size(f), 1000)
})

test_that("a combined score can be passed straight to plot_km", {
  ct <- cutoff_survival(d, time, status, candidates = "a_div_b", n_perm = 0)
  bin <- apply_cutoff(d, ct)
  p <- plot_km(time, status, bin)
  expect_true(nlevels(p$data$strata) >= 2L)
})

## ------------------------------------------------------------ plot_forest ----
test_that("plot_forest reads a univariable Cox screen", {
  cd <- cox_derived(d, time, status, progress = FALSE)
  p <- plot_forest(cd)
  expect_equal(nrow(p$data), nrow(cd))
  expect_true(all(c("name", "estimate", "low", "high", "txt") %in%
                    names(p$data)))
  expect_equal(as.character(unique(p$data$model)), "Univariable")
  ## a single fit leaves the model column a factor with one level, so that
  ## facetting code written against the two-panel layout still works
  expect_true(is.factor(p$data$model))
})

test_that("plot_forest draws univariable and multivariable side by side", {
  ct <- cox_table(d, time, status, data.frame(age = rnorm(n, 60, 10)))
  p <- plot_forest(ct)
  expect_setequal(unique(p$data$model), c("Univariable", "Multivariable"))
  ## panels read left to right in the order they were fitted
  expect_equal(levels(p$data$model), c("Univariable", "Multivariable"))
  ## the two panels share the row order
  u <- p$data[p$data$model == "Univariable", c("name", "estimate")]
  m <- p$data[p$data$model == "Multivariable", c("name", "estimate")]
  expect_equal(u$name, m$name)
  ## the printed estimate is anchored inside the panel, not on its edge
  expect_equal(length(unique(p$data$label_x)), 1L)
  expect_true(is.finite(p$data$label_x[1]))
  expect_true(p$data$label_x[1] < p$coordinates$limits$x[2])
  expect_true(all(p$data$label_hjust == 1))
})

test_that("plot_forest takes an axis label for odds ratios", {
  tab <- data.frame(name = c("x", "y"), estimate = c(1.4, 0.8),
                    low = c(1.1, 0.6), high = c(1.8, 1.1),
                    p = c(0.01, 0.2))
  p <- plot_forest(tab, show_p = TRUE, xlab = "Odds ratio (95% CI)")
  expect_equal(p$labels$x, "Odds ratio (95% CI)")
})

test_that("plot_forest falls back to generic estimate columns", {
  tab <- data.frame(name = c("x", "y"), estimate = c(1.4, 0.8),
                    low = c(1.1, 0.6), high = c(1.8, 1.05),
                    p.value = c(0.004, 0.09), stringsAsFactors = FALSE)
  p <- plot_forest(tab)
  expect_equal(p$data$estimate, c(1.4, 0.8))
  expect_match(p$data$txt[1], "1.40 \\(1.10-1.80\\)")
})

test_that("plot_forest refuses a table with no recognisable estimates", {
  expect_error(plot_forest(data.frame(name = "x", foo = 1)),
               "Could not find estimate columns")
})

## ----------------------------------------------------------- plot_compare ----
test_that("plot_compare facets over candidates and annotates the p-value", {
  p <- plot_compare(d, ifelse(y == 1, "Case", "Control"), top_n = 2)
  expect_equal(nlevels(p$data$variable), 2L)
  txt <- p$layers[[length(p$layers)]]$data
  expect_true(all(grepl("p", txt$label)))
})

test_that("plot_compare accepts a grouping column inside the data", {
  dd <- as.data.frame(d)
  dd$grp <- ifelse(y == 1, "Case", "Control")
  p <- plot_compare(dd, "grp", candidates = "a_div_b")
  ## the grouping column must not have become a candidate
  expect_equal(levels(p$data$variable), "a_div_b")
})

test_that("plot_compare works on a bare vector", {
  p <- plot_compare(as.numeric(d$a_div_b), y)
  expect_equal(nlevels(p$data$variable), 1L)
})

test_that("a two-group comparison brackets the pair and labels it with p", {
  p <- plot_compare(d, ifelse(y == 1, "Case", "Control"), top_n = 2L)
  ## one bracket = three segments per panel
  seg <- p$layers[[length(p$layers) - 1L]]$data
  expect_equal(nrow(seg), 3L * 2L)
  expect_equal(sort(unique(seg$xend)), c(1, 2))
  ## the horizontal rules sit above every observation in their panel
  txt <- p$layers[[length(p$layers)]]$data
  expect_true(all(txt$y > 0))
  expect_true(all(grepl("^p[<=]", txt$label)))
})

test_that("the bracket can be switched off for a plainer figure", {
  p <- plot_compare(d, ifelse(y == 1, "Case", "Control"), top_n = 1L,
                    bracket = FALSE, method = "violin")
  txt <- p$layers[[length(p$layers)]]$data
  expect_true("label" %in% names(txt))
  expect_false(any(grepl("^p[<=]", txt$label)))
})

## -------------------------------------------------------- plot_calibration ----
test_that("a well calibrated prediction lands on the diagonal", {
  m <- 400
  lpm <- rnorm(m)
  pr <- plogis(lpm)
  yb <- rbinom(m, 1, pr)
  p <- plot_calibration(pr, yb, n_bins = 4)
  d <- p$data
  expect_equal(nrow(d), 4)
  expect_equal(sum(d$n), m)
  ## mean predicted and mean observed agree to within sampling noise
  expect_equal(mean(d$predicted), mean(d$observed), tolerance = 0.09)
})

test_that("survival calibration uses the Kaplan-Meier estimate at `at`", {
  m <- 400
  lpm <- rnorm(m)
  pr <- plogis(lpm)
  tm <- rexp(m, exp(lpm))
  st <- rbinom(m, 1, 0.75)
  p <- plot_calibration(pr, time = tm, status = st, n_bins = 4,
                        at = stats::median(tm))
  d <- p$data
  expect_equal(nrow(d), 4)
  expect_true(all(d$observed >= 0 & d$observed <= 1))
  ## higher predicted risk means more events by the horizon
  expect_true(all(diff(d$observed) > 0))
})

test_that("plot_calibration insists on exactly one outcome type", {
  expect_error(plot_calibration(runif(50)), "either")
  expect_error(plot_calibration(runif(50), y = rbinom(50, 1, .5),
                                time = rexp(50)), "not both")
})

## ----------------------------------------------------------------- plot_dca ----
test_that("net benefit follows its definition", {
  m <- 300
  pr <- plogis(rnorm(m))
  yb <- rbinom(m, 1, pr)
  p <- plot_dca(pr, yb, thresholds = c(0.2, 0.5))
  d <- p$data
  mod <- d[d$model == "Model", ]
  expect_equal(nrow(mod), 2L)
  for (i in seq_len(nrow(mod))) {
    pt <- mod$threshold[i]
    tp <- sum(pr >= pt & yb == 1) / m
    fp <- sum(pr >= pt & yb == 0) / m
    expect_equal(mod$net_benefit[i], tp - fp * pt / (1 - pt))
  }
  ## treating nobody has zero net benefit at every threshold
  expect_equal(d$net_benefit[d$model == "Treat none"], c(0, 0))
})

test_that("plot_dca rejects thresholds at the ends of the scale", {
  expect_error(plot_dca(runif(50), rbinom(50, 1, .5), thresholds = c(0, 1)),
               "strictly between")
})

## ------------------------------------------------------------ rendering ----
## Every check above inspects the ggplot object. None of them builds it, and
## a plot that cannot be built is still a perfectly good object: a layer whose
## aesthetics are incomplete is only rejected when ggplot2 resolves them at
## render time. That gap let a broken confidence ribbon into plot_km(), where
## it broke the default `conf.int = TRUE` path while every existing test kept
## passing. So every figure is built here, which is what ggsave() would do.
test_that("every figure can actually be rendered", {
  skip_if_not_installed("ggplot2")
  build <- function(p) {
    ## plot_km(risk_table = TRUE) returns a composed grob, which ggplot_build
    ## cannot take; grid.draw() is its renderer and is exercised separately
    if (grid::is.grob(p)) return(invisible(TRUE))
    invisible(ggplot2::ggplot_build(p))
  }
  g <- cut(lp, breaks = 3)
  pal <- c("#8C510A", "#01665E")
  th <- ggplot2::theme_minimal()

  build(plot_roc(d, y, top_n = 3L, palette = pal, theme = th))
  build(plot_roc(d, y, top_n = 5L, legend = "right"))
  build(plot_roc(d, y, top_n = 5L, legend = "bottom"))
  build(plot_compare(d, ifelse(y == 1, "Case", "Control"), top_n = 2L,
                     palette = pal, theme = th))
  build(plot_compare(d, ifelse(y == 1, "Case", "Control"), top_n = 2L,
                     method = "violin"))
  build(plot_km(time, status, g))                      # conf.int = TRUE
  build(plot_km(time, status, g, conf.int = FALSE))
  build(plot_km(time, status, g, conf.int = FALSE, censor = FALSE,
                median_line = TRUE, palette = pal, theme = th))
  build(plot_forest(cox_table(d, time, status)))
  build(plot_forest(cox_table(d, time, status), log_scale = FALSE,
                    ref_line = 0, show_p = TRUE))
  build(plot_calibration(plogis(scale(lp)), y))
  build(plot_calibration(plogis(scale(lp)), time = time, status = status))
  build(plot_dca(plogis(scale(lp)), y))
  build(plot_dca(plogis(scale(lp)), y, palette = pal, theme = th))
  expect_true(TRUE)
})

test_that("the at-risk figure is drawn without error, themes and all", {
  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  res <- plot_km(time, status, cut(lp, breaks = 3), risk_table = TRUE,
                 palette = c("#8C510A", "#01665E"),
                 theme = ggplot2::theme_minimal())
  expect_true(grid::is.grob(res))
  expect_silent(grid::grid.draw(res))
})

test_that("the supplied theme reaches the figure and the layout still wins", {
  skip_if_not_installed("ggplot2")
  th <- ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "papayawhip"),
    legend.position = "left"
  )
  p <- plot_roc(d, y, top_n = 2L, theme = th)
  ## the caller's theme is what the figure is built from ...
  expect_equal(ggplot2::calc_element("panel.background", p$theme)$fill,
               "papayawhip")
  ## ... but the layout plot_roc() is responsible for is applied afterwards,
  ## so a theme cannot push the legend out of the square panel
  expect_false(identical(
    ggplot2::calc_element("legend.position", p$theme), "left"))
  ## with no theme supplied the default is still a complete theme
  expect_s3_class(plot_roc(d, y, top_n = 2L)$theme, "theme")
})

test_that("the confidence band is drawn when the limits exist", {
  skip_if_not_installed("ggplot2")
  p <- plot_km(time, status, cut(lp, breaks = 3))
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomRibbon" %in% geoms)
  ## survfit() leaves the limits NA at the last drop of each curve, so the
  ## band has to stop there rather than be abandoned altogether
  rb <- p$layers[[which(geoms == "GeomRibbon")[1]]]$data
  expect_true(nrow(rb) > 0)
  expect_true(all(is.finite(rb$lower)))
  expect_true(all(is.finite(rb$upper)))
  ## and it never runs past the last time with a defined limit
  expect_true(max(rb$time) <= max(time))
  ## turning it off really does remove it
  p2 <- plot_km(time, status, cut(lp, breaks = 3), conf.int = FALSE)
  geoms2 <- vapply(p2$layers, function(l) class(l$geom)[1], character(1))
  expect_false("GeomRibbon" %in% geoms2)
})

test_that("plot_forest honours the label column", {
  ct <- data.frame(
    name = c("a_div_b", "age"), label = c("A / B", "Age, per year"),
    hr_uni = c(1.5, 1.1), uni_low = c(1.1, 0.9), uni_high = c(2.0, 1.3),
    p_uni = c(0.01, 0.3), stringsAsFactors = FALSE
  )
  blocks <- icarecandidate:::.forest_blocks(ct)
  expect_true("A / B" %in% as.character(blocks$name))
  expect_true("Age, per year" %in% as.character(blocks$name))
  skip_if_not_installed("ggplot2")
  p <- plot_forest(ct, show_p = TRUE)
  built <- ggplot2::ggplot_build(p)
  expect_true("A / B" %in% as.character(built$plot$data$name))
})
