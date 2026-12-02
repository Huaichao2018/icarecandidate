# ======================================================================
# Deriving composite clinical indicators with icarecandidate
# ======================================================================

# ---- setup -------------------------------------------------------
set.seed(20261016)
library(icarecandidate)

# ## Why combine indicators?

# A routine blood panel reports a dozen numbers. Analysed one at a time, most
# are unremarkable. But ratios between them carry signal that neither parent
# does — the neutrophil-to-lymphocyte ratio is the best-known case, and it
# stays interpretable in a way that a fitted model coefficient does not.

# `icarecandidate` enumerates that search space instead of guessing at it.

# ## A small demonstration

# We simulate 120 patients with five correlated laboratory values and a binary
# outcome that depends on a *ratio* rather than on any single measurement.

# ---- simulate ----------------------------------------------------
n <- 120
labs <- data.frame(
  Neu = rnorm(n, 5.0, 1.2),
  Lym = rnorm(n, 2.0, 0.5),
  Mono = rnorm(n, 0.6, 0.15),
  Plt = rnorm(n, 250, 45),
  Hb  = rnorm(n, 135, 15),
  row.names = paste0("P", seq_len(n))
)
y <- as.integer((labs$Neu / labs$Lym) > median(labs$Neu / labs$Lym))

# Wrap it in a `IcareStat` object:

# ---- wrap --------------------------------------------------------
s <- create_stat(labs, group_col = NULL)
s

# ## Expanding into candidates

# `derive_candidates()` walks every unordered pair and applies every binary operator:

# ---- derive ------------------------------------------------------
s <- derive_candidates(s, arity = 2L, verbose = FALSE)
cat("indicators :", ncol(labs), "\n")
cat("pairs      :", choose(ncol(labs), 2), "\n")
cat("candidates :", ncol(s@derived.data), "\n")

# Each candidate carries a provenance record. Here are the first few:

# ---- ledger ------------------------------------------------------
head(derive_book(s), 6)

# ## Screening

# `rank_derived()` scores every candidate against the outcome by univariate
# AUC, tests it against 0.5 using the Hanley-McNeil standard error, and
# adjusts for multiplicity. The `gain` column is the difference between a
# candidate's AUC and that of the best single original indicator — the
# question that actually matters.

# ---- rank --------------------------------------------------------
ranked <- rank_derived(s, y)
head(ranked[, c("name", "expr", "auc", "p.adjust", "gain")], 8)

# ## Explaining a survivor

# Any candidate can be rendered back into a sentence:

# ---- explain -----------------------------------------------------
cat(explain_derived(s, ranked$name[1]))

# ## Keeping the good ones

# ---- select ------------------------------------------------------
kept <- select_derived(s, y, top_n = 5L, min_auc = 0.7)
names(kept)

# ## A prognostic outcome

# A group label is not the only endpoint. When the outcome is survival, the
# screen changes: `cox_derived()` fits one univariate Cox model per candidate
# and ranks by p-value, reporting the hazard ratio and Harrell's C alongside.

# We simulate a cohort where risk depends on *two* ratios at once, the
# neutrophil-to-lymphocyte and platelet-to-lymphocyte ratios, so that neither
# alone tells the whole story.

# ---- survival-sim ------------------------------------------------
set.seed(4242)
np <- 220
Neu <- rlnorm(np, log(4.0), 0.45)
Lym <- rlnorm(np, log(1.6), 0.40)
Plt <- rlnorm(np, log(180), 0.35)
Mono <- rlnorm(np, log(0.45), 0.50)
Alb <- rnorm(np, 38, 5)

lp <- 0.85 * log(Neu / Lym) + 0.50 * log(Plt / Lym)
lp <- lp - mean(lp)
ftime <- rexp(np, rate = 0.12 * exp(lp))
censor <- rexp(np, rate = 0.05)
status <- as.integer(ftime <= censor)
ftime <- pmin(ftime, censor)

labs2 <- data.frame(Neu = Neu, Lym = Lym, Plt = Plt, Mono = Mono, Alb = Alb,
                    row.names = paste0("S", seq_len(np)))
cat("patients:", np, " events:", sum(status), "\n")

# ---- cox-screen --------------------------------------------------
s2 <- derive_candidates(labs2, arity = 2L, ops = "advanced", verbose = FALSE)
prog <- cox_derived(s2, ftime, status, progress = FALSE)
head(prog[, c("name", "expr", "hr", "hr_low", "hr_high",
              "c_index", "p.adjust", "gain")], 6)

# The hazard ratio is per one standard deviation, because a ratio lives near 1
# while a product lives near 10^5 and a per-unit hazard ratio cannot be
# compared between them. Both ratios driving the simulation appear at the top
# of the list, and `gain` shows what they buy over the best single indicator.

# ## From a cut point to a paper table

# Papers do not report a continuous ratio; they report a threshold. Choosing
# the threshold that maximises the log-rank statistic is standard, but it is
# also optimistic — try enough thresholds and one will look good by chance.
# `cutoff_survival()` therefore repeats the entire selection on permuted data
# and returns `p.perm` next to the nominal `p.value`.

# ---- cut ---------------------------------------------------------
sel <- c("Neu_div_Lym", "Lym_div_Plt")
cut <- cutoff_survival(s2, ftime, status, candidates = sel,
                       n_perm = 100L, seed = 42L)
cut[, c("name", "cutoff", "direction", "n_high", "n_low",
        "hr", "hr_low", "hr_high", "p.value", "p.perm")]

# `cutoff` stays on the original scale of the indicator and `direction` records
# which side carries the risk, so `apply_cutoff()` can act on it directly.

# The construction used by papers reporting a "NLR combined with PLR score" is
# then just the sum of the two flags:

# ---- combine -----------------------------------------------------
score <- combine_score(s2, cut)
table(score$score)
group_survival(ftime, status, score$score)

# Three ordered risk groups with separated median survival, and a log-rank
# test over the whole stratification. Whether that combined score actually
# beats its own parts is a separate question — screen it like any other
# candidate rather than assuming more components are better.

# Finally, the univariable and multivariable hazard ratios that go into a
# results table, here adjusting for age and tumour size:

# ---- table -------------------------------------------------------
covs <- data.frame(age = round(rnorm(np, 55, 10)),
                   size = rlnorm(np, log(3.5), 0.5))
cox_table(s2, ftime, status, covs, candidates = sel)[
  , c("name", "expr", "hr_uni", "uni_low", "uni_high", "p_uni",
      "hr_multi", "multi_low", "multi_high", "p_multi")]

# ## Writing it up

# What remains is conventional, so the package ships the conventional figures.
# Every one of them takes the objects the workflow above already produced, and
# every one is a `ggplot`, so it can be themed or saved the usual way.

# The baseline table summarises the clinical variables by group and names the
# test behind each p-value:

# ---- table1 ------------------------------------------------------
clinical <- data.frame(
  age   = round(rnorm(np, 55, 10)),
  size  = round(rlnorm(np, log(3.5), 0.5), 1),
  grade = sample(c("I-II", "III-IV"), np, TRUE)
)
clinical$group <- ifelse(status == 1L, "Event", "Censored")
table_one(clinical, group = "group")

# A skewed variable is reported as a median and tested with a rank test; a
# symmetric one as a mean with a t-test. The `test` column says which, and it
# is worth reading before quoting any p-value.

# For the diagnostic figures we need a group label, so take the risk the
# simulation was built on and split the cohort at its median:

# ---- binary ------------------------------------------------------
y2 <- as.integer(lp > median(lp))
table(ifelse(y2 == 1L, "High risk", "Low risk"))

# The ROC curve, annotated with the same AUC that `rank_derived()` reports:

# ---- roc ---------------------------------------------------------
# 图尺寸(inches): width=5, height=4.5
plot_roc(s2, y2, candidates = sel)

# The prognostic figure is the Kaplan-Meier curve. The numbers at risk matter
# as much as the curves themselves, because the tail of a survival plot is only
# as trustworthy as the number of patients still in it:

# ---- km ----------------------------------------------------------
# 图尺寸(inches): width=5.5, height=5
km <- plot_km(ftime, status, score$score)
km
attr(km, "logrank")$p.value
attr(km, "median")

# Pass `risk_table = TRUE` to have the numbers at risk drawn underneath the
# curves; the returned object then carries the plot, the table, the counts, the
# log-rank test and the median survival.

# Hazard ratios go into the results table as a forest plot. Given a
# `cox_table()` result the univariable and multivariable fits appear side by
# side, which is the quickest way to see what adjustment did:

# ---- forest ------------------------------------------------------
# 图尺寸(inches): width=6.5, height=3.5
plot_forest(cox_table(s2, ftime, status, covs, candidates = sel))

# And the distribution behind a difference — a candidate that separates groups
# by AUC should also be visible as separated distributions:

# ---- compare -----------------------------------------------------
# 图尺寸(inches): width=6, height=3.5
plot_compare(s2, ifelse(y2 == 1L, "High risk", "Low risk"),
             candidates = sel)

# ## Scaling up

# The pool grows as `choose(p, arity) * length(ops)`. With 50 indicators, pairs
# alone contribute `choose(50, 2) * 11` ≈ 13,000 candidates; switching to
# triples takes the same 50 indicators past 150,000, because `choose(50, 3)` is
# already 19,600 before any operator is applied.

# ---- growth ------------------------------------------------------
# (原 eval = FALSE:以下代码默认不运行,需要时取消注释)
# p <- c(10, 20, 50)
# data.frame(
#   indicators = p,
#   pairs      = choose(p, 2),
#   triples    = choose(p, 3),
#   total_x10  = (choose(p, 2) + choose(p, 3)) * 10
# )

# Nothing here is capped by default: `max_features` is `Inf`, so the number of
# indicators you pass in is entirely yours to choose. Set it to a finite value
# only if you want oversized requests refused outright.

# The binding constraint is arithmetic rather than policy. Pairs grow
# quadratically and remain comfortable past 100 indicators. Triples grow
# cubically — `choose(100, 3)` is 161,700 combinations before any operator is
# applied — and become memory-bound around 50 to 60 indicators on a typical
# machine. Above 100,000 projected columns `derive_candidates()` prints the estimated
# size and proceeds, leaving the decision with you.

# When the pool outgrows memory, the useful levers are `arity = 2`,
# `ops = "basic"` (the literature classics) or `ops = "advanced"` (one per
# geometric family), or deriving on subsets and pooling the survivors. None
# of them consults the outcome, so an AUC computed afterwards is still a
# statement about the indicators.

# ## Where this sits

# `derive_candidates()` generates candidates; it does not decide which are real. Its
# output is a ranked shortlist plus an audit trail — which is the useful
# half of the problem. Confirming a candidate still needs a held-out set, and
# ideally a cohort that is not the one that suggested it.
