# ======================================================================
# TUTORIAL: Generating and evaluating derived (composite) indicators
#           with the icarecandidate package
# ----------------------------------------------------------------------
# Example data: 23 routine blood-count measurements from 591 plasma
# samples (239 healthy controls, 352 UTUC patients).
#
# What you will learn
#   PART A  Set-up and data
#   PART B  GENERATION  - how derived indicators are built
#       B1  What a derived indicator is
#       B2  Size the search space BEFORE computing (derive_plan)
#       B3  The operator catalogue (derive_ops) and operator presets
#       B4  Pairs and triples (derive_candidates, arity = 2 / 3)
#       B5  The ledger: where every column came from (derive_book)
#       B6  Argument roles: why "A x B / C" has three versions
#       B7  Published indices by name (derive_presets / derive_preset)
#       B8  Re-computing an index for a NEW patient (apply_derived)
#       B9  Guarding against missing data (min_coverage)
#       B10 The same workflow inside one object (create_stat)
#   PART C  EVALUATION  - how to judge a derived indicator
#       C1  Baseline: the best single measurement
#       C2  Rank every candidate (rank_derived)
#       C3  Which operators work best?
#       C4  Are the published indices any good?
#       C5  Does the winner beat its own parents? (compare_auc)
#       C6  Cut point, sensitivity, specificity (cutoff_diagnosis)
#       C7  Is the winner just luck of the search? (validate / permutation)
#       C8  Pitfall: uneven missing data
#       C9  Prognostic evaluation (cox_derived)
#       C10 From ranking to a shortlist and a report
#
# Style: no user-defined functions, no pipes. Every figure is printed on
# screen AND saved as a PDF in "figures/" (RColorBrewer "Set3" colours).
# Run the script from top to bottom.
# ======================================================================


# ######################################################################
# PART A. SET-UP AND DATA
# ######################################################################

library(icarecandidate)   # generate and evaluate derived indicators
library(ggplot2)          # plotting
library(survival)         # survival analysis (Part C9)
library(RColorBrewer)     # colour palettes

set.seed(20261016)        # reproducible results

# Set3 palette without the pale yellow (2) and light grey (9),
# which are hard to see on white paper. Use pal[1:n] for n colours.
pal <- brewer.pal(12, "Set3")[-c(2, 9)]
my_theme <- theme_classic(base_size = 11)

dir.create("figures", showWarnings = FALSE)

# Data shipped with the package
data(utuc_plasma)

# The 23 complete blood-count measurements
CBC <- c("WBC", "LYM_pct", "MONO_pct", "NEU_pct", "EOS_pct", "BASO_pct",
         "LYM", "MONO", "NEU", "EOS", "BASO",
         "RBC", "HGB", "HCT", "MCV", "MCH", "MCHC", "RDW_CV", "RDW_SD",
         "PLT", "MPV", "PCT", "PDW")

y   <- utuc_plasma$group                   # outcome: 0 = control, 1 = patient
cbc <- as.data.frame(utuc_plasma[, CBC])   # the input table of indicators

n_ctrl <- sum(y == 0)
n_case <- sum(y == 1)
cat("Controls:", n_ctrl, " Patients:", n_case, "\n")
head(cbc[, 1:6])

# A small subset of 5 indicators. We use it in Part B/C wherever we want
# to compare many settings quickly.
STAR <- c("MPV", "PDW", "PLT", "RDW_SD", "HCT")
star <- cbc[, STAR]


# ######################################################################
# PART B. GENERATION
# ######################################################################

# ----------------------------------------------------------------------
# B1. What is a derived indicator?
# ----------------------------------------------------------------------
# A derived indicator is a new number computed from the measurements of
# ONE sample, e.g. the platelet volume divided by the platelet
# distribution width. Nothing is estimated from the cohort (no mean,
# no coefficient), so the same value can be recomputed for any new
# patient from that patient's own results.
by_hand <- cbc$MPV / cbc$PDW
head(by_hand)

# derive_candidates() does this for EVERY pair (or triple) of indicators
# and EVERY operator in a catalogue. That is the whole idea of the package.


# ----------------------------------------------------------------------
# B2. Size the search space before computing anything
# ----------------------------------------------------------------------
# Every extra candidate is another test to correct for, so first ask
# "how many candidates will this create?". derive_plan() counts and
# lists them WITHOUT computing them.
plan   <- derive_plan(cbc, arity = 2L, ops = "advanced")
design <- attr(plan, "design")

data.frame(indicators = design$n_indicators,
           pairs      = design$n_combinations,
           operators  = design$n_operators,
           candidates = design$n_candidates,
           megabytes  = round(design$bytes / 1024^2, 1))

# The plan lists each candidate, its formula text and the model-formula
# term it corresponds to
head(plan[, c("name", "expr", "term")], 5)

# Is the index I have in mind inside the search space? Look it up by
# formula. (SII = PLT x NEU / LYM is a triple, so use arity = 3.)
sii_plan <- derive_plan(cbc[, c("LYM", "NEU", "PLT")], arity = 3L, ops = "all")
sii_plan[sii_plan$expr == "NEU x PLT / LYM", c("name", "expr", "term")]

# How does the search space grow with the operator preset and with the
# arity? Count it on the 5-indicator subset.
presets_2 <- c("basic", "advanced", "scale_free", "plus", "all")
presets_3 <- c("basic", "scale_free", "plus", "all")

size_tab <- data.frame(preset = character(0), arity = character(0),
                       candidates = numeric(0))

for (p in presets_2) {
  d <- attr(derive_plan(star, arity = 2L, ops = p), "design")
  size_tab <- rbind(size_tab,
                    data.frame(preset = p, arity = "Pairs",
                               candidates = d$n_candidates))
}
for (p in presets_3) {
  d <- attr(derive_plan(star, arity = 3L, ops = p), "design")
  size_tab <- rbind(size_tab,
                    data.frame(preset = p, arity = "Triples",
                               candidates = d$n_candidates))
}
size_tab

# ---- Figure 1: size of the search space by operator preset ----
size_tab$preset <- factor(size_tab$preset,
                          levels = c("basic", "advanced", "scale_free",
                                     "plus", "all"))

fig1 <- ggplot(size_tab, aes(x = preset, y = candidates, fill = arity)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7,
           colour = "black", linewidth = 0.3) +
  geom_text(aes(label = candidates),
            position = position_dodge(width = 0.8), vjust = -0.4, size = 3) +
  scale_fill_manual(values = c("Pairs" = pal[1], "Triples" = pal[4])) +
  labs(x = "Operator preset (ops =)",
       y = "Number of candidates (5 indicators)", fill = NULL) +
  my_theme +
  theme(legend.position = "top")

print(fig1)
pdf("figures/Fig1_search_space.pdf", width = 6.5, height = 4)
print(fig1)
dev.off()


# ----------------------------------------------------------------------
# B3. The operator catalogue
# ----------------------------------------------------------------------
# derive_ops() lists the operators (ratio, difference, product, ...).
# Presets (the ops = argument) select subsets of it:
#   "basic"      one canonical form per geometry
#   "advanced"   one representative of every distinct geometry
#   "scale_free" only operators whose ranking does not change when the
#                unit of an indicator changes (safe for mixed units)
#   "plus"       adds second-order forms such as A^2 / B
#   "all"        everything, including every argument-role assignment
ops_catalogue <- derive_ops()
names(ops_catalogue)          # what the catalogue contains
ops_catalogue$scale_invariant # which operators are unit-independent

# The extra operators that "plus" adds
derive_ops(tier = "plus")$name


# ----------------------------------------------------------------------
# B4. Generate pairs and triples
# ----------------------------------------------------------------------
# arity = 2 -> every pair of indicators; arity = 3 -> every triple.
pairs   <- derive_candidates(cbc, arity = 2L, ops = "advanced", verbose = FALSE)
triples <- derive_candidates(cbc, arity = 3L, ops = "basic",    verbose = FALSE)

ncol(pairs)      # number of pair composites
ncol(triples)    # number of triple composites
head(names(pairs))
head(names(triples))

# Each column is one derived indicator for all 591 samples
head(pairs[, 1:3])


# ----------------------------------------------------------------------
# B5. The ledger: where did every column come from?
# ----------------------------------------------------------------------
# derive_book() is the "recipe book": name, formula (expr), operator (op)
# and the parent indicators.
book <- derive_book(pairs)
head(book)

# Look up a specific candidate by its formula
book[book$expr == "MPV / PDW", ]


# ----------------------------------------------------------------------
# B6. Argument roles: why one triple gives several candidates
# ----------------------------------------------------------------------
# A composite is an UNORDERED set of indicators, but a ratio is not
# symmetric: "A x B / C" differs from "A x C / B". ops = "all" generates
# every mathematically distinct role assignment; "basic" generates one.
tri3  <- cbc[, c("LYM", "NEU", "PLT")]
basic <- derive_candidates(tri3, arity = 3L, ops = "basic", verbose = FALSE)
every <- derive_candidates(tri3, arity = 3L, ops = "all",   verbose = FALSE)

derive_book(basic)$expr     # one role assignment per operator
derive_book(every)$expr     # every distinct role assignment


# ----------------------------------------------------------------------
# B7. Published indices by name
# ----------------------------------------------------------------------
# The package knows nine published composite indices (NLR, PLR, SII, ...).
catalogue <- derive_presets()
catalogue

# Compute any subset by name, directly from a table that contains the
# parents. No formulas to type, so no transcription errors.
published <- derive_preset(utuc_plasma, which = c("NLR", "PLR", "SII"))
head(published)

# If the column names are ambiguous, tell the function which column
# plays which role with mapping =
derive_preset(cbc[, c("NEU", "LYM", "PLT")], which = "NLR",
              mapping = c(Neutrophil = "NEU", Lymphocyte = "LYM"))$NLR[1:3]


# ----------------------------------------------------------------------
# B8. Re-compute a derived indicator for a new patient
# ----------------------------------------------------------------------
# Because every candidate is a closed form, the ledger is enough to
# recompute it from raw values - exactly what a clinical report needs.
win_name <- book$name[book$expr == "MPV / PDW"]
one_row  <- utuc_plasma[7, c("MPV", "PDW")]

data.frame(as_screened = pairs[[win_name]][7],
           as_rebuilt  = apply_derived(one_row, pairs, names = win_name)[[1]],
           as_by_hand  = one_row$MPV / one_row$PDW)
# Three numbers, one value.


# ----------------------------------------------------------------------
# B9. Guard against missing data at generation time
# ----------------------------------------------------------------------
# min_coverage = 0.9 drops candidates that fewer than 90% of the samples
# can compute. It looks only at missingness, never at the outcome.
# (The 23 blood counts are complete, so nothing is removed here; see
# Part C8 for a panel where it matters.)
pairs_guarded <- derive_candidates(cbc, arity = 2L, ops = "advanced",
                                   min_coverage = 0.9, verbose = FALSE)
c(without_guard = ncol(pairs), with_guard = ncol(pairs_guarded))


# ----------------------------------------------------------------------
# B10. The same workflow inside one object
# ----------------------------------------------------------------------
# create_stat() bundles raw data, outcome/metadata and derived columns
# in one object, so a number quoted today can be traced later.
stat <- create_stat(
  raw.data  = cbc,
  info.data = utuc_plasma[, c("group", "os_months", "os_event", "age", "sex")],
  group_col = "group"
)

stat <- derive_preset(stat, which = c("NLR", "PLR", "SII"))   # add published
names(stat@derived.data)

stat <- derive_candidates(stat, arity = 2L, ops = "advanced",
                          min_coverage = 0.9, verbose = FALSE)
ncol(stat@derived.data)


# ######################################################################
# PART C. EVALUATION
# ######################################################################

# ----------------------------------------------------------------------
# C1. Baseline: the best single measurement
# ----------------------------------------------------------------------
# A derived indicator is only interesting if it beats what its parents
# can already do. AUC: 0.5 = coin flip, 1 = perfect separation.
# AUC = W / (n_patients * n_controls), W from the Wilcoxon rank-sum test.
single_auc <- numeric(length(CBC))

for (i in 1:length(CBC)) {
  x <- cbc[[CBC[i]]]
  w <- wilcox.test(x[y == 1], x[y == 0], exact = FALSE)$statistic
  single_auc[i] <- w / (n_case * n_ctrl)
}

# An indicator that is LOWER in patients has AUC < 0.5 but separates just
# as well in the other direction: separation = max(AUC, 1 - AUC).
single <- data.frame(measurement = CBC,
                     auc         = round(single_auc, 3),
                     separation  = round(pmax(single_auc, 1 - single_auc), 3))
single <- single[order(-single$separation), ]
head(single, 5)

base_auc    <- max(single$separation)
best_single <- single$measurement[1]
cat("Best single measurement:", best_single, " AUC =", base_auc, "\n")


# ----------------------------------------------------------------------
# C2. Rank every candidate
# ----------------------------------------------------------------------
# rank_derived() computes, for every candidate: AUC, DeLong 95% CI,
# adjusted p-value, and "gain" = AUC minus the best single measurement.
ranked <- rank_derived(pairs, y)

top10 <- head(ranked[, c("expr", "auc", "ci_low", "ci_high", "p.adjust", "gain")], 10)
top10$auc     <- round(top10$auc, 3)
top10$ci_low  <- round(top10$ci_low, 3)
top10$ci_high <- round(top10$ci_high, 3)
top10$gain    <- round(top10$gain, 3)
top10

best_name <- ranked$name[1]
best_expr <- ranked$expr[1]
cat("Best composite:", best_expr, " AUC =", round(ranked$auc[1], 3),
    " gain =", round(ranked$gain[1], 3), "\n")

# How many candidates beat the best single measurement at all?
n_beat <- sum(ranked$gain > 0, na.rm = TRUE)
cat(n_beat, "of", nrow(ranked), "candidates beat the best single measurement\n")

# Note: the top rows can be the same ordering written two ways
# (e.g. A / B and ang(A, B) are monotone functions of each other, so they
# get identical AUCs). Read the top 10 as "distinct orderings", not as
# ten independent discoveries.

# ---- Figure 2: distribution of AUC over ALL candidates ----
ranked_ok <- ranked[!is.na(ranked$auc), ]

fig2 <- ggplot(ranked_ok, aes(x = auc)) +
  geom_histogram(bins = 40, fill = pal[1], colour = "white", linewidth = 0.25) +
  geom_vline(xintercept = base_auc, linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = ranked$auc[1], colour = pal[4], linewidth = 0.8) +
  annotate("text", x = base_auc, y = Inf, label = "best single",
           hjust = 1.1, vjust = 1.6, size = 3) +
  annotate("text", x = ranked$auc[1], y = Inf, label = "best composite",
           hjust = 1.1, vjust = 3.2, size = 3) +
  labs(x = "AUC (oriented)", y = "Number of candidates") +
  my_theme

print(fig2)
pdf("figures/Fig2_AUC_distribution.pdf", width = 6.4, height = 4)
print(fig2)
dev.off()

# ---- Figure 3: the ten best composites vs. the best single measurement ----
# Reverse the sign if the best single measurement is lower in patients.
single_ci <- auc_ci(-cbc[[best_single]], y)

fig3_data <- data.frame(
  label   = c(paste("Best single:", best_single), top10$expr),
  auc     = c(base_auc, top10$auc),
  ci_low  = c(single_ci$ci_low, top10$ci_low),
  ci_high = c(single_ci$ci_high, top10$ci_high),
  kind    = c("Single", rep("Composite", nrow(top10)))
)
fig3_data$label <- factor(fig3_data$label, levels = rev(fig3_data$label))

fig3 <- ggplot(fig3_data, aes(x = auc, y = label)) +
  geom_vline(xintercept = base_auc, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                width = 0.2, colour = "grey40") +
  geom_point(aes(fill = kind), shape = 21, size = 3.5, colour = "black") +
  scale_fill_manual(values = c("Single" = pal[4], "Composite" = pal[1])) +
  labs(x = "Area under the ROC curve (95% CI)", y = NULL, fill = NULL) +
  my_theme +
  theme(legend.position = "top")

print(fig3)
pdf("figures/Fig3_top_composites.pdf", width = 6.9, height = 4.6)
print(fig3)
dev.off()


# ----------------------------------------------------------------------
# C3. Which operators work best?
# ----------------------------------------------------------------------
# Join the ranking to the ledger to see which operator produced each
# candidate, then compare operators.
ranked$op <- book$op[match(ranked$name, book$name)]
ranked_op <- ranked[!is.na(ranked$auc) & !is.na(ranked$op), ]

# Best AUC reached by each operator
op_best <- aggregate(auc ~ op, data = ranked_op, FUN = max)
op_best <- op_best[order(-op_best$auc), ]
head(op_best, 10)

# ---- Figure 4: AUC by operator ----
# Order operators by their median AUC
op_median <- aggregate(auc ~ op, data = ranked_op, FUN = median)
ranked_op$op <- factor(ranked_op$op,
                       levels = op_median$op[order(op_median$auc)])

fig4 <- ggplot(ranked_op, aes(x = op, y = auc)) +
  geom_boxplot(fill = pal[3], colour = "black", linewidth = 0.3,
               outlier.size = 0.6) +
  coord_flip() +
  labs(x = "Operator", y = "AUC (oriented)") +
  my_theme

print(fig4)
pdf("figures/Fig4_AUC_by_operator.pdf", width = 6, height = 6)
print(fig4)
dev.off()


# ----------------------------------------------------------------------
# C4. Are the published indices any good?
# ----------------------------------------------------------------------
# Published indices are ordinary members of the search space, so we can
# find them in the ranking by formula.
preset_expr <- c(NLR = "NEU / LYM", PLR = "PLT / LYM", LMR = "LYM / MONO",
                 MLR = "MONO / LYM", NPR = "NEU / PLT", ELR = "EOS / LYM",
                 BLR = "BASO / LYM")

preset_tab <- data.frame(index = names(preset_expr), expr = preset_expr,
                         auc = NA, rank = NA)

for (i in 1:nrow(preset_tab)) {
  j  <- which(book$expr == preset_tab$expr[i])      # row in the ledger
  jj <- match(book$name[j], ranked$name)            # row in the ranking
  preset_tab$auc[i]  <- ranked$auc[jj]
  preset_tab$rank[i] <- jj
}
preset_tab$auc <- round(preset_tab$auc, 3)
rownames(preset_tab) <- NULL
preset_tab

# ---- Figure 5: published indices vs. the best single and best composite ----
fig5_data <- data.frame(
  label = c(paste("Best composite:", best_expr),
            paste("Best single:", best_single),
            preset_tab$index),
  auc   = c(ranked$auc[1], base_auc, preset_tab$auc),
  group = c("Search winner", "Search winner", rep("Published index", nrow(preset_tab)))
)
fig5_data <- fig5_data[order(fig5_data$auc), ]
fig5_data$label <- factor(fig5_data$label, levels = fig5_data$label)

fig5 <- ggplot(fig5_data, aes(x = label, y = auc, fill = group)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", auc)), hjust = -0.15, size = 3) +
  coord_flip(ylim = c(0.5, 1)) +
  scale_fill_manual(values = c("Search winner" = pal[1],
                               "Published index" = pal[5])) +
  labs(x = NULL, y = "AUC", fill = NULL) +
  my_theme +
  theme(legend.position = "top")

print(fig5)
pdf("figures/Fig5_published_indices.pdf", width = 6.4, height = 4)
print(fig5)
dev.off()


# ----------------------------------------------------------------------
# C5. Does the winner beat its own parents?
# ----------------------------------------------------------------------
# "Beating chance" (p against AUC = 0.5) is a low bar. The real claim is
# that the composite beats each indicator it was built from. Both are
# estimated on the SAME samples, so use the paired DeLong test.
# compare_auc() orients each score automatically.
winner <- pairs[[best_name]]

cmp_mpv <- compare_auc(winner, cbc$MPV, y, labels = c(best_expr, "MPV"))
cmp_pdw <- compare_auc(winner, cbc$PDW, y, labels = c(best_expr, "PDW"))
cmp <- rbind(cmp_mpv, cmp_pdw)
cmp[, c("comparison", "auc_a", "auc_b", "delta", "ci_low", "ci_high", "p.value")]

# ---- Figure 6: ROC curves of the composite, its parents and NLR ----
roc_input <- data.frame(`MPV / PDW`     = winner,
                        MPV             = cbc$MPV,
                        `PDW, reversed` = -cbc$PDW,
                        NLR             = published$NLR,
                        check.names = FALSE)

fig6 <- plot_roc(roc_input, y, candidates = names(roc_input),
                 legend = "right", palette = pal[1:4], theme = my_theme)

print(fig6)
pdf("figures/Fig6_ROC.pdf", width = 8.2, height = 4.9)
print(fig6)
dev.off()


# ----------------------------------------------------------------------
# C6. Cut point, sensitivity and specificity
# ----------------------------------------------------------------------
# An AUC becomes a clinical claim only after a threshold is chosen.
# cutoff_diagnosis() picks the Youden-optimal cut point; n_perm repeats
# the whole selection on shuffled labels to correct the p-value.
parents_fig <- data.frame(MPV         = cbc$MPV,
                          PDW         = cbc$PDW,
                          `MPV / PDW` = winner,
                          check.names = FALSE)

acc <- cutoff_diagnosis(parents_fig, y, n_perm = 999L, seed = 1)
acc[, c("name", "cutoff", "direction", "sensitivity", "specificity", "auc",
        "p.value", "p.perm")]


# ----------------------------------------------------------------------
# C7. Is the winner just luck of the search?
# ----------------------------------------------------------------------
# We picked the maximum of thousands of AUCs, which is biased upwards.

# (a) Re-run the ranking inside cross-validation folds.
#     "nested" is the honest AUC of the whole procedure.
cv <- validate_derived(cbc, y, arity = 2L, ops = "advanced", top_n = 3L,
                       folds = 5L, repeats = 1L, seed = 20261016,
                       verbose = FALSE)
cv$candidates          # full-data AUC of the top 3 and how often re-selected
cv$nested              # nested AUC (report this one)
cv$selection_bias      # gap between full-data and nested estimates
cv$stability           # share of folds that re-selected the same winner

# (b) Permutation test of the maximum: shuffle outcome labels and see how
#     high the BEST AUC of the whole search space gets by chance alone.
perm <- perm_test_derived(pairs, y, n_perm = 500, seed = 20261016)
perm


# ----------------------------------------------------------------------
# C8. Pitfall: uneven missing data
# ----------------------------------------------------------------------
# Biochemistry tests (e.g. total protein) exist almost only for patients.
# Candidates built from them are "compared" on very few controls and look
# spectacular. Two guards:
#   - min_coverage at generation time (Part B9)
#   - min_group at ranking time
ALL <- names(utuc_plasma)[sapply(utuc_plasma, is.numeric)]
ALL <- setdiff(ALL, c("group", "age", "smoking", "drinking", "os_months",
                      "os_event", "pfs_months", "pfs_event", "size_cm"))
wide_panel <- as.data.frame(utuc_plasma[, ALL])

# No guard: read n_control, the number of controls behind each AUC
wide_all    <- derive_candidates(wide_panel, arity = 2L, ops = "advanced",
                                 verbose = FALSE)
wide_ranked <- rank_derived(wide_all, y)
head(wide_ranked[, c("expr", "auc", "n_used", "n_control", "coverage")], 4)

# Guard 1: drop candidates that most samples cannot compute
wide_guarded <- derive_candidates(wide_panel, arity = 2L, ops = "advanced",
                                  min_coverage = 0.9, verbose = FALSE)
guarded_ranked <- rank_derived(wide_guarded, y)
head(guarded_ranked[, c("expr", "auc", "n_used", "n_control", "coverage")], 4)

# Guard 2: refuse to score a comparison with fewer than 50 per group
minn_ranked <- rank_derived(wide_all, y, min_group = 50L)
head(minn_ranked[, c("expr", "auc", "n_used", "n_control")], 4)


# ----------------------------------------------------------------------
# C9. Prognostic evaluation
# ----------------------------------------------------------------------
# For a survival outcome, rank by univariable Cox regression.
# Only the 352 patients have follow-up.
case <- utuc_plasma[utuc_plasma$group == 1, ]

pfs_time  <- case$pfs_months
pfs_event <- as.integer(case$pfs_event)     # 1 = progressed, 0 = censored
case_cbc  <- as.data.frame(case[, CBC])

case_pairs <- derive_candidates(case_cbc, arity = 2L, ops = "advanced",
                                verbose = FALSE)

# hr = hazard ratio; c_index = concordance; gain = c_index minus the best
# single measurement's c_index
prog <- cox_derived(case_pairs, pfs_time, pfs_event, progress = FALSE)

prog_top <- head(prog[, c("expr", "hr", "p.adjust", "c_index", "gain")], 10)
prog_top$hr      <- round(prog_top$hr, 2)
prog_top$c_index <- round(prog_top$c_index, 3)
prog_top$gain    <- round(prog_top$gain, 3)
prog_top

base_c <- prog$c_index[1] - prog$gain[1]
cat("Best single C-index:", round(base_c, 3),
    " Best composite C-index:", round(prog$c_index[1], 3), "\n")

# ---- Figure 7: C-index of the ten best prognostic composites ----
fig7_data <- data.frame(label   = prog_top$expr,
                        c_index = prog_top$c_index)
fig7_data$label <- factor(fig7_data$label, levels = rev(fig7_data$label))

fig7 <- ggplot(fig7_data, aes(x = c_index, y = label)) +
  geom_vline(xintercept = base_c, linetype = "dashed", colour = "grey30") +
  geom_point(shape = 21, fill = pal[1], size = 3.5, colour = "black") +
  annotate("text", x = base_c, y = Inf, label = "best single",
           hjust = 1.1, vjust = 1.6, size = 3) +
  labs(x = "C-index for progression-free survival", y = NULL) +
  my_theme

print(fig7)
pdf("figures/Fig7_prognostic_Cindex.pdf", width = 6.4, height = 4)
print(fig7)
dev.off()


# ----------------------------------------------------------------------
# C10. From ranking to a shortlist and a report
# ----------------------------------------------------------------------
# select_derived(): rank, keep candidates above a floor, return only
# those columns (the ledger stays attached, so apply_derived() still works)
selected <- select_derived(stat, y = stat@info.data$group,
                           top_n = 5L, min_auc = 0.6)
names(selected)

# report_candidates(): the ranked table joined to the ledger, formatted
# for a manuscript (ci is a ready-made text string)
report <- report_candidates(rank_derived(stat, y = stat@info.data$group),
                            top_n = 5L)
report[, c("name", "expr", "auc", "ci", "p.adjust")]

# explain_derived(): one sentence describing where a candidate came from,
# generated from the same record that computed the number. Handy for a
# Methods paragraph.
cat(strwrap(explain_derived(stat, ranked$name[1]), width = 78), sep = "\n")


# ======================================================================
# SUMMARY OF THE WORKFLOW
# ======================================================================
# GENERATE
#   derive_plan()        count the search space first
#   derive_ops()         inspect the operators; choose an ops preset
#   derive_candidates()  build pairs / triples (arity = 2 or 3)
#   derive_book()        the ledger: formula, operator, parents
#   derive_preset()      published indices by name
#   apply_derived()      recompute for new patients from the ledger
# EVALUATE
#   rank_derived()       AUC, CI, adjusted p, gain over best single
#   compare_auc()        paired test against the parents
#   cutoff_diagnosis()   cut point, sensitivity, specificity
#   validate_derived()   cross-validated ("nested") AUC
#   perm_test_derived()  null distribution of the maximum AUC
#   cox_derived()        the same for survival outcomes
# GUARD
#   min_coverage (generation) and min_group (ranking) against uneven
#   missing data; always read n_used / n_control next to the AUC.
#
# Figures are in the "figures/" folder (vector PDF, Set3 colours).
