# ======================================================================
# icarecandidate Essential Commands
# (a short command list, organised like Seurat's "Essential Commands")
# ----------------------------------------------------------------------
# Notation used below
#   cbc   : data.frame, rows = samples, columns = numeric indicators
#   y     : binary outcome (0 = control, 1 = case), same length as nrow(cbc)
#   time, event : survival time and event indicator (1 = event)
#   stat  : an "IcareStat" object made by create_stat()
# Each block is independent; copy what you need.
# ======================================================================

library(icarecandidate)


# ======================================================================
## 1. Standard icarecandidate workflow
# ======================================================================

# --- data-frame version (shortest path, good inside a script) ---
pairs  <- derive_candidates(cbc, arity = 2L, ops = "advanced")  # generate
ranked <- rank_derived(pairs, y)                                # evaluate
head(ranked)                                                    # leaderboard

# --- the full chain: generate -> rank -> compare -> cut point -> validate ---
pairs  <- derive_candidates(cbc, arity = 2L, ops = "advanced", verbose = FALSE)
ranked <- rank_derived(pairs, y)
winner <- pairs[[ranked$name[1]]]
cmp    <- compare_auc(winner, cbc$MPV, y, labels = c("composite", "MPV"))
cut    <- cutoff_diagnosis(data.frame(composite = winner), y, n_perm = 999L, seed = 1)
cv     <- validate_derived(cbc, y, arity = 2L, ops = "advanced", folds = 5L, seed = 1)
plot_roc(data.frame(composite = winner, MPV = cbc$MPV), y)

# --- object version (keeps data, outcome and derived columns together) ---
stat <- create_stat(raw.data = cbc, info.data = info, group_col = "group")
stat <- derive_candidates(stat, arity = 2L, ops = "advanced", min_coverage = 0.9)
rank_derived(stat, y = stat@info.data$group)


# ======================================================================
## 2. icarecandidate object: data access
# ======================================================================

### Create an object
stat <- create_stat(raw.data = cbc, info.data = info, group_col = "group")
stat <- create_stat(labs, group_col = NULL)         # no outcome / metadata

### Raw data, metadata and derived columns
stat@raw.data                  # original indicators
stat@info.data                 # outcome and clinical metadata
stat@derived.data              # derived indicators (after derive_*())

### Names and sizes
colnames(stat@raw.data)        # indicator names
names(stat@derived.data)       # candidate names
nrow(stat@raw.data)            # number of samples
ncol(stat@derived.data)        # number of candidates

### Data-frame results are ordinary data frames
pairs[["MPV_div_PDW"]]         # one derived column by name
pairs[, 1:5]                   # first five derived columns
ranked[ranked$gain > 0, ]      # keep candidates that beat the best single one


# ======================================================================
## 3. Generating derived indicators
# ======================================================================

### Pairs and triples
derive_candidates(cbc, arity = 2L)          # every pair of indicators
derive_candidates(cbc, arity = 3L)          # every triple of indicators

### Operator presets (ops =)
derive_candidates(cbc, arity = 2L, ops = "basic")       # one form per geometry
derive_candidates(cbc, arity = 2L, ops = "advanced")    # one per distinct geometry
derive_candidates(cbc, arity = 2L, ops = "scale_free")  # unit-independent only
derive_candidates(cbc, arity = 2L, ops = "plus")        # + second-order forms
derive_candidates(cbc, arity = 3L, ops = "all")         # every role assignment

### Inspect the operator catalogue
derive_ops()                            # all operators
derive_ops()$scale_invariant            # operators safe for mixed units
derive_ops(tier = "plus")$name          # operators added by "plus"

### Look before you compute: size of the search space
plan   <- derive_plan(cbc, arity = 2L, ops = "advanced")
design <- attr(plan, "design")
design$n_candidates                     # number of candidates
head(plan[, c("name", "expr", "term")]) # formula text and model term

### Is a given index inside the search space?
sii <- derive_plan(cbc[, c("LYM", "NEU", "PLT")], arity = 3L, ops = "all")
sii[sii$expr == "NEU x PLT / LYM", ]

### Drop candidates that few samples can compute (never looks at y)
derive_candidates(cbc, arity = 2L, min_coverage = 0.9)


# ======================================================================
## 4. The ledger: provenance of every derived column
# ======================================================================

book <- derive_book(pairs)                  # name, expr, op, parents
head(book)
book[book$expr == "MPV / PDW", ]            # find a candidate by formula
book$name[book$expr == "MPV / PDW"]         # its column name

### Explain a candidate in one sentence (for a Methods paragraph)
explain_derived(stat, "MPV_div_PDW")

### Recompute a candidate from raw values (e.g. for a new patient)
new_patient <- data.frame(MPV = 10.2, PDW = 12.5)
apply_derived(new_patient, pairs, names = "MPV_div_PDW")


# ======================================================================
## 5. Published indices by name
# ======================================================================

derive_presets()                                        # catalogue of indices
derive_preset(cbc, which = c("NLR", "PLR", "SII"))      # compute by name
derive_preset(stat, which = "NLR")                      # add to an object

### Say which column plays which role
derive_preset(cbc, which = "NLR",
              mapping = c(Neutrophil = "NEU", Lymphocyte = "LYM"))


# ======================================================================
## 6. Selecting and reporting candidates
# ======================================================================

### Shortlist: top candidates above a floor
select_derived(stat, y = stat@info.data$group, top_n = 5L, min_auc = 0.6)

### Manuscript-ready table
report_candidates(rank_derived(stat, y = stat@info.data$group), top_n = 5L)

### Table 1
table_one(clinical, group = "cohort")


# ======================================================================
## 7. Evaluation: binary outcome (diagnosis)
# ======================================================================

### Rank all candidates
ranked <- rank_derived(pairs, y)
ranked[, c("expr", "auc", "ci_low", "ci_high", "p.adjust", "gain")]
rank_derived(pairs, y, min_group = 50L)     # refuse tiny comparison groups

### AUC and confidence interval of one score
auc_ci(score, y)

### Paired comparison of two scores (DeLong)
compare_auc(winner, cbc$MPV, y, labels = c("composite", "MPV"))

### Optimal cut point, sensitivity, specificity
acc  <- cutoff_diagnosis(scores_df, y, n_perm = 999L, seed = 1)
pred <- apply_cutoff(scores_df, acc)        # 0/1 classification

### Cross-validated (nested) performance of the whole search
cv <- validate_derived(cbc, y, arity = 2L, ops = "advanced", top_n = 3L,
                       folds = 5L, repeats = 1L, seed = 1)
cv$nested                                   # honest AUC
cv$selection_bias                           # optimism from picking the winner

### Permutation test for the maximum AUC of the search space
perm_test_derived(pairs, y, n_perm = 500, seed = 1)


# ======================================================================
## 8. Evaluation: survival outcome (prognosis)
# ======================================================================

### Rank candidates by univariable Cox regression
prog <- cox_derived(pairs, time, event, progress = FALSE)
prog[, c("expr", "hr", "p.adjust", "c_index", "gain")]

### Maximally selected cut point (permutation-corrected)
cut <- cutoff_survival(pairs, time, event, candidates = prog$name[1:2],
                       n_perm = 999, seed = 1)

### Combine cut points into a risk score and compare groups
score  <- combine_score(pairs, cut)
strata <- group_survival(time, event, score$score)
strata$groups; strata$logrank

### Time-dependent AUC at a horizon
auc_time(score_vec, time, event, at = 36)
compare_auc_time(score_a, score_b, time, event, at = 36, n_boot = 400, seed = 1)

### Compare concordance of several markers
compare_c_index(composite = score_vec, stage = stage_vec,
                time = time, status = event, n_boot = 500L, seed = 1)

### Adjusted models
cox_table(pairs, time, event, covariates = covariates, candidates = prog$name[1:2])
cox_increment(score_vec, time, event, base = covariates, n_boot = 500, seed = 1)
cox_optimism(score_vec, time, event, covariates = covariates, n_boot = 500L, seed = 1)
cox_quartiles(score_vec, time, event, covariates = covariates)
cox_rcs(score_vec, time, event, covariates = covariates, knots = 4L)
cox_strata(score_vec, time, event, strata = grade, covariates = covariates)
cox_subgroup(score_vec, time, event, by = data.frame(sex = sex),
             covariates = covariates, cut = 5)
ph_cox(score_vec, time, event, covariates = covariates)   # PH assumption
cutoff_stability(score_vec, time, event, n_boot = 500L, seed = 1)

### Everything above in one call
prof <- cox_profile(score_vec, time, event, covariates = covariates,
                    by = data.frame(sex = sex), n_boot = 500, n_perm = 1000, seed = 1)
summary(prof)                 # long table of all results
plot(prof, "all")             # four-panel figure


# ======================================================================
## 9. Visualization in icarecandidate
# ======================================================================
# All plot_*() functions return ggplot2 objects and accept
# palette = <vector of colours> and theme = <ggplot2 theme>.

pal <- RColorBrewer::brewer.pal(12, "Set3")[-c(2, 9)]
th  <- ggplot2::theme_classic(base_size = 11)

### Diagnosis
plot_roc(scores_df, y, candidates = names(scores_df), palette = pal[1:3], theme = th)
plot_compare(scores_df, group, candidates = names(scores_df), method = "violin",
             palette = pal[1:2], theme = th)
plot_confusion(y, pred, labels = c("Control", "Case"), theme = th)
plot_calibration(pred_prob, y_test, n_bins = 5L, theme = th)
plot_dca(pred_prob, y_test, theme = th)

### Survival
plot_km(time, event, group, risk_table = TRUE, palette = pal[1:3], theme = th)
plot_km_compare(scores_df, time, event, cut, nrow = 1L, theme = th)
plot_roc_time(scores_df, time, event, at = 36, n_boot = 200, theme = th)
plot_rcs(rcs_fit, theme = th)
plot_ph(ph_fit, theme = th)
plot_cutoff_stability(stab_fit, theme = th)

### Effect sizes
plot_forest(ct, show_p = TRUE, theme = th)      # cox_table() or odds-ratio table

### Save a figure as a vector PDF
p <- plot_roc(scores_df, y)
pdf("Fig_ROC.pdf", width = 8, height = 5); print(p); dev.off()


# ======================================================================
## 10. Guarding against common pitfalls
# ======================================================================

### Uneven missing data: read the counts next to every AUC
ranked[, c("expr", "auc", "n_used", "n_case", "n_control", "coverage")]

### Guard 1: at generation time
derive_candidates(cbc, arity = 2L, min_coverage = 0.9)

### Guard 2: at ranking time
rank_derived(pairs, y, min_group = 50L)

### Remember
# - Rank against the best SINGLE indicator ("gain"), not against 0.5.
# - Report the nested AUC (validate_derived), not the in-sample winner AUC.
# - Mixed units?  ops = "scale_free".
