# ======================================================================
# Composite blood-count indices in upper tract urothelial carcinoma (UTUC)
# Beginner-friendly version
# ----------------------------------------------------------------------
# Question: does combining two routine blood-count measurements
#           discriminate healthy controls from UTUC patients better than
#           any single measurement alone?
#
# Style of this script:
#   1. No user-defined functions; only base R, ggplot2, survival and
#      icarecandidate functions.
#   2. No pipes (|>) and no lapply / vapply / do.call.
#   3. Every figure is printed on screen AND saved as a PDF in "figures/".
#      All figures use the RColorBrewer "Set3" palette and a clean
#      ggplot2 theme (theme_classic) suitable for journal submission.
# Run the script from top to bottom.
# ======================================================================


# ----------------------------------------------------------------------
# Step 0: Packages, random seed, colours and output folder
# ----------------------------------------------------------------------
# If a package is missing, install it first, e.g. install.packages("survival")
library(icarecandidate)   # generate and screen composite indices
library(ggplot2)          # plotting
library(survival)         # survival analysis
library(RColorBrewer)     # colour palettes

set.seed(20261016)        # fixed seed so results are reproducible

# Set3 has 12 colours. Drop no. 2 (pale yellow) and no. 9 (light grey)
# because they are hard to see on a white background.
# Use pal[1:n] whenever a figure needs n colours.
pal <- brewer.pal(12, "Set3")[-c(2, 9)]

# One clean theme for every figure
my_theme <- theme_classic(base_size = 11)

# Folder for the PDF files
dir.create("figures", showWarnings = FALSE)


# ----------------------------------------------------------------------
# Step 1: Load the data
# ----------------------------------------------------------------------
# utuc_plasma ships with the package: 591 plasma samples
# (239 healthy controls + 352 UTUC patients).
data(utuc_plasma)

dim(utuc_plasma)
table(utuc_plasma$cohort)

# The 23 complete blood-count measurements (same analyser, same blood tube)
CBC <- c("WBC", "LYM_pct", "MONO_pct", "NEU_pct", "EOS_pct", "BASO_pct",
         "LYM", "MONO", "NEU", "EOS", "BASO",
         "RBC", "HGB", "HCT", "MCV", "MCH", "MCHC", "RDW_CV", "RDW_SD",
         "PLT", "MPV", "PCT", "PDW")

y   <- utuc_plasma$group                   # 0 = control, 1 = patient
cbc <- as.data.frame(utuc_plasma[, CBC])   # keep the 23 measurements only

n_ctrl <- sum(y == 0)
n_case <- sum(y == 1)
cat("Controls:", n_ctrl, " Patients:", n_case, "\n")


# ----------------------------------------------------------------------
# Step 2: Baseline - how well does a single measurement do?
# ----------------------------------------------------------------------
# AUC: 0.5 = coin flip, 1 = perfect separation.
# AUC can be computed from the Wilcoxon rank-sum statistic:
#   AUC = W / (n_patients * n_controls)
single_auc <- numeric(length(CBC))         # empty vector to store results

for (i in 1:length(CBC)) {
  x <- cbc[[CBC[i]]]
  w <- wilcox.test(x[y == 1], x[y == 0], exact = FALSE)$statistic
  single_auc[i] <- w / (n_case * n_ctrl)
}

# A measurement that is LOWER in patients has AUC < 0.5, but it separates
# the groups just as well in the opposite direction, so use
# separation = max(AUC, 1 - AUC).
single <- data.frame(measurement = CBC,
                     auc         = round(single_auc, 3),
                     separation  = round(pmax(single_auc, 1 - single_auc), 3))
single <- single[order(-single$separation), ]   # best first

head(single, 5)

base_auc    <- max(single$separation)      # best single-measurement AUC
best_single <- single$measurement[1]
cat("Best single measurement:", best_single, " AUC =", base_auc, "\n")


# ----------------------------------------------------------------------
# Step 3: Generate pairwise composite indices
# ----------------------------------------------------------------------
# derive_candidates() combines every pair of measurements with many
# operators (ratio, difference, product, ...) to create candidates.
pairs <- derive_candidates(cbc, arity = 2L, ops = "advanced", verbose = FALSE)

ncol(pairs)          # number of candidate composites
head(names(pairs))   # a few candidate names


# ----------------------------------------------------------------------
# Step 4: Rank all candidates by AUC
# ----------------------------------------------------------------------
ranked <- rank_derived(pairs, y)

# expr = formula; auc = AUC; ci_low / ci_high = 95% CI;
# p.adjust = multiplicity-adjusted p-value;
# gain = improvement over the best single measurement
top10 <- head(ranked[, c("expr", "auc", "ci_low", "ci_high", "p.adjust", "gain")], 10)
top10$auc     <- round(top10$auc, 3)
top10$ci_low  <- round(top10$ci_low, 3)
top10$ci_high <- round(top10$ci_high, 3)
top10$gain    <- round(top10$gain, 3)
top10

best_name <- ranked$name[1]     # column name of the winner
best_expr <- ranked$expr[1]     # its formula (here: MPV / PDW)
cat("Best composite:", best_expr, " AUC =", round(ranked$auc[1], 3),
    " gain over best single =", round(ranked$gain[1], 3), "\n")

# How many candidates beat the best single measurement at all?
sum(ranked$gain > 0, na.rm = TRUE)

# ---- Figure 1: ten best composites vs. the best single measurement ----
# The best single measurement (PDW) is lower in patients, so its score is
# reversed (negative) to point in the discriminating direction.
single_ci <- auc_ci(-cbc[[best_single]], y)

fig1_data <- data.frame(
  label   = c(paste("Best single:", best_single), top10$expr),
  auc     = c(base_auc, top10$auc),
  ci_low  = c(single_ci$ci_low, top10$ci_low),
  ci_high = c(single_ci$ci_high, top10$ci_high),
  kind    = c("Single", rep("Composite", nrow(top10)))
)
# Keep the row order on the y axis (first row at the top)
fig1_data$label <- factor(fig1_data$label, levels = rev(fig1_data$label))

fig1 <- ggplot(fig1_data, aes(x = auc, y = label)) +
  geom_vline(xintercept = base_auc, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                width = 0.2, colour = "grey40") +
  geom_point(aes(fill = kind), shape = 21, size = 3.5, colour = "black") +
  scale_fill_manual(values = c("Single" = pal[4], "Composite" = pal[1])) +
  labs(x = "Area under the ROC curve (95% CI)", y = NULL, fill = NULL) +
  my_theme +
  theme(legend.position = "top")

print(fig1)                                   # show on screen
pdf("figures/Fig1_top_composites.pdf", width = 6.9, height = 4.6)
print(fig1)                                   # write to PDF
dev.off()


# ----------------------------------------------------------------------
# Step 5: Does the composite beat its own two components?
# ----------------------------------------------------------------------
# Paired DeLong test comparing the composite with MPV and with PDW.
# compare_auc() automatically orients each score in its better direction.
winner <- pairs[[best_name]]

cmp_mpv <- compare_auc(winner, cbc$MPV, y, labels = c(best_expr, "MPV"))
cmp_pdw <- compare_auc(winner, cbc$PDW, y, labels = c(best_expr, "PDW"))

cmp <- rbind(cmp_mpv, cmp_pdw)
cmp[, c("comparison", "auc_a", "auc_b", "delta", "ci_low", "ci_high", "p.value")]


# ----------------------------------------------------------------------
# Step 6: ROC curves and distributions
# ----------------------------------------------------------------------
# ---- Figure 2: ROC curves, composite vs. its two components ----
roc_input <- data.frame(`MPV / PDW`     = winner,
                        MPV             = cbc$MPV,
                        `PDW, reversed` = -cbc$PDW,   # PDW is lower in patients
                        check.names = FALSE)

fig2 <- plot_roc(roc_input, y, candidates = names(roc_input),
                 legend = "right", palette = pal[1:3], theme = my_theme)

print(fig2)
pdf("figures/Fig2_ROC.pdf", width = 8.2, height = 4.9)
print(fig2)
dev.off()

# ---- Figure 3: distribution in controls vs. patients ----
parents_fig <- data.frame(MPV         = cbc$MPV,
                          PDW         = cbc$PDW,
                          `MPV / PDW` = winner,
                          check.names = FALSE)

fig3 <- plot_compare(parents_fig, utuc_plasma$cohort,
                     candidates = names(parents_fig), method = "violin",
                     palette = pal[1:2], ylab = NULL, theme = my_theme)

print(fig3)
pdf("figures/Fig3_distributions.pdf", width = 8.2, height = 3.6)
print(fig3)
dev.off()


# ----------------------------------------------------------------------
# Step 7: Optimal cut point, sensitivity and specificity
# ----------------------------------------------------------------------
# n_perm = 999: a permutation test corrects for the fact that the cut
# point was chosen to maximise the Youden index.
acc <- cutoff_diagnosis(parents_fig, y, n_perm = 999L, seed = 1)

acc[, c("name", "cutoff", "direction", "sensitivity", "specificity", "auc",
        "p.value", "p.perm")]

# Classify everybody with the Youden-optimal cut points
cm_cut  <- acc[match(c("MPV / PDW", "PDW"), acc$name), ]
cm_pred <- apply_cutoff(parents_fig, cm_cut)

# ---- Figure 4: confusion matrices at the optimal cut point ----
fig4 <- plot_confusion(y, cm_pred, labels = c("Control", "UTUC"),
                       theme = my_theme)

print(fig4)
pdf("figures/Fig4_confusion_matrix.pdf", width = 7.4, height = 3.5)
print(fig4)
dev.off()


# ----------------------------------------------------------------------
# Step 8: Adjust for age and sex (logistic regression)
# ----------------------------------------------------------------------
diag_dat <- data.frame(y         = y,
                       composite = as.numeric(scale(winner)),  # per 1 SD
                       age       = utuc_plasma$age,
                       sex       = factor(utuc_plasma$sex))

fit_diag <- glm(y ~ composite + age + sex, family = binomial, data = diag_dat)
summary(fit_diag)

# Odds ratios with 95% confidence intervals
b  <- summary(fit_diag)$coefficients
or_tab <- data.frame(
  name     = c("MPV / PDW, per SD", "Age, per year", "Male sex"),
  estimate = exp(b[-1, 1]),
  low      = exp(b[-1, 1] - 1.96 * b[-1, 2]),
  high     = exp(b[-1, 1] + 1.96 * b[-1, 2]),
  p        = b[-1, 4]
)
or_tab

# ---- Figure 5: forest plot of adjusted odds ratios ----
fig5 <- plot_forest(or_tab, show_p = TRUE, xlab = "Odds ratio (95% CI)",
                    theme = my_theme)

print(fig5)
pdf("figures/Fig5_forest_odds_ratio.pdf", width = 6.2, height = 2.9)
print(fig5)
dev.off()


# ----------------------------------------------------------------------
# Step 9: Is the best composite just luck of the search?
# ----------------------------------------------------------------------
# We picked the largest AUC out of thousands of candidates, so it is
# biased upwards. Two checks:

# (9a) Cross-validation: repeat the ranking inside each fold
cv <- validate_derived(cbc, y, arity = 2L, ops = "advanced", top_n = 3L,
                       folds = 5L, repeats = 1L, seed = 20261016,
                       verbose = FALSE)
cv$candidates
cv$nested            # nested AUC: the number to report
cv$selection_bias    # bias caused by selecting the winner

# (9b) Permutation test: shuffle the labels 500 times and see how high
#      the best AUC gets by chance alone
perm <- perm_test_derived(pairs, y, n_perm = 500, seed = 20261016)
perm


# ----------------------------------------------------------------------
# Step 10: A common trap - uneven missing data
# ----------------------------------------------------------------------
# Biochemistry tests (e.g. total protein) were done almost only in
# patients. Screening them can "discover" a strong index that actually
# compares patients with just 2 controls.
# Fix: min_coverage = 0.9 keeps only candidates that at least 90% of the
# samples can compute.
ALL <- names(utuc_plasma)[sapply(utuc_plasma, is.numeric)]
ALL <- setdiff(ALL, c("group", "age", "smoking", "drinking", "os_months",
                      "os_event", "pfs_months", "pfs_event", "size_cm"))
wide_panel <- as.data.frame(utuc_plasma[, ALL])

# Without the restriction
wide_all    <- derive_candidates(wide_panel, arity = 2L, ops = "advanced",
                                 verbose = FALSE)
wide_ranked <- rank_derived(wide_all, y)
head(wide_ranked[, c("expr", "auc", "n_used", "n_control", "coverage")], 4)
# Look at n_control: the top candidate used very few controls!

# With the restriction
guarded        <- derive_candidates(wide_panel, arity = 2L, ops = "advanced",
                                    min_coverage = 0.9, verbose = FALSE)
guarded_ranked <- rank_derived(guarded, y)
head(guarded_ranked[, c("expr", "auc", "n_used", "n_control", "coverage")], 4)


# ----------------------------------------------------------------------
# Step 11: Prognosis - progression-free survival (PFS)
# ----------------------------------------------------------------------
# Only the 352 patients have follow-up data.
case <- utuc_plasma[utuc_plasma$group == 1, ]

pfs_time  <- case$pfs_months
pfs_event <- as.integer(case$pfs_event)     # 1 = progressed, 0 = censored
case_cbc  <- as.data.frame(case[, CBC])

case_pairs <- derive_candidates(case_cbc, arity = 2L, ops = "advanced",
                                verbose = FALSE)

# Univariable Cox regression for every candidate, ranked by p-value
prog <- cox_derived(case_pairs, pfs_time, pfs_event, progress = FALSE)
head(prog[, c("expr", "hr", "p.adjust", "c_index", "gain")], 5)

# Maximally selected cut points for the two best candidates
# (permutation-corrected p-value)
cut <- cutoff_survival(case_pairs, pfs_time, pfs_event,
                       candidates = prog$name[1:2], n_perm = 999, seed = 1)
cut[, c("name", "cutoff", "direction", "hr", "hr_low", "hr_high",
        "p.value", "p.perm")]

# Combine the two cut points into a risk score: low / intermediate / high
score  <- combine_score(case_pairs, cut)
strata <- group_survival(pfs_time, pfs_event, score$score)
strata$groups      # group sizes and events
strata$logrank     # log-rank test across the three groups

# ---- Figure 6: Kaplan-Meier curves by risk group ----
risk_grp <- factor(score$score, levels = 0:2,
                   labels = c("Low risk", "Intermediate risk", "High risk"))

fig6 <- plot_km(pfs_time, pfs_event, risk_grp, risk_table = TRUE,
                xlab = "Months", ylab = "Progression-free survival",
                palette = pal[1:3], theme = my_theme)

print(fig6)
pdf("figures/Fig6_Kaplan_Meier.pdf", width = 6.6, height = 5.6)
print(fig6)
dev.off()


# ----------------------------------------------------------------------
# Step 12: Does the composite add to stage, grade and age?
# ----------------------------------------------------------------------
advanced_stage <- as.integer(case$T_cat %in% c("T3", "T4") |
                               case$N_cat %in% c("N1", "N2") |
                               case$M_cat == "M1")
advanced_stage[is.na(advanced_stage)] <- 0L

covariates <- data.frame(advanced_stage = advanced_stage,
                         high_grade     = as.integer(case$grade == "High"),
                         age            = case$age)

composite_z <- as.numeric(scale(as.numeric(case_pairs[[prog$name[1]]])))

# Model A: clinical variables only
fit_a <- coxph(Surv(pfs_time, pfs_event) ~ advanced_stage + high_grade + age,
               data = covariates)

# Model B: clinical variables + composite
dat_b <- cbind(covariates, composite = composite_z)
fit_b <- coxph(Surv(pfs_time, pfs_event) ~ advanced_stage + high_grade + age + composite,
               data = dat_b)

# C-index (higher is better): how much does the composite add?
c_a <- summary(fit_a)$concordance[1]
c_b <- summary(fit_b)$concordance[1]
cat("C-index, clinical variables only:", round(c_a, 3), "\n")
cat("C-index, plus composite:         ", round(c_b, 3), "\n")
cat("Increase:                        ", round(c_b - c_a, 3), "\n")

summary(fit_b)   # hazard ratio and p-value of the composite

# ---- Figure 7: hazard ratios, unadjusted and adjusted ----
# Give the covariates and the two composites readable labels
cox_label <- c(advanced_stage = "Advanced stage",
               high_grade     = "High grade",
               age            = "Age, per year")
cox_label[prog$name[1]] <- "Top composite, per SD"
cox_label[prog$name[2]] <- "Second composite, per SD"

ct <- cox_table(case_pairs, pfs_time, pfs_event,
                covariates = covariates,
                candidates = prog$name[1:2],
                label = cox_label)

fig7 <- plot_forest(ct, show_p = TRUE, theme = my_theme)

print(fig7)
pdf("figures/Fig7_forest_hazard_ratio.pdf", width = 7.5, height = 3.8)
print(fig7)
dev.off()


# ----------------------------------------------------------------------
# Step 13: Calibration and decision curve (out-of-sample)
# ----------------------------------------------------------------------
# Fit the diagnostic model on two thirds of the samples and
# evaluate it on the remaining third.
hold  <- sample(1:nrow(cbc), size = round(nrow(cbc) / 3))   # test set
train <- setdiff(1:nrow(cbc), hold)                          # training set

composite_all <- pairs[[best_name]]
centre <- mean(composite_all[train])
spread <- sd(composite_all[train])

z_train <- (composite_all[train] - centre) / spread
fit     <- glm(y[train] ~ z_train, family = binomial)

# Predicted risk for the test set
z_test <- (composite_all[hold] - centre) / spread
pred   <- plogis(coef(fit)[1] + coef(fit)[2] * z_test)
pred   <- as.numeric(pred)

# ---- Figure 8: calibration plot ----
fig8 <- plot_calibration(pred, y[hold], n_bins = 5L, theme = my_theme)

print(fig8)
pdf("figures/Fig8_calibration.pdf", width = 5.5, height = 5)
print(fig8)
dev.off()

# ---- Figure 9: decision curve analysis ----
fig9 <- plot_dca(pred, y[hold],
                 palette = c(Model = pal[4], `Treat all` = pal[3],
                             `Treat none` = pal[1]),
                 theme = my_theme)

print(fig9)
pdf("figures/Fig9_decision_curve.pdf", width = 6, height = 4.5)
print(fig9)
dev.off()


# ======================================================================
# Summary
# ======================================================================
# 1. The composite MPV / PDW has a clearly higher AUC than any single
#    blood-count measurement, and beats both of its components.
# 2. Cross-validation and the permutation test show that this is not
#    just luck of the search.
# 3. Uneven missing data can create a fake "best index"; use
#    min_coverage to guard against it.
# 4. For prognosis the composite adds only a little to clinical stage,
#    a much smaller effect than for diagnosis.
# 5. There is no independent validation cohort in these data, so the
#    findings need prospective confirmation.
#
# All figures are in the "figures/" folder (PDF, vector format).
