# ======================================================================
# Composite blood-count indices in upper tract urothelial carcinoma
# ======================================================================

# ---- setup -------------------------------------------------------
set.seed(20261016)
library(icarecandidate)

## The example begins by reading the published supplementary table, which
## ships with the package in inst/extdata. Everything after that first section
## runs the same either way, so the document still builds on a machine without
## readxl, from the compiled copy of the same frame.
have_readxl <- requireNamespace("readxl", quietly = TRUE)

# ## A note for 1.0.5

# This worked example was rebuilt with 1.0.5. Two changes to the **generation**
# step alter any number produced by 1.0.4 and must be stated in a manuscript.

# First, every `ops` preset now enumerates all distinct argument-role
# assignments for triple operators. Before 1.0.5 only `ops = "all"` did so,
# which silently dropped shapes such as `A x C / B` and made the winner depend
# on the column order of the input; the default triple candidate count on this
# cohort therefore rises from 241 to 549 (580 planned; `ops = "all"` gives
# 1025, `ops = "scale_free"` gives 327). Second, `power` (`A ^ B`) is no longer in
# the default screen, because its ordering changes with the unit of `A`. For a
# cohort that mixes 10^9/L counts, fL volumes and percentages, the defensible
# screening choice is `ops = "scale_free"`; `derive_ops()$scale_invariant` shows
# which operators satisfy that requirement. The additive geometries remain
# available but their winner is unit-dependent -- a limitation of any
# closed-form catalogue, not something this package can fix internally.

# Finally, the DeLong intervals printed in the leaderboard below are
# **single-candidate** intervals. They are not selection-corrected intervals
# for the winning maximum: on pure-noise cohorts the winner's lower limit
# excludes 0.5 about 96% of the time. Quote `validate_derived()`'s nested AUC
# as the estimate, `perm_test_derived()`'s global p-value as the evidence
# against the null, and treat the intervals as descriptive only. The README
# table "Still open: read these before quoting a number" lists the mature
# packages to use for the remaining limitations (auto orientation, cut points,
# splines, DCA, calibration, prognostic validation).

# ## What this example is for

# The package's other vignette derives composites from three simulated
# variables. That is enough to show the machinery and not enough to show whether
# the machinery is worth using, because a simulation built around a ratio will
# always find that ratio.

# This example runs the whole workflow on a real cohort: 591 plasma samples from
# a proteogenomic study of upper tract urothelial carcinoma (UTUC, PMID
# 37633276), of which 239 are healthy controls and 352 are patients. It asks the
# question the package exists to answer -- **does a combination of routine
# measurements out-perform every single measurement on its own?** -- and it
# reports the answer including the parts of it that are "not by much" and "yes,
# but that one is an artefact".

# The order of the sections is the order of the argument, and it is the order
# the package exists to support:

# 1. **Build the candidates.** Every pair and triple of the 23 blood counts
#    through a catalogue of closed-form operators -- and count the search space
#    before paying for it.
# 2. **Find the best one.** Rank by AUC, and read the gain against the best
#    single measurement rather than against chance.
# 3. **Compare it with the two measurements it came from.** A paired DeLong test
#    for a diagnostic outcome; for a prognostic one, a log-rank comparison at
#    each candidate's own cut point, and a time-dependent AUC at a named
#    horizon.
# 4. **Evaluate it as a test.** Cut point, sensitivity and specificity with
#    intervals, the confusion matrix behind them, and how stable the cut point
#    is under resampling.
# 5. **Adjust for what is already recorded.** Age and sex for diagnosis, stage
#    and grade for prognosis, so that the claim is not just a proxy for the
#    obvious.
# 6. **Say what it is worth.** Including the part of the headline number that
#    came from having looked at three thousand candidates, and the part that
#    came from the cohort.

# It starts from the published supplementary table rather than from a prepared
# data frame, because the numbers below are only worth reading if a reader can
# get back to the source. The `Table S1B` sheet of that workbook is shipped with
# the package as `inst/extdata/PMID37633276_TableS1B.xlsx` -- copied out at the
# level of the file's own cell records, so it reads back values-for-values and
# type-for-type from the published file -- and
# `data-raw/make-utuc-plasma.R` is the script that turns it into the compiled
# `utuc_plasma` object; the section after this one does the same work in the
# open, and ends by checking that the two agree. Only that sheet and the
# `Description` sheet that indexes it travel with the package: the rest of the
# supplement is a 47 Mb proteomics expression matrix that nothing here reads.

# ## From the published table to an analysis frame

# ---- ingest ------------------------------------------------------
wb <- system.file("extdata", "PMID37633276_TableS1B.xlsx",
                  package = "icarecandidate")
S1B <- readxl::read_excel(wb, sheet = "Table S1B")

dim(S1B)
table(S1B[["Sample type"]])

# Two of the four sample types belong to a plasma cohort. The ten
# `Normal-tissue` samples are a different specimen altogether, and the ten
# `UTUC-plasma/Tissue` samples are tissue from patients who also contribute a
# plasma sample -- keeping them would count those patients twice and mix an assay
# of tissue into a panel of blood counts. The 591 rows that remain are the ones
# the rest of this document uses.

# ---- ingest-filter -----------------------------------------------
plasma <- S1B[S1B[["Sample type"]] %in% c("Normal-plasma", "UTUC-plasma"), ]
dim(plasma)

# The 52 laboratory columns carry their full labels in the workbook and one
# short name each in the package. The mapping is the whole of the transformation
# that touches the measurements, so it is worth having in front of you:

# ---- ingest-labels -----------------------------------------------
LABELS <- c(
  WBC = "White blood cell count", LYM_pct = "Lymphocytes%",
  MONO_pct = "Monocytes%", NEU_pct = "Neutrophilic granulocyte%",
  EOS_pct = "Eosinophil%", BASO_pct = "Basophil%",
  LYM = "Lymphocytes count", MONO = "Monocytes count",
  NEU = "Neutrophilic granulocyte count", EOS = "Eosinophil count",
  BASO = "Basophil count",
  RBC = "Red blood cell count", HGB = "Hemoglobin", HCT = "Hematocrit",
  MCV = "Mean red blood cell volume", MCH = "Mean cell hemoglobin",
  MCHC = "Mean corpuscular hemoglobin concentration",
  RDW_CV = "Red blood cell distribution width CV",
  RDW_SD = "Red blood cell distribution width SD",
  PLT = "Platelet count", MPV = "Mean platelet volume", PCT = "PCT",
  PDW = "Platelet volume distribution width",
  ALP = "Alkaline phosphatase", ALT = "Alanine aminotransferase",
  AST = "Aspartate aminotransferase", AST_iso = "Isoenzyme of millet grass",
  LDH = "Lactate dehydrogenase", GGT = "Glutamyl transpeptidase",
  TP = "Total serum protein", ALB = "Albumin", GLOB = "Globulin",
  A_G_ratio = "Albumin/Globulin", PA = "Prealbumin", Urea = "Urea",
  CREA = "Crea", UA = "Uricemia", Ca = "Ca", P = "P", Mg = "Mg", K = "K",
  Na = "Na", Cl = "CL", CRP = "C-Reactive protein", CO2 = "Total CO2",
  TBIL = "Total bilirubin", DBIL = "Direct bilirubin",
  PT = "Prothrombin time", FIB = "Fibrinogen",
  APTT = "Activated partial thromboplatin time", TT = "Thrombin time",
  INR = "Prothrombin Time Intertional Normalized Ratio"
)
length(LABELS)

# Building the frame is then mechanical. Two details are worth pausing over.
# `Morphology` is spelled with U+2212 MINUS SIGN in the workbook, which is not
# the ASCII hyphen; left alone it becomes a third, invisible category. And
# "Combined days to last followup or death" is a single column covering both
# censoring and the event, which is what a survival time is -- the separate
# "Days to last followup" and "Days until death" columns are the same
# information split in two.

# ---- ingest-frame ------------------------------------------------
clean_text <- function(z) gsub("\u2212", "-", as.character(z))
as_num <- function(z) suppressWarnings(as.numeric(clean_text(z)))

utuc_plasma <- data.frame(
  id        = clean_text(plasma[["Case ID"]]),
  cohort    = factor(ifelse(plasma[["Sample type"]] == "UTUC-plasma",
                            "UTUC", "Control"), levels = c("Control", "UTUC")),
  group     = as.integer(plasma[["Sample type"]] == "UTUC-plasma"),
  plasma_id = clean_text(plasma[["Plasma proteome ID"]]),
  age       = as_num(plasma[["Age at diagnosis"]]),
  sex       = factor(clean_text(plasma[["Gender"]])),
  smoking   = as_num(plasma[["Tobacco smoking history"]]),
  drinking  = as_num(plasma[["Drinking history"]]),
  os_months = as_num(plasma[["Combined days to last followup or death"]]),
  os_event  = as.integer(clean_text(plasma[["Vital status"]]) == "Dead"),
  pfs_months = as_num(plasma[["Progressive-free survival_Months"]]),
  pfs_event  = as.integer(substr(clean_text(
    plasma[["Progressive-free survival_Status"]]), 1L, 1L) == "1"),
  location   = factor(clean_text(plasma[["Tumor location"]])),
  size_cm    = as_num(plasma[["Tumor size (cm)"]]),
  T_cat      = factor(clean_text(plasma[["T-category"]])),
  N_cat      = factor(clean_text(plasma[["Lymph node involvement"]])),
  M_cat      = factor(clean_text(plasma[["Distant metastasis"]])),
  tnm_stage  = factor(clean_text(plasma[["TNM Stage"]])),
  grade      = factor(clean_text(plasma[["Grade"]])),
  morphology = factor(clean_text(plasma[["Morphology"]])),
  stringsAsFactors = FALSE
)
for (nm in names(LABELS)) {
  utuc_plasma[[nm]] <- as_num(plasma[[LABELS[[nm]]]])
}
utuc_plasma <- utuc_plasma[, c(names(utuc_plasma)[1:20], names(LABELS))]
rownames(utuc_plasma) <- NULL
dim(utuc_plasma)

# ---- ingest-check ------------------------------------------------
## the frame the package ships, loaded into its own environment so that the
## one just built stays where it is
shipped <- new.env()
data(utuc_plasma, package = "icarecandidate", envir = shipped)

identical(utuc_plasma, shipped$utuc_plasma)

# The frame read from the workbook and the frame the package ships are the same
# object, which is the statement this example is built to be able to make. The
# test suite makes the same comparison, so the two cannot drift apart.

# ## One house style

# Figures are drawn in the BrBG palette on a Prism-style theme, and tables go
# through `knitr::kable()` so they print with booktabs rules; both are defined
# once here. `plot_*()` takes a `palette` and a `theme` argument precisely so
# that this can be two small functions rather than twenty call-site arguments.

# ---- style -------------------------------------------------------
library(ggplot2)
library(ggprism)

## BrBG is a diverging palette -- brown, then blue-green, with a near-white
## middle. The two near-white entries are dropped: a category painted the
## colour of the page reads as a missing value.
PAL_BRBG <- RColorBrewer::brewer.pal(11, "Set3")[-c(5L, 6L)]

pal_brbg <- function(n) {
  if (n <= 1L) return('#8dd3c7')
  if (n == 2L) return(c('#8dd3c7', '#bebada'))
  if (n == 3L) return(c('#8dd3c7','#ffffb3','#bebada'))
  grDevices::colorRampPalette(PAL_BRBG)(n)
}

theme_icare <- function(base_size = 12) {
  ggprism::theme_prism(base_size = base_size, base_fontface = "plain",
                       base_line_size = 0.45, base_rect_size = 0.45)
}

## Every table in the document is printed through this, so the rules come out
## booktabs-style and the captions sit above the table where a journal puts
## them.
show_tab <- function(d, caption = NULL, row_names = FALSE) {
  knitr::kable(d, caption = caption, row.names = row_names,
               format.args = list(scientific = FALSE))
}

## The area under the ROC curve, written out once so that every number in
## this document comes from the same function.
auc_1 <- function(score, outcome) {
  keep <- is.finite(score)
  n1 <- sum(outcome[keep] == 1L); n0 <- sum(outcome[keep] == 0L)
  (sum(rank(score[keep])[outcome[keep] == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## A screen writes its candidates out in full: "(MPV - PDW) / sqrt(MPV^2 +
## PDW^2)" is thirty characters, and ten of those down a y axis leave no room
## for the panel they are labelling. This compacts the only operator whose
## rendering is long, and leaves the rest as the arithmetic spells it, so the
## figure can stay readable and the caption can carry the definition.
short_expr <- function(x) {
  x <- gsub("_pct", "%", x, fixed = TRUE)
  x <- gsub("RDW_SD", "RDW-SD", x, fixed = TRUE)
  x <- gsub("RDW_CV", "RDW-CV", x, fixed = TRUE)
  ang <- "^\\(([^ ]+) - ([^)]+)\\) / sqrt\\(([^ ]+)\\^2 \\+ ([^)]+)\\^2\\)$"
  vapply(x, function(s) {
    m <- regmatches(s, regexec(ang, s))[[1L]]
    if (length(m) == 5L && identical(m[[2L]], m[[4L]]) &&
        identical(m[[3L]], m[[5L]])) {
      sprintf("ang(%s, %s)", m[[2L]], m[[3L]])
    } else {
      s
    }
  }, character(1), USE.NAMES = FALSE)
}

## An axis should be set by the data. A fixed 0.82-0.94 axis around estimates
## that live between 0.843 and 0.916 spends a third of the panel on nothing,
## which is what "not adaptive" looks like. `dot_axis()` starts from the
## observed interval, rounds its ends outwards to the nearest tick on a regular
## grid, and reserves 8% of the span on the right for the printed values. An
## axis that begins on an unlabelled edge reads as truncated at an arbitrary
## place, which is why the rounding is outwards rather than to the data.
dot_axis <- function(low, high, strip = 0.08, step = 0.05) {
  rng  <- range(c(low, high), na.rm = TRUE)
  span <- diff(rng)
  if (!is.finite(span) || span <= 0) span <- step
  brk  <- seq(floor(rng[1L] / step) * step, ceiling(rng[2L] / step) * step,
              by = step)
  lim  <- c(min(brk), max(rng[2L], max(brk)) + strip * span)
  list(lim = lim, breaks = brk[brk >= lim[1L] & brk <= lim[2L]], span = span)
}

## A signed number for running text. Values that round to zero print as
## "0.000" rather than "-0.000", which would read as a defect.
sign3 <- function(x) {
  ifelse(abs(x) < 5e-4, "0.000", sprintf("%+.3f", x))
}

# ---- data --------------------------------------------------------
## `utuc_plasma` was built from the workbook above; on a machine without
## readxl it comes from the compiled copy instead, which is the same object.
if (!exists("utuc_plasma", inherits = FALSE)) data(utuc_plasma)

## The 23 blood-count measurements. These come off one analyser from one tube
## of EDTA blood, and they are what the published inflammation indices are
## built from.
CBC <- c("WBC", "LYM_pct", "MONO_pct", "NEU_pct", "EOS_pct", "BASO_pct",
         "LYM", "MONO", "NEU", "EOS", "BASO",
         "RBC", "HGB", "HCT", "MCV", "MCH", "MCHC", "RDW_CV", "RDW_SD",
         "PLT", "MPV", "PCT", "PDW")

y    <- utuc_plasma$group
cbc  <- as.data.frame(utuc_plasma[, CBC])
case <- utuc_plasma[utuc_plasma$group == 1L, ]
n_ctrl <- sum(y == 0L); n_case <- sum(y == 1L)

# ## The cohort

# ---- table1 ------------------------------------------------------
clinical <- data.frame(
  cohort    = utuc_plasma$cohort,
  age       = utuc_plasma$age,
  sex       = utuc_plasma$sex,
  smoking   = factor(ifelse(utuc_plasma$smoking == 1L, "Yes", "No")),
  MPV       = utuc_plasma$MPV,
  PDW       = utuc_plasma$PDW,
  `MPV / PDW` = utuc_plasma$MPV / utuc_plasma$PDW,
  check.names = FALSE
)
table_one(clinical, group = "cohort") |>
  show_tab(caption = "Baseline characteristics of the two arms. Continuous
variables are median (IQR); the p-value is from the rank test.")

# The two arms differ in age and in the platelet indices, and PDW is the
# striking one: a median of `r median(utuc_plasma$PDW[y == 0L])` in controls
# against `r median(utuc_plasma$PDW[y == 1L])` in patients.

# Completeness is not uniform across the panel, and that fact shapes everything
# below. It is worth stating exactly:

# ---- completeness ------------------------------------------------
panel <- utuc_plasma[, names(LABELS)]
missing <- is.na(panel)
complete <- names(panel)[colSums(missing) == 0L]

gaps <- data.frame(
  measurement = names(panel),
  in_controls = colSums(missing[y == 0L, ]),
  in_patients = colSums(missing[y == 1L, ])
)
gaps <- gaps[gaps$in_controls + gaps$in_patients > 0L, ]
patterns <- do.call(rbind, lapply(
  split(gaps, list(gaps$in_controls, gaps$in_patients), drop = TRUE),
  function(z) data.frame(
    missing_in_controls = z$in_controls[1L],
    missing_in_patients = z$in_patients[1L],
    n                   = nrow(z),
    measurements        = paste(z$measurement, collapse = ", ")
  )))
rownames(patterns) <- NULL
n_complete <- length(complete)
patterns |>
  show_tab(caption = "Missingness patterns in the 52-measurement panel,
grouped by the number of samples missing the measurement in each arm.")

# `r n_complete` of the 52 measurements are present for all 591 samples.
# Twenty-three of them are the blood counts -- the differential as a count and as
# a percentage, the red-cell indices and the platelet indices -- and they come
# off one analyser from one tube of EDTA blood for every sample in both arms.
# That is the panel this example screens, and the reason is that it is one
# measurement occasion rather than twenty-three measurements: a difference
# between the arms in it cannot easily be a difference in how the two arms were
# worked up. The other three complete measurements are ALP, ALT and AST, which
# come from a serum chemistry tube; they are left out of the headline panel and
# appear in the wide-panel screen further down.

# The remaining `r 52L - n_complete` are incomplete, and the `in_controls`
# column is the one to read. It does not hold one number; it holds three, and
# all three are large. Fifteen assays were never run on a control at all, four
# were run on `r 239L - 237L` of the 239, and the six that are best covered still
# lack a value in 172 of them. **No measurement in the biochemistry half of the
# panel is close to complete in the control arm.** That is a property of the
# study design rather than a data-entry fault -- a biochemistry panel is ordered
# when there is a clinical reason to order one, and healthy volunteers had no
# such reason -- and it has an arithmetic consequence that the next few sections
# have to handle: a composite built from total serum protein is defined on 354
# samples, 352 of which are patients, so any AUC computed from it is a comparison
# between 352 patients and 2 controls. Near 1, by construction, and saying
# nothing.

# It is worth noticing that the least dramatic of those three numbers is the
# dangerous one. 172 of 239 controls missing leaves 67 controls with a value,
# which is enough to compute a standard error and not enough to stand for a
# cohort, and a screen has no way to tell the difference between a comparison
# between two arms and a comparison between one arm and a corner of the other.

# ## The search space

# Before building anything it is worth asking how big the search is, because that
# number is the price of the whole exercise: every candidate added is another
# test in the multiplicity correction. `derive_plan()` answers it by enumerating
# the candidates without computing them.

# ---- plan --------------------------------------------------------
plan <- derive_plan(cbc, arity = 2L, ops = "advanced")
design <- attr(plan, "design")
data.frame(indicators = design$n_indicators,
           pairs      = design$n_combinations,
           operators  = design$n_operators,
           candidates = design$n_candidates,
           megabytes  = round(design$bytes / 1024^2, 1))
show_tab(data.frame(indicators = design$n_indicators,
                    pairs      = design$n_combinations,
                    operators  = design$n_operators,
                    candidates = design$n_candidates,
                    megabytes  = round(design$bytes / 1024^2, 1)),
         caption = "Size of the pair-level search space over the 23 blood
counts, before a single candidate is computed.")
show_tab(utils::head(plan[, c("name", "expr", "term")], 4),
         caption = "The first four rows of the plan: the candidate, its
provenance, and the model-formula term it becomes.")

# The `term` column is the candidate as a vectorised R expression, so the same
# arithmetic that a screen ranks can be handed to `stats::lm()` or
# `survival::coxph()` without being retyped. `derive_plan()` is also the cheapest
# way to check that a composite you have in mind is in the search space at all.
# `SII` -- the systemic immune-inflammation index, `PLT x NEU / LYM` -- is the
# best-known composite built from routine blood counts, and it is worth looking
# for by name rather than assuming:

# ---- plan-lookup -------------------------------------------------
## `SII` is a triple, so the check is run at arity 3 on the three indicators
## it uses; searching the pair-level plan above for it would find nothing.
sii <- derive_plan(as.data.frame(utuc_plasma[, c("LYM", "NEU", "PLT")]),
                   arity = 3L, ops = "all")
sii[sii$expr == "NEU x PLT / LYM", c("name", "expr", "term")] |>
  show_tab(caption = "The plan row that spells the systemic immune-inflammation index.")

# The row it returns spells the composite with the divisor first in sort order.
# That is the same arithmetic as `PLT x NEU / LYM`, but it is not the spelling
# the default enumeration produces, and why that is so is the subject of "The
# published indices are in the screen, and they lose" below.

# ---- derive ------------------------------------------------------
t0 <- Sys.time()
pairs   <- derive_candidates(cbc, arity = 2L, ops = "advanced", verbose = FALSE)
triples <- derive_candidates(cbc, arity = 3L, ops = "basic",    verbose = FALSE)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
n_pairs <- ncol(pairs); n_triples <- ncol(triples)

# `derive_candidates()` turns the 23 measurements into
# `r format(n_pairs, big.mark = ",")` pair composites and
# `r format(n_triples, big.mark = ",")` triple composites in
# `r round(secs, 1)` seconds. `ops = "advanced"` takes one representative of
# every distinct geometry; `ops = "all"` would multiply the count by the number
# of monotone rescalings, which a rank-based screen cannot see.

# Every candidate is a **closed form in the indicators of one sample**. Nothing
# is estimated from the cohort -- no centre, no spread, no coefficient -- so the
# same composite can be recomputed for a single new patient from that patient's
# own values, and the value a control receives does not depend on the 590
# samples that accompany it. That is a restriction the catalogue imposes on
# itself: forms that look attractive on paper but need the cohort to be defined
# (for instance `(A - mean A) x (B - mean B)`, the interaction term of a model
# formula) are simply not offered, because a cut point on such a composite would
# not survive the next cohort.

# The ledger is therefore a recipe rather than a description, and it can be
# handed to a new sample on its own:

# ---- replan ------------------------------------------------------
book     <- derive_book(pairs)
win_name <- book$name[book$expr == "MPV / PDW"]
one_row  <- utuc_plasma[7, c("MPV", "PDW")]
show_tab(data.frame(
  as_screened = pairs[[win_name]][7],
  as_rebuilt  = apply_derived(one_row, pairs, names = win_name)[[1L]],
  as_by_hand  = one_row$MPV / one_row$PDW
), caption = "The same composite computed three ways for one sample.")

# Three numbers, one value. `apply_derived()` reads the ledger of the screened
# object and nothing else -- the parents to fetch, the operator, the rescaling --
# so the arithmetic that produced a number during screening is the arithmetic a
# new patient's report would use. Had the winner needed a cohort mean or a fitted
# coefficient, this function could not exist, which is the point.

# The same principle settles a second question before the analysis rather than
# after it: **was this candidate computed on the cohort, or on part of it?**
# `derive_candidates(min_coverage = )` drops any candidate too few samples can
# compute, looking only at the missingness of the derived column and never at
# the outcome. On the 23 blood counts it removes nothing -- they are complete --
# but on a panel that is not uniformly observed it removes the candidates whose
# apparent performance is really a statement about which samples they happened
# to be defined on, and the section "Is the winner real?" shows what happens
# without it.

# ## Baseline: how well does one measurement do?

# Before a combination can be judged, the single measurements have to be ranked
# on the same statistic. The AUC is what `rank_derived()` screens on, so the two
# are directly comparable.

# ---- univariate --------------------------------------------------
single <- data.frame(
  measurement = CBC,
  auc = vapply(CBC, function(v) auc_1(as.numeric(utuc_plasma[[v]]), y),
               numeric(1))
)
## A measurement that runs low in the cases separates the groups just as
## sharply as one that runs high, because reversing a score maps A to 1 - A.
single$separation <- pmax(single$auc, 1 - single$auc)
single <- single[order(-single$separation), ]

base_auc    <- max(single$separation)
best_single <- single$measurement[1]
top_single  <- utils::head(single, 5)
top_single[, c("auc", "separation")] <- round(top_single[, c("auc", "separation")], 3)
show_tab(top_single, caption = "The five best single measurements, ranked by
separation -- the AUC after the score has been pointed in its better direction.")

# The best a single measurement can do is **`r round(base_auc, 3)`**, reached by
# `r best_single`. The median separation across the 23 is
# `r round(median(single$separation), 3)`, so most of the panel is close to
# useless on its own.

# The `separation` column matters twice over here. `PDW` alone has an AUC of
# `r round(single$auc[single$measurement == "PDW"], 3)` -- which sounds like no
# discrimination until you notice that it is the *lower* tail of the scale, so
# `1 - AUC` is `r round(single$separation[single$measurement == "PDW"], 3)`.
# The package uses the same convention when it computes `gain`, for a reason
# that becomes obvious in the next section.

# ## Derived against original

# ---- rank --------------------------------------------------------
ranked <- rank_derived(pairs, y)
top    <- utils::head(ranked, 10L)
gain   <- ranked$auc[1] - base_auc
n_beat <- sum(ranked$gain > 0, na.rm = TRUE)
n_hi   <- sum(ranked$auc > 0.9, na.rm = TRUE)

out <- top[, c("expr", "auc", "ci_low", "ci_high", "p.adjust", "gain")]
out$auc    <- round(out$auc, 3)
out$ci_low <- round(out$ci_low, 3)
out$ci_high <- round(out$ci_high, 3)
out$gain   <- round(out$gain, 3)
out$p.adjust <- format(out$p.adjust, digits = 2)
show_tab(out, caption = "The ten best pair composites by AUC, with the DeLong
interval, the BH-adjusted test against an AUC of 0.5, and the gain over the
best single measurement.")

# The best pair is `r top$expr[1]`, at an AUC of **`r round(ranked$auc[1], 3)`**
# against a single-measurement ceiling of `r round(base_auc, 3)`: a gain of
# **`r sprintf("%+.3f", gain)`**. The interval beside it is the DeLong interval
# for a single AUC -- the same variance components the paired test below uses, so
# the two cannot disagree about how precise the estimate is.

# One p-value in that table is not the one a reader wants. `p.adjust` tests each
# candidate against an AUC of 0.5, which is a low bar for a candidate that was
# only generated because one of its parents already clears it. The claim being
# made is that the composite beats each of the measurements it was built from,
# and that is a comparison of two AUCs estimated on the same 591 samples -- which
# is a proper test, and this is it:

# ---- compare-winner ----------------------------------------------
## `compare_auc()` orients each score so that it discriminates in the better
## direction, so nothing has to be negated by hand here. The ledger stores the
## parents as one collapsed string, so it is split back into names first.
win_book    <- derive_book(pairs)
win_parents <- strsplit(
  win_book$parents[[match(top$name[1], win_book$name)]],
  " + ", fixed = TRUE)[[1L]]
cmp <- do.call(rbind, lapply(win_parents, function(pp) {
  dir <- if (single$auc[single$measurement == pp] < 0.5)
    "reversed" else "as measured"
  compare_auc(pairs[[top$name[1]]], cbc[[pp]], y,
              labels = c(top$expr[1], sprintf("%s (%s)", pp, dir)))
}))
cmp_tab <- cmp[, c("comparison", "auc_a", "auc_b", "delta", "ci_low", "ci_high",
                   "p.value", "n_used", "n_case", "n_control")]
cmp_tab$p.value <- format(cmp_tab$p.value, digits = 2)
show_tab(cmp_tab, caption = "Paired DeLong comparison of the best composite
against each of the two measurements it was built from, all oriented to
discriminate in their better direction.")

# The interval on the difference is what makes this read differently from the
# two intervals side by side. `r top$expr[1]` and `r best_single` reversed share
# most of their ranking, so the variance of their *difference* is far smaller
# than the sum of their variances, and the gain is significant rather than
# merely suggestive. Both scores were reversed where necessary -- an indicator
# that runs low in the patients separates them just as sharply as one that runs
# high, and the comparison is between discrimination, not direction. The first
# row is the harder comparison, against the parent that was *not* the best single
# measurement; the second is the one the `gain` column already credits, and the
# two are reported side by side because beating only the weaker parent would be
# a much smaller claim.

# ---- fig-derived-vs-original -------------------------------------
# 图尺寸(inches): width=6.9, height=4.6
# 图注: AUC of the ten best pair composites against the best single measurement,
# with its 95% DeLong interval. The dashed line marks the best single
# measurement's AUC, so the length of each grey stick is the gain that the
# ranking column reports. Labels use the compact notation defined below the
# figure; the full expressions, with intervals, are the rows of the table
# above.
pdw_ci <- auc_ci(-cbc[[best_single]], y)
vs <- rbind(
  data.frame(label = sprintf("Best single (%s)", best_single),
             auc = base_auc, ci_low = pdw_ci$ci_low,
             ci_high = pdw_ci$ci_high, kind = "Single", stringsAsFactors = FALSE),
  data.frame(label = short_expr(top$expr), auc = top$auc,
             ci_low = top$ci_low, ci_high = top$ci_high, kind = "Composite",
             stringsAsFactors = FALSE)
)
vs$label <- factor(vs$label, levels = rev(vs$label))
ax <- dot_axis(vs$ci_low, vs$ci_high, strip = 0.09)

ggplot(vs, aes(x = auc, y = label)) +
  geom_segment(aes(x = base_auc, xend = auc, yend = label),
               linewidth = 0.5, colour = "grey86") +
  geom_vline(xintercept = base_auc, linetype = "dashed",
             colour = "grey30", linewidth = 0.4) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                width = 0.13, linewidth = 0.45, colour = "grey45") +
  geom_point(aes(colour = kind), size = 2.8) +
  geom_text(aes(x = ax$lim[2] - 0.01 * ax$span,
                label = sprintf("%.3f", auc)),
            hjust = 1, size = 2.7, colour = "grey15") +
  scale_colour_manual(values = c("Single" = "#8C510A",
                                 "Composite" = "#01665E")) +
  scale_x_continuous(limits = ax$lim, breaks = ax$breaks) +
  labs(x = "Area under the ROC curve (95% CI)", y = NULL, colour = NULL) +
  theme_icare(base_size = 11) +
  theme(legend.position = "top",
        axis.text.y = element_text(size = 9.2),
        panel.grid.major.y = element_blank())

# `ang(A, B)` is `(A - B) / sqrt(A^2 + B^2)`, the angular difference between two
# measurements; `A - B` and `A / B` are the difference and the ratio. The first
# row is the best single measurement, `PDW`, taken in the direction in which it
# separates these two arms -- low in the patients -- which is why its AUC is 0.843
# and not 0.157.

# The first two rows are not two findings. `ang(A, B)` is a strictly increasing
# function of `A / B` wherever both are positive, so the two candidates are the
# same ordering of the same patients and must receive the same AUC to every
# decimal place -- which they do. A screen that reports its top ten without
# noticing this has reported one candidate twice, and the figure is where that
# becomes visible: the two intervals are not merely overlapping, they are
# identical. The third row, `MPV - PDW`, is a different ordering and sits
# `r sprintf("%.3f", abs(top$auc[1] - top$auc[3]))` below it.

# So the answer to the motivating question is **yes**. But only
# `r n_beat` of the `r format(nrow(ranked), big.mark = ",")` candidates clear
# the baseline at all, and only `r n_hi` reach an AUC above 0.90. The search
# space is large and almost all of it is empty.

# ## Does a second-order form do any better?

# Every operator in the default screen is **first order** in each indicator it
# touches: sums, ratios, products, extrema, and a few non-monotone functions of
# `A - B`. `ops = "plus"` adds the ones that are **second order** -- `A^2 - B^2`,
# `A^2 / B`, `A^2 x B`, `A^2 / (B x C)`, `A^2 / (B + C)`, `A^2 x B / C`,
# `A x (B - C)` and the three-indicator contraharmonic mean. That list is the
# middle of a polynomial expansion: `A^2 x B` is what a model formula writes as
# `I(A^2):B`, and `A^2 x B / C` is the SII shape with one of its factors
# squared. None of them estimates anything from the cohort, so the only cost of
# trying them is a wider candidate count -- which `derive_plan()` will quote
# before you pay it.

# The fair test holds the parents fixed and changes only the operator class, so
# this one runs on the five indices the figures above singled out:

# ---- second-order ------------------------------------------------
STAR <- c("MPV", "PDW", "PLT", "RDW_SD", "HCT")
star <- as.data.frame(utuc_plasma[, STAR])
second_ops <- derive_ops(tier = "plus")$name

screen <- function(d) {
  b <- derive_book(d)
  data.frame(expr = b$expr, op = b$op,
             auc = vapply(d, function(z) {
               a <- auc_1(as.numeric(z), y); max(a, 1 - a)
             }, numeric(1)))
}
by_class <- function(arity) {
  f <- screen(derive_candidates(star, arity = arity, ops = "advanced",
                                verbose = FALSE))
  s <- screen(derive_candidates(star, arity = arity, ops = "plus",
                                verbose = FALSE))
  s <- s[s$op %in% second_ops, , drop = FALSE]
  list(first = f, second = s, best_first = max(f$auc),
       best_second = max(s$auc), n_beat = sum(s$auc > max(f$auc)))
}
cls2 <- by_class(2L)
cls3 <- by_class(3L)
win3 <- cls3$second[which.max(cls3$second$auc), ]

show_tab(data.frame(
  level                      = c("pairs", "triples"),
  first_order_candidates     = c(nrow(cls2$first), nrow(cls3$first)),
  best_first_order           = round(c(cls2$best_first, cls3$best_first), 4),
  second_order_candidates    = c(nrow(cls2$second), nrow(cls3$second)),
  best_second_order          = round(c(cls2$best_second, cls3$best_second), 4),
  second_order_wins          = c(cls2$n_beat, cls3$n_beat)
), caption = "Second-order forms against the first-order screen on the same
parents: how many candidates each class contributes, the best each reaches,
and how many second-order candidates beat the best first-order one.")

# At the pair level the answer is no. The `r nrow(cls2$second)` second-order
# pairs do not beat `r cls2$first$expr[which.max(cls2$first$auc)]` at
# `r round(cls2$best_first, 3)`; the best of them,
# `r cls2$second$expr[which.max(cls2$second$auc)]`, reaches only
# `r round(cls2$best_second, 3)`. At the triple level exactly
# `r cls3$n_beat` of `r nrow(cls3$second)` gets past it: `r win3$expr` at
# **`r round(win3$auc, 3)`**, against `r round(cls3$best_first, 3)` for the best
# first-order triple built from the same three measurements. Squaring one of
# them is worth `r sprintf("%+.3f", win3$auc - cls3$best_first)`.

# That is the honest size of the effect, and it is why `"plus"` is not the
# default. One candidate in `r nrow(cls3$second)` earns its place here, and it
# earns it by three thousandths of an AUC point, while the multiplicity cost of
# having looked at all of them is paid in full.

# ## The published indices are in the screen, and they lose

# The indices clinicians already use are ordinary members of this search space,
# so they can be located in the ranking rather than computed separately. This is
# the check that the catalogue is not missing something the literature already
# relies on.

# ---- presets -----------------------------------------------------
preset_expr <- c(NLR = "NEU / LYM", PLR = "PLT / LYM", LMR = "LYM / MONO",
                 MLR = "MONO / LYM", NPR = "NEU / PLT", ELR = "EOS / LYM",
                 BLR = "BASO / LYM")
book <- derive_book(pairs)
preset_tab <- do.call(rbind, lapply(names(preset_expr), function(nm) {
  ## `book` rows follow derivation order; `ranked` is sorted by AUC, so the
  ## candidate has to be looked up by name, never by position.
  j  <- which(book$expr == preset_expr[[nm]])
  jj <- match(book$name[j], ranked$name)
  data.frame(index = nm, expr = preset_expr[[nm]], auc = ranked$auc[jj],
             rank = jj, gain = ranked$gain[jj])
}))
preset_tab$auc  <- round(preset_tab$auc, 3)
preset_tab$gain <- round(preset_tab$gain, 3)
show_tab(preset_tab, caption = "The published inflammation indices located
inside the pair screen: their AUC, their rank among all candidates, and the
gain over the best single measurement.")

# The best of them, `MLR`, reaches an AUC of `r max(preset_tab$auc)` -- rank
# `r min(preset_tab$rank)` out of `r format(nrow(ranked), big.mark = ",")`, well
# above chance but far behind the `r round(ranked$auc[1], 3)` of the best
# composite. The table also audits itself: `LMR` and `MLR` are reciprocals of
# each other, and their AUCs sum to one
# (`r preset_tab$auc[preset_tab$index == "LMR"]` and
# `r preset_tab$auc[preset_tab$index == "MLR"]`), exactly as they must, which is
# reassurance that the screen is ranking the quantity it claims to rank.

# Those numbers are in line with what the literature reports for NLR in upper
# tract disease, which is worth checking rather than assuming. A 140-patient
# nephroureterectomy series found an AUC of 0.759 (95% CI 0.671-0.846) for
# recurrence at a cut point of 2.2 (Song et al., *OncoTargets Ther*
# 2016;9:1399-1406); a 252-patient series separating malignant from benign upper
# tract lesions reported 0.735 for NLR alone and 0.913 when combined with
# PET/CT (Ke et al., *Front Oncol* 2021;11:615881); and a meta-analysis of 32
# studies and 11 538 patients found high pretreatment NLR associated with worse
# overall survival (HR 1.72, 95% CI 1.45-2.05), progression-free survival
# (HR 1.68, 1.44-1.96) and cancer-specific survival (HR 1.64, 1.39-1.93)
# (Li et al., *Oncotarget* 2017, doi:10.18632/oncotarget.17467).

# Quoting them fixes the scale. On this cohort NLR reaches
# `r preset_tab$auc[preset_tab$index == "NLR"]`, close to its published
# single-marker size, and it is still far below the best pair -- not because the
# published indices are wrong, but because they are built from counts that are
# only moderately shifted in this disease, while the platelet volume indices
# separate these two arms almost completely. A screen that reproduced the
# literature and stopped there would have found nothing new; a screen that
# reports only its winner would have given no way to check that it found the
# literature at all.

# It is also worth seeing why `SII` is missing from that table. `SII` is
# `PLT x NEU / LYM`, a **triple**, and it needs the divisor to be the first of
# its three indicators in sort order. `ops = "basic"` generates one canonical
# role assignment per triple, so it produces `LYM x NEU / PLT` and never
# `PLT x NEU / LYM`:

# ---- roles -------------------------------------------------------
tri   <- as.data.frame(utuc_plasma[, c("LYM", "NEU", "PLT")])
basic <- derive_candidates(tri, arity = 3L, ops = "basic", verbose = FALSE)
every <- derive_candidates(tri, arity = 3L, ops = "all",   verbose = FALSE)
data.frame(ops = c("basic: one canonical role assignment",
                   "all: every distinct role assignment"),
           expressions = c(paste(derive_book(basic)$expr, collapse = "  |  "),
                           paste(derive_book(every)$expr, collapse = "  |  ")))

# That is the reason `ops = "all"` exists. A composite is an unordered *set* of
# indicators, but a ratio is not symmetric in its arguments, so the search has
# to decide which indicator plays which part. The engine enumerates only the
# assignments that are mathematically distinct -- three per triple for
# `A x B / C`, six for `A x B / (B + C)`, one for `A + B + C`. Brute-forcing all
# `3!` orderings, which is what `ordered = TRUE` does, would add duplicated
# columns; it is a way to check the enumeration, not a way to search.

# ## The diagnostic claim, and what it rests on

# ### The composite against the measurements it was built from

# A composite earns its place by beating its own parents, so the figure that
# carries the claim has to show them together. The reference curve below is
# `PDW` reversed -- the better of the two parents -- and every other legend
# entry carries the paired DeLong p-value against it, which is the comparison
# the table above already made.

# ---- fig-roc -----------------------------------------------------
# 图尺寸(inches): width=8.2, height=4.9
# 图注: ROC curves for the composite, the two measurements it was built from,
# and NLR. AUC (95% CI) and the paired DeLong p-value against PDW are shown in
# the legend.
roc_input <- cbind(
  `MPV / PDW`      = pairs$MPV_div_PDW,
  MPV              = cbc$MPV,
  `PDW, reversed`  = -cbc$PDW,
  NLR              = derive_preset(utuc_plasma, which = "NLR")$NLR
)
plot_roc(roc_input, y, candidates = names(roc_input),
         p_ref = "PDW, reversed", legend = "right",
         palette = pal_brbg(4), theme = theme_icare(base_size = 11))

# The two parents sit where single measurements sit: `MPV` reaches
# `r round(auc_1(cbc$MPV, y), 3)` and `PDW` reversed
# `r round(base_auc, 3)`, and they cross each other repeatedly. The composite
# dominates both over the whole range rather than only at one operating point,
# which is what a reader should check before believing the AUC difference.

# ### The same argument as distributions

# Curves can hide how much the two arms overlap. The distributions cannot.

# ---- fig-compare -------------------------------------------------
# 图尺寸(inches): width=8.2, height=3.6
# 图注: Distribution of the composite and its two parents by cohort. Violins
# show density, the inner box the median and interquartile range, and points
# the individual samples; the bracket carries the Wilcoxon rank-sum p-value.
parents_fig <- cbind(MPV = cbc$MPV, PDW = cbc$PDW,
                     `MPV / PDW` = pairs$MPV_div_PDW)
plot_compare(parents_fig, utuc_plasma$cohort,
             candidates = names(parents_fig), method = "violin",
             palette = pal_brbg(2), ylab = NULL,
             theme = theme_icare(base_size = 11))

# The three panels tell the story in order. `MPV` separates the arms but with
# broad overlap at both ends; `PDW` separates further and in the opposite
# direction, which is exactly why the ratio of the two works; and `MPV / PDW`
# leaves a gap between the boxes that neither parent has. A ratio of two
# measurements that each carry the same signal in opposite directions is the
# oldest trick in the composite literature, and this is what it looks like when
# it works.

# ### What the cut point buys

# An AUC is not a clinical claim until a threshold is chosen and its
# consequences counted.

# ---- diag-cut ----------------------------------------------------
acc <- cutoff_diagnosis(parents_fig, y, n_perm = 999L, seed = 1)
prev <- mean(y == 1L)
acc$ppv    <- acc$sensitivity * prev /
  (acc$sensitivity * prev + (1 - acc$specificity) * (1 - prev))
acc$npv    <- acc$specificity * (1 - prev) /
  (acc$specificity * (1 - prev) + (1 - acc$sensitivity) * prev)
acc$lr_pos <- acc$sensitivity / (1 - acc$specificity)
acc$youden <- acc$sensitivity + acc$specificity - 1
acc_out <- acc[, c("name", "cutoff", "direction", "sensitivity", "specificity",
                   "ppv", "npv", "lr_pos", "youden", "auc")]
acc_out[, -c(1L, 3L)] <- lapply(acc_out[, -c(1L, 3L)], round, digits = 3)
show_tab(acc_out,
         caption = "Diagnostic performance at the Youden-optimal cut point.
Sensitivity and specificity are observed proportions; PPV and NPV are
computed at the cohort prevalence of 352/591; the AUC is already oriented to
the indicator's better direction, so `direction` is what says which tail is
the abnormal one.")

# The composite reaches a sensitivity of
# `r round(acc$sensitivity[acc$name == "MPV / PDW"] * 100)`% at a specificity of
# `r round(acc$specificity[acc$name == "MPV / PDW"] * 100)`%, with a positive
# likelihood ratio of `r round(acc$lr_pos[acc$name == "MPV / PDW"], 1)` and a
# Youden index of `r round(acc$youden[acc$name == "MPV / PDW"], 2)`. The better
# parent, `PDW`, needs its own threshold -- `r round(acc$cutoff[acc$name == "PDW"], 1)`
# or below, i.e. the low tail -- and at that point reaches
# `r round(acc$sensitivity[acc$name == "PDW"] * 100)`% sensitivity at
# `r round(acc$specificity[acc$name == "PDW"] * 100)`% specificity. The ratio
# buys about `r round((acc$youden[acc$name == "MPV / PDW"] - acc$youden[acc$name == "PDW"]) * 100)`
# Youden points over the better of the two measurements it came from, which is
# the number to carry into a discussion of whether the extra arithmetic is worth
# a laboratory report. PPV and NPV move with prevalence and are quoted here only
# because a reader will ask; in a screening population with a much lower
# prevalence the same sensitivity and specificity produce a far smaller PPV, and
# no re-derivation changes that.

# The cut point was not specified in advance: it is the largest Youden index over
# up to `n_cut = 100` candidate thresholds drawn from these patients, and the
# Fisher test at the chosen threshold takes no account of that search. `p.value`
# is the uncorrected number, and `p.perm` repeats the whole selection -- the same
# score, the same grid, the same floor on group size -- against a shuffled
# outcome: here
# `r format(acc$p.perm[acc$name == "MPV / PDW"], digits = 2)` corrected against
# `r format(acc$p.value[acc$name == "MPV / PDW"], digits = 2)` nominal. That
# first number is the smallest 999 permutations can report, which means no
# permutation came within reach of the observed statistic: it is a floor rather
# than an estimate, and the sentence to write for it is "p below 0.002". The two
# agree here only because the separation is enormous; on data with no association
# at all the uncorrected p rejects at about 30% under a nominal 5% while the
# corrected one holds its level, which is the version to quote when the threshold
# is derived rather than agreed.

# ### What the cut point actually classifies

# Sensitivity and specificity are ratios, and a ratio hides the patients it was
# computed from. The 2 x 2 table is the same information in the form a reader
# can check:

# ---- diag-cm-data ------------------------------------------------
cm_cut  <- acc[match(c("MPV / PDW", "PDW"), acc$name), ]
cm_pred <- apply_cutoff(parents_fig, cm_cut)
cm <- do.call(rbind, lapply(names(cm_pred), function(nm) {
  p <- cm_pred[[nm]]
  data.frame(candidate = nm,
             TP = sum(p == 1L & y == 1L), FP = sum(p == 1L & y == 0L),
             FN = sum(p == 0L & y == 1L), TN = sum(p == 0L & y == 0L),
             stringsAsFactors = FALSE)
}))
cm$n <- cm$TP + cm$FP + cm$FN + cm$TN
show_tab(cm[, c("candidate", "TP", "FP", "FN", "TN", "n")],
         caption = "The 2 x 2 table behind the accuracy above, each candidate
dichotomised at its own Youden-optimal cut point. Rows are observed status,
columns the classification the cut point makes.")

# ---- fig-cm ------------------------------------------------------
# 图尺寸(inches): width=7.4, height=3.5
# 图注: Confusion matrices at the Youden-optimal cut point. Cells carry the
# patient count and its share of the observed row, so the diagonal is the
# sensitivity and the specificity; the row totals in the labels are the group
# sizes the percentages refer to.
plot_confusion(y, cm_pred, labels = c("Control", "UTUC"),
               theme = theme_icare(base_size = 11))

# The two panels are the argument in its smallest form. Moving from `PDW` to the
# ratio catches `r cm$TP[cm$candidate == "MPV / PDW"] - cm$TP[cm$candidate == "PDW"]`
# more patients and calls
# `r cm$FP[cm$candidate == "MPV / PDW"] - cm$FP[cm$candidate == "PDW"]` more
# controls positive. That trade raises the Youden index -- which weights the two
# rates equally -- and it *lowers* the positive likelihood ratio, from
# `r round(acc$lr_pos[acc$name == "PDW"], 1)` to
# `r round(acc$lr_pos[acc$name == "MPV / PDW"], 1)`, because the specificity fell
# while the sensitivity rose and a likelihood ratio is a ratio of the two rates.
# Both numbers are correct and they answer different questions: Youden asks
# whether the test separates the arms, the likelihood ratio asks how much a
# positive result moves the odds. Quoting only the more flattering one is
# choosing the reader's weights for them, and the honest figure is the cell
# counts, from which either can be recomputed.

# A ratio also needs an interval, and the exact one is the honest one -- a Wald
# interval around a sensitivity of 0.99 runs past 1:

# ---- diag-cm-ci --------------------------------------------------
## Exact (Clopper-Pearson) interval for a proportion, printed inline. `x` is
## the count and `n` the denominator, so the same function serves the
## sensitivity (TP out of observed cases) and the specificity (TN out of
## observed controls).
prop_ci <- function(x, n, digits = 2L) {
  if (!is.finite(x) || !is.finite(n) || n <= 0) return("-")
  ci <- stats::binom.test(round(x), round(n))$conf.int
  sprintf("%.*f (%.*f-%.*f)", digits, x / n, digits, ci[1L], digits, ci[2L])
}

## A likelihood ratio is a ratio of two proportions, so its interval is built
## on the log scale from the four cell counts and exponentiated back.
lr_ci <- function(tp, fp, fn, tn, positive = TRUE) {
  sens <- tp / (tp + fn); spec <- tn / (tn + fp)
  est  <- if (positive) sens / (1 - spec) else (1 - sens) / spec
  v <- if (positive) {
    1 / tp - 1 / (tp + fn) + 1 / fp - 1 / (fp + tn)
  } else {
    1 / fn - 1 / (fn + tp) + 1 / tn - 1 / (tn + fp)
  }
  if (!is.finite(v) || v <= 0) return(sprintf("%.2f (-)", est))
  half <- stats::qnorm(0.975) * sqrt(v)
  sprintf("%.2f (%.2f-%.2f)", est, exp(log(est) - half), exp(log(est) + half))
}

cm_ci <- do.call(rbind, lapply(seq_len(nrow(cm)), function(i) {
  z <- cm[i, ]
  data.frame(
    candidate   = z$candidate,
    sensitivity = prop_ci(z$TP, z$TP + z$FN),
    specificity = prop_ci(z$TN, z$TN + z$FP),
    ppv         = prop_ci(z$TP, z$TP + z$FP),
    npv         = prop_ci(z$TN, z$TN + z$FN),
    lr_pos      = lr_ci(z$TP, z$FP, z$FN, z$TN, TRUE),
    lr_neg      = lr_ci(z$TP, z$FP, z$FN, z$TN, FALSE),
    stringsAsFactors = FALSE
  )
}))
show_tab(cm_ci, caption = "Operating characteristics with 95% intervals.
Sensitivity, specificity, PPV and NPV carry exact (Clopper-Pearson) intervals;
the likelihood ratios carry the log-scale interval built from the four cell
counts.")

# ### How stable is the cut point?

# The cut point is the maximum of a Youden index evaluated on
# `r nrow(parents_fig)` patients, and a maximum is only as stable as the
# neighbourhood it sits in. Resampling says how much of it is the cohort and how
# much is noise:

# ---- diag-threshold ----------------------------------------------
## The whole selection is bootstrapped, not just the statistic: each replicate
## re-runs cutoff_diagnosis() on resampled patients, so the spread is the
## spread of the cut point a repeat study would choose, not the spread of a
## fixed cut point under sampling.
set.seed(20261016)
boot_cut <- replicate(400, {
  ii <- sample.int(length(y), length(y), replace = TRUE)
  ## `n_perm = 0` because only the cut point is kept here; the permutation
  ## p-value does not enter the resampling and 400 x 100 of them would be
  ## 40 000 selections for a number nothing below reads.
  z <- cutoff_diagnosis(parents_fig[, "MPV / PDW", drop = FALSE], y[ii],
                        n_perm = 0L)
  z$cutoff[1L]
})
boot_cut <- boot_cut[is.finite(boot_cut)]
cut_ci   <- stats::quantile(boot_cut, c(0.025, 0.975), names = FALSE)
cut_mode <- as.numeric(names(which.max(table(round(boot_cut, 2)))))
cut_at   <- acc$cutoff[acc$name == "MPV / PDW"]

## The operating characteristics around the chosen threshold, drawn from the
## same patients the cut point was chosen on, which is what makes the figure
## honest about how flat the optimum is.
## The observed cut point is added to the grid so that the values plotted at
## the vertical line are the sensitivity and specificity the table reports,
## rather than those of the nearest grid point.
grid <- sort(unique(c(
  stats::quantile(parents_fig[, "MPV / PDW"], seq(0.02, 0.98, 0.01),
                  names = FALSE),
  cut_at
)))
op <- data.frame(
  cutoff = grid,
  sensitivity = vapply(grid, function(t) mean(parents_fig[, "MPV / PDW"][y == 1L] > t), numeric(1)),
  specificity = vapply(grid, function(t) mean(parents_fig[, "MPV / PDW"][y == 0L] <= t), numeric(1))
)
op_long <- rbind(
  data.frame(cutoff = op$cutoff, value = op$sensitivity,
             measure = "Sensitivity"),
  data.frame(cutoff = op$cutoff, value = op$specificity,
             measure = "Specificity")
)

# ---- fig-threshold -----------------------------------------------
# 图尺寸(inches): width=7.0, height=4.2
# 图注: Operating characteristics of the composite across its threshold, with
# the Youden-optimal cut point (solid line) and the 2.5th to 97.5th percentile
# of the cuts chosen in 400 bootstrap replicates (shaded band). A sharp
# optimum means the cut point is a property of the measurement; a flat one
# means it is a property of this cohort.
ggplot(op_long, aes(x = cutoff, y = value, colour = measure)) +
  annotate("rect", xmin = cut_ci[1L], xmax = cut_ci[2L], ymin = -Inf,
           ymax = Inf, fill = "#8C510A", alpha = 0.10) +
  geom_vline(xintercept = cut_at, colour = "#01665E", linewidth = 0.6) +
  geom_line(linewidth = 0.85) +
  scale_colour_manual(values = c("Sensitivity" = "#8C510A",
                                 "Specificity" = "#01665E")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Threshold on MPV / PDW", y = "Proportion", colour = NULL) +
  theme_icare(base_size = 11) +
  theme(legend.position = "top",
        panel.grid.minor = element_blank())

# The chosen cut point is `r sprintf("%.2f", cut_at)`; the bootstrap puts it
# anywhere between `r sprintf("%.2f", cut_ci[1L])` and
# `r sprintf("%.2f", cut_ci[2L])`, with
# `r round(100 * mean(round(boot_cut, 2) == round(cut_at, 2)))`% of replicates
# choosing exactly the value the cohort chose. That spread is the price of a
# single cut point on 591 patients, and the figure shows why it is that wide:
# the two curves are still crossing near their optimum rather than meeting at a
# cusp, so a threshold a tenth either side costs only a few percent of
# sensitivity or specificity. A paper that quotes
# "`r round(cut_at, 2)`" and nothing else is quoting the centre of a band.

# ### Is it independent of age and sex?

# The last question a clinical reader asks about a new marker is whether it is
# just a proxy for something already recorded. Age and sex are available for
# every sample, so they can be adjusted for directly; smoking is recorded only
# for the patients and therefore cannot enter a case-control model at all --
# another instance of the arm-specific missingness this example has already
# had to handle.

# ---- diag-multivar -----------------------------------------------
diag_dat <- data.frame(
  y         = y,
  composite = as.numeric(scale(pairs$MPV_div_PDW)),
  age       = utuc_plasma$age,
  sex       = factor(utuc_plasma$sex)
)
fit_diag <- stats::glm(y ~ composite + age + sex, family = stats::binomial,
                       data = diag_dat)
b <- summary(fit_diag)$coefficients
or_tab <- data.frame(
  name     = c("MPV / PDW, per SD", "Age, per year", "Male sex"),
  estimate = exp(b[-1L, 1L]),
  low      = exp(b[-1L, 1L] - stats::qnorm(0.975) * b[-1L, 2L]),
  high     = exp(b[-1L, 1L] + stats::qnorm(0.975) * b[-1L, 2L]),
  p        = b[-1L, 4L]
)
show_tab(transform(or_tab, estimate = round(estimate, 2),
                   low = round(low, 2), high = round(high, 2),
                   p = format(p, digits = 2)),
         caption = "Multivariable logistic regression of cohort membership on
the composite, age and sex. Estimates are odds ratios per standard deviation
of the composite and per year of age.")

# ---- fig-or ------------------------------------------------------
# 图尺寸(inches): width=6.2, height=2.9
# 图注: Adjusted odds ratios for cohort membership. The composite is expressed
# per standard deviation.
plot_forest(or_tab, show_p = TRUE, xlab = "Odds ratio (95% CI)",
            theme = theme_icare(base_size = 11))

# The odds ratio for the composite barely moves from its univariable value, and
# its interval stays clear of 1 while both covariates are in the model. That is
# the weakest form of independence claim -- adjustment for two variables that
# were measured on everyone -- and it is the strongest one this dataset
# supports.

# ## How much of the winner is the search?

# Everything above is an in-sample statement. The composite was chosen because
# it was the largest of `r format(nrow(ranked), big.mark = ",")` statistics
# computed on these 591 patients, and a maximum is biased upward by
# construction: the more candidates, the larger the bias, and largest exactly
# where the engine is most useful. Two checks separate the signal from the
# selection, and neither is optional in a methods paper.

# ### Does the procedure survive being repeated on new patients?

# `validate_derived()` re-runs the *ranking* inside cross-validation folds. The
# derivation itself is not repeated, because every operator is a closed form and
# a derived column does not depend on which other samples accompany it; the step
# that consults the outcome is the ranking, and that is the step that leaks.

# ---- cv-screen ---------------------------------------------------
cv <- validate_derived(cbc, y, arity = 2L, ops = "advanced", top_n = 3L,
                       folds = 5L, repeats = 1L, seed = 20261016,
                       verbose = FALSE)
cv_tab <- cv$candidates
cv_tab$auc_full <- round(cv_tab$auc_full, digits = 3)
show_tab(cv_tab, caption = "The three leaders of the screen. `auc_full` is the
number the leaderboard prints; `n_selected` is the number of folds that
re-selected that candidate when they could not see the rows they were scored
on. The number to quote in place of `auc_full` is the nested estimate below.")

# What is deliberately absent from that table is an out-of-fold AUC for a named
# candidate, and the reason is a property of the design rather than an omission.
# Every operator here is a closed form in one sample's own measurements, so a
# patient receives the same score whether or not the rest of the fold accompanies
# them; pooling the held-out scores of one candidate therefore reproduces its
# full-sample scores exactly, in a different row order, and AUC does not see row
# order. The difference would be a column of zeros that reads like a clean bill
# of health. The quantity that is *not* zero by construction is the gap between
# the winner's in-sample AUC and what the procedure achieves when it has to
# choose without the rows it is then scored on, and that is what is reported.

# Re-selecting inside each fold and scoring that fold's own winner returns
# `r round(cv$nested[["auc"]], 3)` (sd `r round(cv$nested[["sd"]], 3)`) against
# `r round(cv$candidates$auc_full[1L], 3)` for the full-data winner, so the
# selection bias is `r sign3(cv$selection_bias[["estimate"]])`
# (approx. 95% CI `r sign3(cv$selection_bias[["ci_low"]])` to
# `r sign3(cv$selection_bias[["ci_high"]])`), and
# `r round(100 * cv$stability)`% of folds re-selected the same composite. The
# separation in `MPV / PDW` is large enough that redrawing the sample barely
# moves the estimate: the nested number and the in-sample number differ in the
# third decimal, and the interval on that difference contains zero.

# The comparison that makes those numbers mean something is the same call on the
# same pool with the labels shuffled -- same 23 markers, same operators, same
# five folds, 591 patients, nothing to find. Over 30 such cohorts the full-data
# winner still prints an AUC of 0.61, the nested estimate returns 0.51, and the
# gap between them is 0.10. So a screen that reported a near-zero bias whatever
# the data would be measuring nothing, and this one does not: it reports 0.10
# when there is no signal and 0.001 when the signal is as strong as it is here.
# The interval is also wider than a naive one would be, deliberately -- fold
# estimates share training rows, so the fold-to-fold spread understates its own
# uncertainty, and the correction for that is why the interval is labelled
# approximate rather than exact.

# That stability is worth reading twice, but not as evidence on its own. A low
# value means the specific composite should not be named as *the* finding at all
# -- only as the best of a family that a new cohort would place somewhere else. A
# high one is much weaker support than it looks: in those same 30 shuffled
# cohorts the mean stability was 0.45, and it reached 0.80 in a third of them
# (13% of cohorts were unanimous), so four folds out of five is inside what noise
# produces. What separates the two cases is the nested
# estimate, and it separates them cleanly: 0.916 here against 0.51 there. That is
# the argument that carries the diagnostic claim -- the in-sample AUC does not,
# and neither does stability alone, which is why a screen that reports only its
# top row never makes either argument.

# ### Could a search this size have produced the winner by chance?

# A null distribution answers the question the AUC's own p-value cannot, because
# the p-value tests one candidate against 0.5 while the claim rests on the
# maximum of thousands. Under the null of no association the largest of
# `r format(nrow(ranked), big.mark = ",")` AUCs is still well above 0.5, and by
# how much is an empirical question that only the search space itself can
# answer.

# A null study of the whole space costs one rank matrix and one column sum per
# permutation, not one re-derivation: ranks do not depend on the outcome, so
# permuting the outcome only changes which rows enter the sum. Since 1.0.5 the
# same calculation is an API rather than research code:
# `perm_test_derived(pairs, y, n_perm = 500, seed = 20261016)` returns the
# global p-value, the observed maximum and the null distribution. It orients
# every candidate the way `rank_derived()` does, so the statistic and its null
# are computed under the same selection rule.

# ---- perm-null ---------------------------------------------------
rmat <- apply(as.matrix(pairs), 2L, rank)      # midranks, ties handled
n1 <- sum(y == 1L); n0 <- sum(y == 0L)
set.seed(20261016)
perm_max <- replicate(500, {
  w <- numeric(length(y))
  w[sample.int(length(y), n1)] <- 1
  a <- as.numeric(crossprod(w, rmat)) / (n1 * n0) - (n1 + 1) / (2 * n0)
  max(a)
})
obs_max <- ranked$auc[1]
p_perm  <- (1 + sum(perm_max >= obs_max)) / (1 + length(perm_max))
null_q  <- stats::quantile(perm_max, c(0.5, 0.95, 1), names = FALSE)

# ---- fig-null ----------------------------------------------------
# 图尺寸(inches): width=6.4, height=4.0
# 图注: The distribution of the largest AUC over all pair composites when the
# group labels are permuted, 500 times. The vertical line is the observed
# maximum. Nothing the search space can do by chance comes close to it, which
# is a stronger statement than any single candidate's p-value against 0.5.
ggplot(data.frame(auc = perm_max), aes(x = auc)) +
  geom_histogram(bins = 38, fill = "grey72", colour = "white",
                 linewidth = 0.25) +
  geom_vline(xintercept = obs_max, colour = "#01665E", linewidth = 0.8) +
  annotate("text", x = obs_max, y = Inf, label = sprintf("observed %.3f", obs_max),
           hjust = 1.08, vjust = 1.6, size = 3.0, colour = "#01665E") +
  labs(x = "Largest AUC over 3,010 candidates", y = "Permutations") +
  theme_icare(base_size = 11) +
  theme(panel.grid.minor = element_blank())

# The largest AUC any permutation produced was `r round(null_q[3L], 3)`, and the
# 95th percentile of that null maximum is `r round(null_q[2L], 3)`. The observed
# `r round(obs_max, 3)` sits far outside the whole distribution, at the
# resolution limit of 500 permutations: `p = 1/501 = 0.002`.

# Two warnings about what that number is and is not. It is a statement about
# *any* candidate being better than chance, which is the weakest claim in this
# document; it does not test whether the composite beats `PDW`, and that
# comparison is the paired DeLong test reported earlier, which is the one that
# matters. And it is a null of the outcome, not of the study design: a cohort
# assembled from healthy volunteers and surgical patients will separate on
# almost anything that tracks being unwell, which is why the wide-panel screen
# below is the more damaging check, not this one.

# ## Is the winner real?

# The engine is deliberately blind to units, and it is equally blind to
# coverage. A difference of two concentrations and a ratio of two percentages are
# equally valid arithmetic; so is a composite that only part of the cohort can
# compute. Feeding the screen the whole 52-measurement panel instead of the 23
# blood counts shows what that costs.

# ---- caution -----------------------------------------------------
ALL <- setdiff(names(utuc_plasma)[vapply(utuc_plasma, is.numeric, logical(1))],
               c("group", "age", "smoking", "drinking", "os_months",
                 "os_event", "pfs_months", "pfs_event", "size_cm"))
wide_panel <- as.data.frame(utuc_plasma[, ALL])

wide_all    <- derive_candidates(wide_panel, arity = 2L, ops = "advanced",
                                 verbose = FALSE)
wide_ranked <- rank_derived(wide_all, y)
wide_base   <- wide_ranked$auc[1] - wide_ranked$gain[1]

wide_top <- utils::head(
  wide_ranked[, c("expr", "auc", "gain", "n_used", "n_case", "n_control",
                  "coverage")], 4L)
wide_top$auc  <- round(wide_top$auc, 4)
wide_top$gain <- round(wide_top$gain, 4)
show_tab(wide_top, caption = "The four leaders of the unconstrained
52-measurement screen. The last three columns are the guard rails: how many
samples each candidate was defined on, and of those, how many were controls.")

# Read the last four columns before the `expr` column. The leader reaches
# `r round(wide_ranked$auc[1], 4)`, and it was computed on
# `r wide_ranked$n_used[1]` samples of which **`r wide_ranked$n_control[1]` are
# controls**. Total serum protein is the measurement doing the separating: the
# biochemistry tube supplies it for all 352 patients and for exactly two of the
# 239 controls, and the next four candidates in the table reach for the same
# column. That is not the only measurement the screen could have found -- fifteen
# other assays were never run on a control at all -- but it is the one the AUC
# prefers, because two controls can be separated from 352 patients far more
# cleanly than sixty-seven can. An AUC estimated from two controls is not an
# estimate; it is a statement about which `r wide_ranked$n_used[1]` samples the
# measurement happened to exist for.

# The `gain` column cannot repair this, for a reason worth stating: `gain` is
# measured against the best *single* measurement in the same panel, computed on
# whatever rows that measurement happens to have.

# ---- caution-baseline --------------------------------------------
wide_single <- data.frame(
  measurement = ALL,
  auc = vapply(ALL, function(v) auc_1(as.numeric(utuc_plasma[[v]]), y),
               numeric(1)),
  n_used = vapply(ALL, function(v) sum(is.finite(utuc_plasma[[v]])),
                  integer(1))
)
wide_single$separation <- pmax(wide_single$auc, 1 - wide_single$auc)
wide_single <- wide_single[order(-wide_single$separation), ]
show_tab(utils::head(wide_single[, c("measurement", "separation", "n_used")], 3L),
         caption = "The best single measurements in the wide panel, with the
number of samples each was actually measured on.")

# The baseline this screen credits is `r wide_single$measurement[1]`, at
# `r round(wide_single$separation[1], 3)` on `r wide_single$n_used[1]` samples --
# the same two controls. So `wide_base` is `r round(wide_base, 3)` not because
# total serum protein separates the arms but because there is nothing to separate
# it from, and the honest candidate in that panel, `MPV / PDW`, comes out with a
# **negative** gain against it. A corrupted baseline corrupts every gain computed
# against it, in the same direction and by more than the effect being looked for.

# The pattern is easier to see as a comparison of screens than of rows:

# ---- caution-coverage --------------------------------------------
best_of <- function(r) {
  z <- r[which.max(r$auc), c("expr", "auc", "n_used", "n_case", "n_control")]
  z$auc <- round(z$auc, 4)
  rownames(z) <- NULL
  z
}
rbind(
  cbind(screen = "the whole panel",       best_of(wide_ranked)),
  cbind(screen = "its own top ten",       best_of(utils::head(wide_ranked, 10L))),
  cbind(screen = "defined for all 591",   best_of(wide_ranked[wide_ranked$coverage == 1L, ]))
) |> show_tab(caption = "The leader of the wide-panel screen read at three
coverage levels. The candidate that the whole cohort can compute separates
less, and that is the number the cohort supports.")

# Every row of the leaderboard has `r wide_ranked$n_control[1]` controls, so the
# ordering is a ranking of how few controls each candidate was defined on; the
# `r sum(wide_ranked$coverage == 1L)` candidates that the whole cohort can
# compute have `r wide_ranked$n_control[which(wide_ranked$coverage == 1L)[1L]]`
# each, and their best is `r round(wide_ranked$auc[which(wide_ranked$coverage == 1L)][1L], 4)`
# rather than `r round(wide_ranked$auc[1], 4)`.

# The fix is to constrain the screen, and `derive_candidates(min_coverage = )`
# does it without ever looking at `y`:

# ---- caution-mincov ----------------------------------------------
guarded <- derive_candidates(wide_panel, arity = 2L, ops = "advanced",
                             min_coverage = 0.9, verbose = FALSE)
guarded_ranked <- rank_derived(guarded, y)

show_tab(data.frame(
  screen     = c("no constraint", "min_coverage = 0.9"),
  candidates = c(ncol(wide_all), ncol(guarded)),
  winner     = c(wide_ranked$expr[1], guarded_ranked$expr[1]),
  auc        = round(c(wide_ranked$auc[1], guarded_ranked$auc[1]), 4),
  coverage   = round(c(wide_ranked$coverage[1], guarded_ranked$coverage[1]), 3),
  n_controls = c(wide_ranked$n_control[1], guarded_ranked$n_control[1])
), caption = "Constraining the screen by coverage: the winner that survives is
computed on every sample, and it is the same one the blood-count panel found.")

# `r ncol(wide_all) - ncol(guarded)` candidates are removed, and every one of
# them was a candidate most of the cohort could not compute. What survives is a
# screen whose winner is `r guarded_ranked$expr[1]` at
# `r round(guarded_ranked$auc[1], 3)` on all
# `r guarded_ranked$n_used[1]` samples -- which is the same answer the
# 23-measurement screen gave, reached from a panel twice the size. The constraint
# acts on the arithmetic, not on the score, so the AUC the survivors receive is
# not contaminated by the pruning; it only removes the candidates that were never
# going to generalise. The same refusal can be applied after the fact instead, by
# asking `rank_derived()` for a minimum group size -- the candidates are built,
# but too few controls is treated as no comparison rather than a small one:

# ---- caution-min-group -------------------------------------------
guarded_rank <- rank_derived(wide_all, y, min_group = 50L)
show_tab(data.frame(
  guard      = c("min_group = 2 (default)", "min_group = 50"),
  scored     = c(sum(!is.na(wide_ranked$auc)),
                 sum(!is.na(guarded_rank$auc))),
  winner     = c(wide_ranked$expr[1], guarded_rank$expr[1]),
  auc        = round(c(wide_ranked$auc[1], guarded_rank$auc[1]), 4),
  n_controls = c(wide_ranked$n_control[1], guarded_rank$n_control[1])
), caption = "The same refusal applied after the fact, by asking the ranker
for a minimum group size instead of pruning the search space.")

# Two lessons, and they are why `n_control` and `coverage` earn their place
# beside the `gain` column:

# 1. **Rank a composite against the best its parents can do, not against
#    nothing.** `NEU_pct - TP` looks spectacular in isolation and adds almost
#    nothing once `TP` is on the table. But check that the baseline was computed
#    on the same samples: here it was not, and the gain column was wrong in the
#    optimistic direction for every candidate in the panel.
# 2. **Missingness that follows the outcome is not missingness, it is study
#    design.** The biochemistry was ordered when there was a clinical reason to
#    order it, and a healthy volunteer had no such reason, so the panel is very
#    nearly absent from one arm by construction rather than at random. No amount
#    of derivation, screening or multiplicity adjustment repairs that: the
#    correction has to happen before the screen, in the choice of what to feed
#    it.

# The blood-count panel is the analysis to trust -- not because it gives a
# smaller number, but because those 23 measurements were made on the same
# instrument from the same tube for every sample in both arms. The same caveat
# applies inside it: platelet indices such as MPV and PDW are sensitive to how
# long a sample waited before it was run, and the winner here is built from
# exactly those two. The honest statement is not "MPV/PDW diagnoses UTUC"; it is
# "MPV/PDW is the best composite this cohort supports, and its size should be
# re-measured prospectively before anyone believes it".

# ## A prognostic outcome

# A diagnostic composite is half the story. The same 352 patients have
# follow-up, and progression-free survival is a second, harder test of the same
# panel.

# ---- prognosis ---------------------------------------------------
pfs_time  <- case$pfs_months
pfs_event <- as.integer(case$pfs_event)
case_cbc  <- as.data.frame(case[, CBC])
case_pairs <- derive_candidates(case_cbc, arity = 2L, ops = "advanced",
                                verbose = FALSE)
prog    <- cox_derived(case_pairs, pfs_time, pfs_event, progress = FALSE)
base_c  <- prog$c_index[1] - prog$gain[1]
prog_top <- utils::head(prog[, c("expr", "hr", "p.adjust", "c_index", "gain")], 5L)
prog_top$hr <- round(prog_top$hr, 2)
prog_top$c_index <- round(prog_top$c_index, 3)
prog_top$gain <- round(prog_top$gain, 3)
prog_top$p.adjust <- format(prog_top$p.adjust, digits = 2)
show_tab(prog_top, caption = "The five best composites against
progression-free survival, ranked by the univariate Cox p-value.")

# The best single measurement for progression is haemoglobin, at a C-index of
# `r round(base_c, 3)`, and the best composite reaches
# `r round(prog$c_index[1], 3)` -- a gain of `r sprintf("%+.3f", prog$gain[1])`.
# That is a much weaker result than the diagnostic one, and it is the truthful
# one: blood counts carry less prognostic information than they carry diagnostic
# information.

# The same parent test that was applied to the diagnostic winner applies here,
# with the log-rank statistic in place of the AUC: the composite and the two
# measurements it was built from, each dichotomised at its own maximally
# selected cut point.

# ---- prog-parents ------------------------------------------------
prog_book    <- derive_book(case_pairs)
win_prog     <- prog$name[1]
prog_parents <- strsplit(
  prog_book$parents[[match(win_prog, prog_book$name)]],
  " + ", fixed = TRUE)[[1L]]
prog_set <- cbind(
  as.data.frame(case_cbc[, prog_parents, drop = FALSE]),
  stats::setNames(data.frame(case_pairs[[win_prog]]), prog$expr[1])
)
prog_cmp <- cutoff_survival(prog_set, pfs_time, pfs_event,
                            n_perm = 999, seed = 1)
hr_comp <- prog_cmp[prog_cmp$name == prog$expr[1], ]
others  <- prog_cmp[prog_cmp$name != prog$expr[1], , drop = FALSE]
hr_best <- others[which.max(others$hr), ]
show_tab(transform(prog_cmp[, c("name", "cutoff", "direction", "hr", "hr_low",
                                "hr_high", "p.value", "p.perm")],
                   hr = round(hr, 2), hr_low = round(hr_low, 2),
                   hr_high = round(hr_high, 2),
                   p.value = format(p.value, digits = 2),
                   p.perm = format(p.perm, digits = 2)),
         caption = "The best prognostic composite and the two measurements it
was built from, each dichotomised at its own maximally selected cut point.
Hazard ratios are high group against low group.")

# The composite's hazard ratio is
# `r round(hr_comp$hr, 2)` (`r round(hr_comp$hr_low, 2)`-`r round(hr_comp$hr_high, 2)`)
# with a permutation-corrected p-value of
# `r format(hr_comp$p.perm, digits = 2)`. That is not superiority over the
# better parent: `r hr_best$name` reaches
# `r round(hr_best$hr, 2)` (`r round(hr_best$hr_low, 2)`-`r round(hr_best$hr_high, 2)`),
# and the two intervals overlap almost completely. What the derivation buys here
# is **parity with the best single measurement**, reached by a different route,
# while the parent that carries less prognostic information -- `NEU_pct`, at
# `r round(prog_cmp$hr[prog_cmp$name == "NEU_pct"], 2)` and a corrected p-value
# of `r format(prog_cmp$p.perm[prog_cmp$name == "NEU_pct"], digits = 2)` -- is
# left clearly behind.

# That is a weaker claim than the diagnostic one, and it is the claim the data
# support. A derivation that reported a large gain on both outcomes would be
# reporting its own search, not the cohort.

# ### The same comparison as curves

# The table says the three candidates are close. The curves say where they
# differ, which is the part a hazard ratio averages away:

# ---- fig-km-compare ----------------------------------------------
# 图尺寸(inches): width=9.0, height=3.4
# 图注: Progression-free survival for the best prognostic composite and each of
# the two measurements it was built from, dichotomised at their own maximally
# selected cut points. The hazard ratio and the permutation-corrected p-value
# are printed in each panel; the panels share one time axis so that the curves
# are read against the same follow-up.
km_label <- stats::setNames(short_expr(prog_cmp$name), prog_cmp$name)
plot_km_compare(prog_set, pfs_time, pfs_event, prog_cmp, label = km_label,
                nrow = 1L, xlab = "Months",
                ylab = "Progression-free survival",
                palette = pal_brbg(2), theme = theme_icare(base_size = 11))

# The composite and `HGB` separate at almost the same place and by almost the
# same amount; `NEU_pct` separates too, but by less and with the curves running
# closer together after two years. Read across the panels rather than within
# them: the composite's advantage over `NEU_pct` is visible as a wider gap
# between its curves, and its lack of advantage over `HGB` is visible as two
# panels that look like the same figure.

# ### Discrimination at a fixed horizon

# A concordance index is an average over the whole of the follow-up, which is
# not the question a three-year clinic asks. The cumulative/dynamic AUC answers
# it at a named time point, with inverse probability of censoring weights so
# that patients censored early are represented rather than dropped:

# ---- prog-td -----------------------------------------------------
advanced_stage <- as.integer(case$T_cat %in% c("T3", "T4") |
                               case$N_cat %in% c("N1", "N2") |
                               case$M_cat == "M1")
advanced_stage[is.na(advanced_stage)] <- 0L

td_scores <- cbind(
  `|NEU% - HGB|`   = case_pairs[[win_prog]],
  HGB              = case_cbc$HGB,
  `NEU%`           = case_cbc$NEU_pct,
  `Advanced stage` = advanced_stage,
  NLR              = derive_preset(case, which = "NLR")$NLR
)
horizons <- c(12, 24, 36, 48)
td <- do.call(rbind, lapply(horizons, function(h) {
  do.call(rbind, lapply(names(td_scores), function(nm) {
    z <- auc_time(td_scores[, nm], pfs_time, pfs_event, at = h)
    data.frame(candidate = nm, horizon = paste0(h, " mo"), auc = z$auc,
               n_case = z$n_case, n_control = z$n_control,
               stringsAsFactors = FALSE)
  }))
}))
td_wide <- vapply(names(td_scores), function(nm) {
  round(td$auc[td$candidate == nm], 3)
}, numeric(length(horizons)))
show_tab(data.frame(candidate = names(td_scores), t(td_wide),
                    check.names = FALSE),
         caption = "Time-dependent AUC at four horizons, with inverse
probability of censoring weights. Each column re-defines cases and controls
at its own horizon, so the rows are not four estimates of one quantity but
four different questions about the same score.")

# The same comparison the diagnostic section made with a paired DeLong test is
# made here by bootstrapping the difference, because there is no closed-form
# variance for a weighted AUC:

# ---- prog-td-cmp -------------------------------------------------
td_cmp <- do.call(rbind, lapply(c("HGB", "NEU%", "Advanced stage", "NLR"),
                                function(nm) {
  compare_auc_time(td_scores[, 1L], td_scores[, nm], pfs_time, pfs_event,
                   at = 36, n_boot = 400, seed = 1,
                   labels = c("|NEU% - HGB|", nm))
}))
td_out <- td_cmp[, c("comparison", "auc_a", "auc_b", "delta", "ci_low",
                     "ci_high", "p.value")]
td_out[, 2:6] <- lapply(td_out[, 2:6], round, digits = 3)
td_out$p.value <- format(td_out$p.value, digits = 2)
show_tab(td_out, caption = "Paired bootstrap comparison of the composite with
each benchmark at 36 months. `delta` is the difference in time-dependent AUC,
with its percentile interval from 400 resamples of patients.")

# ---- fig-tdroc ---------------------------------------------------
# 图尺寸(inches): width=8.4, height=5.0
# 图注: Cumulative/dynamic ROC curves at 36 months. Cases are the patients who
# had progressed by then, controls the patients still progression-free, and
# the curves are weighted by the inverse probability of censoring; the legend
# carries the time-dependent AUC with its bootstrap interval.
plot_roc_time(td_scores[, c("|NEU% - HGB|", "HGB", "NEU%", "Advanced stage")],
              pfs_time, pfs_event, at = 36, n_boot = 200, seed = 1,
              palette = pal_brbg(4), legend = "right", time_unit = "months",
              theme = theme_icare(base_size = 11))

# At 36 months the composite and `HGB` are indistinguishable
# (`r round(td_cmp$delta[td_cmp$comparison == "|NEU% - HGB| vs HGB"], 3)`,
# 95% CI `r round(td_cmp$ci_low[td_cmp$comparison == "|NEU% - HGB| vs HGB"], 3)`
# to `r round(td_cmp$ci_high[td_cmp$comparison == "|NEU% - HGB| vs HGB"], 3)`),
# which is the same verdict the hazard ratio gave. Staging, the benchmark a
# clinician would actually use, reaches
# `r round(td_cmp$auc_b[td_cmp$comparison == "|NEU% - HGB| vs Advanced stage"], 3)`
# on its own -- and that is the figure to hold against the composite, not 0.5.

# The question a clinician would actually ask is whether the composite adds
# anything to staging, so that is the question to answer directly.

# ---- prognosis-adjusted ------------------------------------------
covariates <- data.frame(advanced_stage = advanced_stage,
                         high_grade = as.integer(case$grade == "High"),
                         age = case$age)
comp_z <- data.frame(composite = as.numeric(
  scale(as.numeric(case_pairs[[prog$name[1]]]))))

c_index_of <- function(dat) {
  summary(survival::coxph(survival::Surv(pfs_time, pfs_event) ~ .,
                          data = dat))$concordance[1]
}
c_stage <- c_index_of(covariates)
c_comp  <- c_index_of(comp_z)
c_both  <- c_index_of(cbind(covariates, comp_z))

show_tab(data.frame(model = c("Stage, grade and age",
                              sprintf("The top composite alone (%s)", prog$expr[1]),
                              "Stage, grade, age and the composite"),
                    c_index = round(c(c_stage, c_comp, c_both), 3)),
         caption = "Concordance for staging alone, the composite alone, and
the two together.")

# Staging alone reaches `r round(c_stage, 3)` -- better than any blood-count
# composite manages by itself -- and the composite still adds
# `r sprintf("%+.3f", c_both - c_stage)` on top of it. The composite is not a
# substitute for staging; it is a modest independent addition to it.

# ---- nlr-prog ----------------------------------------------------
## `derive_book()` is the name directory: an expression is located in it and
## the corresponding column is then looked up in the ranked table by name.
prog_book <- derive_book(case_pairs)
nlr_name  <- prog_book$name[which(prog_book$expr == "NEU / LYM")]
nlr_row   <- match(nlr_name, prog$name)

# The published indices do not survive the same test. Against
# progression-free survival, `NLR` reaches a C-index of
# `r round(prog$c_index[nlr_row], 3)` with an adjusted p-value of
# `r format(prog$p.adjust[nlr_row], digits = 2)`.
# A cohort of 352 patients with 157 events is not large, and an index that needs
# a bigger effect to show up will not show up here.

# ## The same engine behind an object

# Every section so far has passed a data frame of 23 columns to
# `derive_candidates()` and taken a data frame back. That is the shortest path,
# and it is the right one inside a script. A project that runs for months needs
# something that lives longer than a console session: one object holding the
# measurements, the outcome, the derived columns and the record of how each column
# was built, so that a number quoted in March can still be traced in November.

# `create_stat()` is that wrapper.

# ---- stat-object -------------------------------------------------
stat <- create_stat(
  raw.data  = cbc,
  info.data = utuc_plasma[, c("group", "os_months", "os_event", "age", "sex")],
  group_col = "group"
)

# `str()` rather than the object itself, because an `IcareStat` holds the whole
# table and printing it would bury the document in 591 rows:

# ---- stat-shape --------------------------------------------------
utils::str(stat, max.level = 2, list.len = 4)

# The frame underneath is the one every section above used --
# `r nrow(stat@raw.data)` patients, `r ncol(stat@raw.data)` measurements -- so
# nothing here is computed on a different set of rows. Column names are normalised
# on the way in: spaces, percent signs and punctuation become underscores. That is
# not cosmetic. A name ends up inside a model formula and inside the name of every
# derived indicator, and `NEU% - HGB` is not something a formula can parse, while
# `NEU_pct - HGB` is. The metadata carries the outcome in `group_col = "group"`,
# which is where the later steps look for it rather than being told again.

# The catalogue of published indices is data, not code:

# ---- presets-catalogue -------------------------------------------
catalogue <- derive_presets()
show_tab(catalogue, caption = "The nine published composite indices the package
knows by name, with the parents each one is defined on and the operator family
it belongs to.")

# `r nrow(catalogue)` rows, each a name, an operator, a pair of parents and a
# note naming the published index in full. `derive_preset()` computes any subset
# of them by name:

# ---- presets-compute ---------------------------------------------
stat <- derive_preset(stat, which = c("NLR", "PLR", "SII"))
names(stat@derived.data)

# Three columns, no expressions written out. This is the difference that matters
# in practice: the seven indices in "The published indices are in the screen, and
# they lose" were transcribed by hand into `NLR = "NEU / LYM"` and so on, which is
# fine once and is a transcription error waiting to happen the second time. The
# catalogue is the single place those definitions live.

# It also settles the question the transcriptions cannot: which of two similarly
# named columns is the right parent. `Neutrophils count` and `Neutrophils %` both
# match the pattern for a neutrophil, and the automatic rule prefers the count,
# because NLR is defined on counts and substituting the percentage yields a
# different, non-comparable index. When the names carry no such marker, `mapping`
# overrides the rule explicitly:

# ---- presets-mapping ---------------------------------------------
round(derive_preset(
  as.data.frame(utuc_plasma[, c("NEU", "LYM", "PLT")]),
  which   = "NLR",
  mapping = c(Neutrophil = "NEU", Lymphocyte = "LYM")
)$NLR[1:3], 2)

# The same engine then runs on the object:

# ---- stat-derive -------------------------------------------------
stat <- derive_candidates(stat, arity = 2L, ops = "advanced",
                          min_coverage = 0.9, verbose = FALSE)
ncol(stat@derived.data)

# `r format(ncol(stat@derived.data), big.mark = ",")` columns against
# `r format(n_pairs, big.mark = ",")` from the unfiltered screen in
# "The search space" -- the same enumeration, less the
# `r n_pairs - ncol(stat@derived.data)` candidates that fewer than 90% of the
# patients can compute. The difference is the filter doing its job rather than a
# second implementation disagreeing with the first.

# `select_derived()` is the screen reduced to a decision. It ranks, keeps the
# candidates above a floor, and returns a frame holding only those columns -- the
# form the next step consumes, with the ledger still attached so that
# `apply_derived()` keeps working on it.

# ---- stat-select -------------------------------------------------
selected <- select_derived(stat, y = stat@info.data$group,
                           top_n = 5L, min_auc = 0.6)
names(selected)

# Five columns, the same five the ranking put at the top, and the floor of
# `min_auc = 0.6` is what turns a ranking into a shortlist. `min_gain` is the
# stricter filter and the one worth using when the question is "better than what
# we already measure" rather than "better than chance": it requires beating the
# best single indicator by a margin, which is the comparison the whole document is
# about.

# `report_candidates()` joins the ranked table to the provenance ledger and, when
# cut points are supplied, to their cut point and group sizes. The result is the
# table a manuscript needs, already formatted.

# ---- stat-report -------------------------------------------------
report <- report_candidates(rank_derived(stat, y = stat@info.data$group),
                            top_n = 5L)
show_tab(report[, c("name", "expr", "auc", "ci", "p.adjust")],
         caption = "The shortlist as a report: the candidate, its expression,
its AUC with the formatted interval, and the multiplicity-adjusted p-value.")

# The `ci` column is a string, not two numbers, because it is pasted into a table
# rather than plotted, and the expression column carries the arithmetic the
# candidate actually is. A reader who wants to recompute `MPV / PDW` on a new
# patient has everything needed in that row.

# The last piece is the one that makes the provenance legible to somebody who is
# not going to read a ledger data structure:

# ---- stat-explain ------------------------------------------------
top <- ranked$name[1]
cat(strwrap(explain_derived(stat, top), width = 78), sep = "\n")

# One sentence naming the parents, the operator family and the fact that the form
# is closed. That sentence is what belongs in a methods paragraph and in the reply
# to a reviewer who asks where the index came from; it is generated from the same
# record that computed the number, so it cannot drift from it.

# ## Writing it up

# Screening produces a candidate. The rest is the conventional reporting
# apparatus, and it all lives in the same package.

# ---- cutpoint ----------------------------------------------------
cut <- cutoff_survival(case_pairs, pfs_time, pfs_event,
                       candidates = prog$name[1:2], n_perm = 999, seed = 1)
cut_out <- cut[, c("name", "cutoff", "direction", "hr", "hr_low", "hr_high",
                   "p.value", "p.perm")]
rownames(cut_out) <- NULL
cut_out[, c("hr", "hr_low", "hr_high")] <-
  round(cut_out[, c("hr", "hr_low", "hr_high")], 2)
cut_out[, c("p.value", "p.perm")] <-
  format(cut_out[, c("p.value", "p.perm")], digits = 2)
show_tab(cut_out, caption = "Maximally selected cut points for the two best
composites, with the nominal log-rank p-value and its permutation correction.")

# `p.value` is the nominal log-rank p-value; `p.perm` is the same test re-run on
# permuted data 999 times, and it is the number to quote, because the cut point
# was chosen to maximise that very statistic. Both composites clear the
# correction. Where `p.perm` comes back at 0.001 it has hit the resolution of 999
# permutations -- no permutation matched the observed statistic -- and should be
# written as "p below 0.002" rather than as a decimal that suggests more precision
# than the number of permutations can support.

# ---- score -------------------------------------------------------
score  <- combine_score(case_pairs, cut)
strata <- group_survival(pfs_time, pfs_event, score$score)
show_tab(strata$groups, caption = "Risk strata from the combined score.")
show_tab(transform(strata$logrank,
                   p.value = format(p.value, digits = 2)),
         caption = "Log-rank test across the three strata.")

# ---- fig-km ------------------------------------------------------
# 图尺寸(inches): width=6.6, height=5.6
# 图注: Progression-free survival by combined-score group. Numbers at risk are
# shown under the panel; the log-rank p-value is the overall test across the
# three groups.
## The combined score is 0, 1 or 2 markers past their cut point; a named
## factor reads better on the figure than the bare integers.
risk_grp <- factor(score$score, levels = 0:2,
                   labels = c("Low risk", "Intermediate risk", "High risk"))
km <- plot_km(pfs_time, pfs_event, risk_grp, risk_table = TRUE,
              palette = pal_brbg(3), theme = theme_icare(base_size = 11),
              xlab = "Months", ylab = "Progression-free survival")

# The score splits the cohort three ways with a log-rank p-value of
# `r format(attr(km, "logrank")$p.value, digits = 2)`, and the median time to
# progression falls from
# `r round(attr(km, "median")["Intermediate risk"], 1)` months in the middle
# group to `r round(attr(km, "median")["High risk"], 1)` in the high group. The low-risk
# group never reaches a median, which is not a missing value -- it is the
# finding, and the numbers at risk underneath are what make that legible rather
# than suspicious.

# ---- fig-forest --------------------------------------------------
# 图尺寸(inches): width=7.5, height=3.8
# 图注: Hazard ratios for progression-free survival, unadjusted (left) and
# adjusted for stage, grade and age (right). Estimates and 95% confidence
# intervals are printed beside each row.
ct <- cox_table(case_pairs, pfs_time, pfs_event,
                covariates = covariates,
                candidates = prog$name[1:2],
                label = c(advanced_stage = "Advanced stage",
                          high_grade = "High grade",
                          age = "Age, per year",
                          stats::setNames("Top composite, per SD", prog$name[1]),
                          stats::setNames("Second composite, per SD", prog$name[2])))
plot_forest(ct, show_p = TRUE, theme = theme_icare(base_size = 11))

# Two panels, the same estimates unadjusted on the left and adjusted on the
# right, which is the layout the clinical literature uses for exactly this
# claim. The covariates sit in the table too, so the figure shows the
# adjustment rather than asserting it: staging dominates the univariable
# column, and the composites keep their intervals away from 1 in the adjusted
# one.

# ---- calibration -------------------------------------------------
# 图注: Calibration of the fitted composite on the held-out third of the cohort.
# Predicted risk is plotted against observed risk in five equal-size bins; the
# diagonal is perfect calibration.
## Calibration and decision curves are only worth looking at out of sample,
## so the model is fitted on two thirds and assessed on the rest.
hold  <- sample(seq_len(nrow(cbc)), size = round(nrow(cbc) / 3))
train <- setdiff(seq_len(nrow(cbc)), hold)

z_train <- as.numeric(scale(pairs$MPV_div_PDW[train]))
fit <- stats::glm(y[train] ~ z_train, family = binomial)
centre <- mean(pairs$MPV_div_PDW[train])
spread <- stats::sd(pairs$MPV_div_PDW[train])
pred <- stats::plogis(unname(stats::coef(fit)[1] +
                               stats::coef(fit)[2] *
                                 (pairs$MPV_div_PDW[hold] - centre) / spread))
auc_test <- auc_1(pred, y[hold])
plot_calibration(pred, y[hold], n_bins = 5L, theme = theme_icare(base_size = 11))

# Held-out AUC is `r round(auc_test, 3)`, against `r round(ranked$auc[1], 3)` on
# the full cohort -- the expected shrinkage, and the reason a screening AUC
# should never be the quoted one. The calibration plot shows the model tracking
# the diagonal.

# ---- fig-dca -----------------------------------------------------
# 图注: Decision curve for the held-out third of the cohort: net benefit of
# acting on the model against the two default strategies, across the range of
# threshold probabilities where a clinician might act.
plot_dca(pred, y[hold],
         palette = c(Model = "#8C510A", `Treat all` = "#7F7F7F",
                     `Treat none` = "#01665E"),
         theme = theme_icare(base_size = 11))

# The decision curve puts the model above both "treat all" and "treat none"
# across the range of thresholds where a clinician would plausibly act, which is
# the only one of these figures that asks whether acting on the prediction
# helps a patient.

# ## Nine analyses, one call

# Everything from the prognostic section onwards was assembled by hand: a hazard
# ratio in one chunk, a cut point in another, a concordance comparison somewhere
# else. Nine of those pieces are the follow-up table a paper on a single marker
# needs, and they all want the same patients, the same seed and the same cut
# settings. Written out one at a time, the same four arguments get typed eight
# times, and the settings that must agree -- how few patients a group may hold,
# how many permutations back the cut point -- are exactly the ones that drift
# apart when they are repeated.

# `cox_profile()` takes the arguments once and returns the nine results as one
# object. Rows are dropped once, so all nine describe the same patients, and
# every component is handed the same seed, so each number is the one the
# individual function would have returned.

# ---- profile -----------------------------------------------------
prof <- cox_profile(
  case_pairs[[win_prog]], pfs_time, pfs_event,
  label      = prog$expr[1],
  covariates = covariates,
  by         = data.frame(sex = case$sex),
  n_boot     = 500, n_perm = 1000, seed = 1
)
hz <- prof$hazard; qz <- prof$quartiles; rc <- prof$rcs
inc <- prof$increment; op <- prof$optimism; cu <- prof$cutoff
st <- prof$stability; sg <- prof$subgroup
prof

# The block reads top to bottom like the table it is. All
# `r prof$n` patients and all `r prof$n_events` progression events appear in
# every line of it; the hazard ratios are per standard deviation, because the
# composite is a difference of a percentage and a concentration and its raw unit
# means nothing. The adjusted hazard ratio is
# `r sprintf("%.2f", hz$hr_adj)` (`r sprintf("%.2f", hz$adj_low)`-`r sprintf("%.2f", hz$adj_high)`)
# per SD against `r sprintf("%.2f", hz$hr_uni)` (`r sprintf("%.2f", hz$uni_low)`-`r sprintf("%.2f", hz$uni_high)`)
# unadjusted -- a higher value of the absolute difference goes with *lower*
# progression risk, which is the direction the next two lines confirm: the top
# quarter sits at `r sprintf("%.2f", qz$table$hr[nrow(qz$table)])`
# (`r sprintf("%.2f", qz$table$hr_low[nrow(qz$table)])`-`r sprintf("%.2f", qz$table$hr_high[nrow(qz$table)])`)
# against the bottom quarter, with a trend of
# `r sprintf("%.2f", qz$hr_trend)` per quartile step.

# The spline line is the one that licenses the rest of the table: a non-linearity
# p-value of `r sprintf("%.3f", rc$p_nonlinear)` says the dose-response is a
# straight line on the log-hazard scale, so a single hazard ratio per SD is a
# fair summary and no curve has to be drawn. Had that number been small, the
# per-SD column would be a convenient fiction and the figure mandatory.

# ---- profile-table -----------------------------------------------
prof_tbl <- summary(prof)
show_tab(utils::head(prof_tbl[, c("component", "metric", "display")], 10L),
         caption = "The first ten rows of `summary(prof)`. One row per number:
`display` is the formatted value that goes into the table, `value` the number
behind it for anything that still has to be computed.")

# `summary()` is the whole battery as a long table -- `r nrow(prof_tbl)` rows
# here -- which is what a manuscript table needs and what inline text should
# quote from rather than retype.

# Two lines in the block are worth holding against the sections above. The
# increment is `r sprintf("%+.3f", inc$delta)`
# (`r sprintf("%+.3f", inc$delta_low)` to `r sprintf("%+.3f", inc$delta_high)`)
# with a bootstrap p of `r format(inc$p_boot, digits = 2)`, and that is the same
# `r sprintf("%+.3f", c_both - c_stage)` the hand-computed chunk produced from
# two `coxph` fits: the profile is a convenience, not a second analysis. The
# optimism is `r sprintf("%.3f", op$optimism)` here rather than zero, because
# this model has three covariates to fit, which is the point made earlier -- the
# correction tracks the number of parameters, not the quality of the marker.

# ---- fig-profile-panel -------------------------------------------
# 图尺寸(inches): width=9.2, height=7.2
# 图注: The four panels a follow-up analysis is read from, drawn from one
# object: the restricted cubic spline with the cut point marked, survival
# above and below that cut point with numbers at risk, Schoenfeld residuals
# against time for the proportional hazards check, and the distribution of cut
# points chosen in 500 bootstrap replicates.
plot(prof, "all", theme = theme_icare(base_size = 10))

# Four panels, one call. The spline is flat enough to be drawn as a straight
# line, which is what the non-linearity test said. The Kaplan-Meier split sits at
# `r sprintf("%.2f", cu$cutoff)`, and it is the low side that progresses faster:
# a hazard ratio of `r sprintf("%.2f", cu$hr)` for low against high. The split is
# only as good as the cut, so the fourth panel shows where that cut would have
# landed in `r st$n_boot` resamples of the same cohort.

# That fourth panel is the uncomfortable one: only
# `r sprintf("%d%%", round(100 * st$share))` of the replicates chose a cut within
# `r sprintf("%.2f", st$tol_abs)` of the observed one, and the middle 95% of the
# replicate cuts runs from `r sprintf("%.1f", st$ci_low)` to
# `r sprintf("%.1f", st$ci_high)`. The dichotomy is a description of this cohort,
# not a threshold another cohort would find. The effect it dichotomises is
# stable -- the hazard ratio holds its sign and rough size in every replicate --
# so the split belongs in the paper as a way of drawing the curves, and the
# per-SD hazard ratio belongs in the abstract.

# ---- fig-profile-forest ------------------------------------------
# 图尺寸(inches): width=7.6, height=3.0
# 图注: The same marker within each sex, dichotomised at the cut point the
# profile chose, with the overall estimate above them. The interaction test is
# printed in the group header; the two subgroup estimates are drawn on one
# axis so that their intervals can be compared directly.
plot(prof, "forest", theme = theme_icare(base_size = 11))

# The subgroup line of the profile answers whether the effect is the same in both
# sexes, and here it is: a hazard ratio for high against low of
# `r sprintf("%.2f", sg$hr[which(sg$level == "Female")])` in women against
# `r sprintf("%.2f", sg$hr[which(sg$level == "Male")])` in men, interaction
# p = `r sprintf("%.3f", sg$p_interaction[!is.na(sg$p_interaction)][1])`. A null
# interaction is a weak statement -- with
# `r sg$n[which(sg$level == "Female")]` women it is a test with little power to
# detect a difference -- but it is the statement the data support, and the
# alternative of reporting two subgroup hazard ratios as if they differed would
# be reading noise.

# The object is also the record of how it was made. `prof$settings` holds the
# `n_boot`, `n_perm`, `seed` and `knots` actually used, which is the sentence a
# methods paragraph needs, and the whole object survives `saveRDS()` with its
# data frame and fitted models, so every number in the text can be pulled from
# the file rather than from a console log.

# ---- profile-agrees ----------------------------------------------
again_inc <- cox_increment(case_pairs[[win_prog]], pfs_time, pfs_event,
                           base = covariates, n_boot = 500, seed = 1)
again_cut <- cutoff_survival(case_pairs[[win_prog]], pfs_time, pfs_event,
                             n_perm = 1000, seed = 1)
c(delta_c       = identical(prof$increment$delta, again_inc$delta),
  cut_point     = identical(prof$cutoff$cutoff, again_cut$cutoff),
  permutation_p = identical(prof$cutoff$p.perm, again_cut$p.perm))

# Three `TRUE`s, which is the property that makes the function safe to use
# instead of the long form: the same seed buys the same numbers, not merely
# similar ones.

# ---- profile-status ----------------------------------------------
prof_state <- prof$status
prof_state$message[is.na(prof_state$message)] <- ""
show_tab(prof_state, caption = "The status table: one row per component, with
the state it ended in and, when a component could not be estimated, the message
from the function underneath it.")

# All nine read `ok` here. The table exists for the runs where they do not: a
# stratum too small to fit, a spline that will not converge or a stratifier with
# one level is recorded as `failed` with the original message, and the other
# eight components still run. A component whose arguments were never supplied is
# recorded as `skipped` instead, which is a different thing and is kept separate
# -- `skip = "subgroup"` drops one deliberately, and because the seed does not
# depend on a component's position, the other eight numbers do not move.

# ## Nine analyses, one at a time

# `cox_profile()` is a convenience over nine exported functions, and the
# convenience is worth having only if the parts remain usable on their own. They
# do, and there are two reasons to reach for them. One is cost: a reanalysis that
# needs the spline and nothing else should not pay for 1000 permutations of a cut
# point it will not quote. The other is that reading a profile output is easier
# once each line has been produced by a function whose arguments are visible.

# ---- one-setup ---------------------------------------------------
marker <- case_pairs[[win_prog]]

# `cox_quartiles()` is the dose-response table in its crudest and most persuasive
# form: four groups, the bottom quarter as reference, a trend test across them.
# Nothing is assumed about the shape of the relationship, which is exactly why it
# is the table to show before any spline.

# ---- one-quartiles -----------------------------------------------
qt <- cox_quartiles(marker, pfs_time, pfs_event, covariates = covariates,
                    label = prog$expr[1])
qt_tab <- qt$table
qt_tab[, c("hr", "hr_low", "hr_high")] <- round(qt_tab[, c("hr", "hr_low", "hr_high")], 2)
show_tab(qt_tab, caption = "Progression-free survival by quarter of the
composite, adjusted for stage, grade and age. The bottom quarter is the
reference; the last row tests the trend across quarters.")

# The three hazard ratios fall in order, from
# `r sprintf("%.2f", qt$table$hr[2])` in the second quarter to
# `r sprintf("%.2f", qt$table$hr[4])` in the top one, and the trend test gives
# p = `r sprintf("%.3f", qt$p_trend)`. A monotone table like this is a stronger
# statement than any single comparison, because it cannot be produced by one
# unlucky group.

# `cox_rcs()` asks the question the quarters cannot: is the log-hazard straight?
# The answer is in two p-values, and the second is the one that licenses every
# per-SD hazard ratio in this document.

# ---- one-rcs -----------------------------------------------------
rcs <- cox_rcs(marker, pfs_time, pfs_event, covariates = covariates, knots = 4L,
               label = prog$expr[1])
round(c(overall = rcs$p_overall, non_linear = rcs$p_nonlinear), 3)

# ---- fig-one-rcs -------------------------------------------------
# 图尺寸(inches): width=6.8, height=4.4
# 图注: The restricted cubic spline for the composite with four knots, adjusted
# for stage, grade and age. The shaded band is the pointwise 95% confidence
# interval; the vertical line is the cut point the profile chose, drawn here
# only to locate it on the same axis as the curve.
plot_rcs(rcs, cut = prof$cutoff$cutoff[1], theme = theme_icare(base_size = 11))

# The overall test says the marker carries information
# (p = `r sprintf("%.3f", rcs$p_overall)`), and the non-linearity test says the
# information is linear on the log-hazard scale
# (p = `r sprintf("%.3f", rcs$p_nonlinear)`). Those two together are what make
# a single number per standard deviation a fair summary. With
# `r length(rcs$knots)` knots there is enough flexibility to bend, and the curve
# does not use it; a reader who wants to see the test fail should refit with
# `knots = 5L` on a marker whose effect is concentrated at one end.

# `cox_optimism()` is the correction for having chosen the marker on the same
# patients the model is fitted to. It fits, bootstraps, refits in each replicate
# and reports the difference between the apparent and the validated concordance.

# ---- one-optimism ------------------------------------------------
opt <- cox_optimism(marker, pfs_time, pfs_event, covariates = covariates,
                    n_boot = 500L, seed = 1)
show_tab(data.frame(apparent  = round(opt$c_apparent, 3),
                    corrected = round(opt$c_corrected, 3),
                    optimism  = round(opt$optimism, 3),
                    replicates = opt$n_boot),
         caption = "Apparent and bootstrap-corrected concordance of the
adjusted model, and the optimism that separates them.")

# The optimism is `r sprintf("%.3f", opt$optimism)`, small because the model has
# four parameters and 157 events; the correction scales with parameters per event,
# not with how the marker was found. What it does **not** cover is the search over
# `r format(n_pairs, big.mark = ",")` candidates, which is a different and much
# larger correction -- that one was the subject of "How much of the winner is the
# search?".

# `ph_cox()` is the proportional hazards check, on the scaled Schoenfeld residuals
# rather than on a visual impression of the survival curves.

# ---- one-ph ------------------------------------------------------
ph <- ph_cox(marker, pfs_time, pfs_event, covariates = covariates,
             label = prog$expr[1])
ph_tab <- ph$table
ph_tab$chisq   <- round(ph_tab$chisq, 2)
ph_tab$p.value <- format(ph_tab$p.value, digits = 2)
show_tab(ph_tab, caption = "Scaled Schoenfeld residuals against time, one row
per term, with the global test in the last row.")

# ---- fig-one-ph --------------------------------------------------
# 图尺寸(inches): width=6.8, height=5.2
# 图注: Scaled Schoenfeld residuals against transformed follow-up time, one
# panel per term, with a loess trend. A trend away from the horizontal is what
# a proportional hazards violation looks like; the panel titles carry the per-
# term p-values, and the global test is what decides whether the departure is
# larger than sampling noise.
plot_ph(ph, theme = theme_icare(base_size = 11))

# The global p-value is
# `r format(ph$table$p.value[ph$table$term == "GLOBAL"], digits = 2)`, so the
# per-SD hazard ratio can be reported as one number. The marker's own row is the
# largest contributor (`r format(ph$table$p.value[ph$table$term == "score"], digits = 2)`),
# which is worth stating: the assumption is not rejected, but it is not
# comfortably met either, and at
# `r format(ph$table$p.value[ph$table$term == "score"], digits = 2)` it should not
# be described as verified.

# `cutoff_stability()` re-runs the *selection* in each bootstrap replicate, not
# the statistic at a fixed cut. The distinction is the whole point: the second
# would be narrow and reassuring, the first is wide and honest.

# ---- one-stability -----------------------------------------------
stab <- cutoff_stability(marker, pfs_time, pfs_event, n_boot = 500L, seed = 1,
                         label = prog$expr[1])
round(c(cut = stab$cutoff, share = stab$share,
        low = stab$ci_low, high = stab$ci_high), 2)

# ---- fig-one-stability -------------------------------------------
# 图尺寸(inches): width=6.4, height=4.0
# 图注: Cut points chosen in 500 bootstrap replicates of the cohort, with the
# observed cut marked. The spread is the spread of the choice, not of a fixed
# threshold under sampling.
plot_cutoff_stability(stab, theme = theme_icare(base_size = 11))

# Only `r sprintf("%d%%", round(100 * stab$share))` of the
# `r stab$n_boot` replicates land within `r sprintf("%.2f", stab$tol_abs)` of the
# observed cut, and the middle 95% spans `r sprintf("%.1f", stab$ci_low)` to
# `r sprintf("%.1f", stab$ci_high)`. The dichotomy describes this cohort. It is a
# defensible way to draw two curves and an indefensible way to define a threshold
# for the next patient.

# `cox_subgroup()` is the interaction test, and it takes the cut point as an
# argument rather than choosing its own, so that the subgroup estimates are on the
# same dichotomy as the main analysis.

# ---- one-subgroup ------------------------------------------------
sg_one <- cox_subgroup(marker, pfs_time, pfs_event,
                       by = data.frame(sex = case$sex),
                       covariates = covariates, cut = prof$cutoff$cutoff[1])
sg_one

# The two estimates sit at
# `r sprintf("%.2f", sg_one$hr[sg_one$level == "Female"])` in women and
# `r sprintf("%.2f", sg_one$hr[sg_one$level == "Male"])` in men, with an
# interaction p of `r sprintf("%.3f", sg_one$p_interaction[!is.na(sg_one$p_interaction)][1])`.
# Reporting them separately without that p-value would be the common error: two
# numbers that differ by more than their rounding error look like a difference,
# and this test is the only thing that says whether they are one.

# `cox_strata()` answers a neighbouring question. Adjusting for grade and
# stratifying on it are not the same model -- the first estimates a grade effect,
# the second refuses to and lets each stratum have its own baseline hazard -- and
# when the two agree, grade is not confounding the marker.

# ---- one-strata --------------------------------------------------
stx <- cox_strata(marker, pfs_time, pfs_event, strata = case$grade,
                  covariates = covariates, label = prog$expr[1])
stx

# Two rows, `r sprintf("%.2f", stx$hr[1])` for the covariate model and
# `r sprintf("%.2f", stx$hr[2])` for the stratified one, on
# `r stx$strata_levels[1]` grade strata. The agreement is the finding:
# if grade were doing the work, the stratified estimate would move away from the
# null and the covariate estimate would not.

# `compare_c_index()` is not one of the nine. It compares several markers on the
# same patients with paired bootstrap differences, which is the right test when
# the question is "which of these three should be measured" rather than "does
# adding this one help".

# ---- one-cindex --------------------------------------------------
cx <- compare_c_index(
  composite = marker,
  stage     = as.numeric(scale(covariates$advanced_stage)),
  age       = covariates$age,
  time = pfs_time, status = pfs_event,
  labels = c("Composite", "Stage", "Age"),
  n_boot = 500L, seed = 1
)
cx

# The composite is printed as `(reversed)` because its high values go with longer
# survival; the orientation is chosen from the data, so nothing has to be negated
# by hand and nothing is silently compared in the wrong direction. Its C-index is
# `r sprintf("%.3f", cx$c_index$c_index[1])` against
# `r sprintf("%.3f", cx$c_index$c_index[2])` for stage, and the paired difference
# is `r sprintf("%+.3f", cx$delta$delta[1])` in stage's favour with a bootstrap
# p of `r format(cx$delta$p.value[1], digits = 2)`. That is the honest version of
# the claim: on its own the composite does not beat staging. The
# `r sprintf("%+.3f", c_both - c_stage)` earlier in the document is a different
# quantity -- what the composite adds to a model that already contains stage,
# grade and age -- and the two are often confused in the literature.

# Nine functions were called in this section, and every one of them returns the
# number the profile reported:

# ---- one-agrees --------------------------------------------------
c(quartile_hr = isTRUE(all.equal(unname(qt$table$hr),
                                 unname(prof$quartiles$table$hr))),
  spline_curve = isTRUE(all.equal(rcs$p_nonlinear, prof$rcs$p_nonlinear)),
  optimism     = isTRUE(all.equal(opt$optimism, prof$optimism$optimism)),
  ph_global    = isTRUE(all.equal(ph$table$p.value[ph$table$term == "GLOBAL"],
                                  prof$ph$table$p.value[prof$ph$table$term == "GLOBAL"])),
  cut_share    = isTRUE(all.equal(stab$share, prof$stability$share)),
  cut_interval = isTRUE(all.equal(c(stab$ci_low, stab$ci_high),
                                  c(prof$stability$ci_low, prof$stability$ci_high))))

# All six are `TRUE`. The profile is a way of not retyping the arguments, and
# nothing more than that: it does not reimplement a model, choose a different cut
# point or use a different seed from the one it was given.

# ## What this example shows

# * **Combination beats single measurement, by a measurable amount.** The best
#   pair raises the AUC from `r round(base_auc, 3)` to
#   `r round(ranked$auc[1], 3)` on the same 591 samples, with a
#   multiplicity-adjusted p-value that is not in question.
# * **The gain is the number to read.** `r n_beat` of
#   `r format(nrow(ranked), big.mark = ",")` candidates improve on the best
#   single measurement at all. Without that column, a composite that merely
#   restates its own parent looks like a discovery.
# * **Where a candidate was computable is part of the result.** The wider panel
#   produces a leader at `r round(wide_ranked$auc[1], 4)` that was scored on
#   `r wide_ranked$n_control[1]` controls, and `coverage` reports that beside
#   every AUC. Constraining the screen with `min_coverage = 0.9` keeps
#   `r ncol(guarded)` of `r format(ncol(wide_all), big.mark = ",")` candidates
#   and returns the same winner the blood-count screen found.
# * **The engine does not supply clinical judgement.** It found a dimensionally
#   coherent `MPV / PDW` inside the blood-count panel and a meaningless
#   `NEU_pct - TP` in the wider one. Telling those apart, noticing that a
#   measurement absent from the healthy arm cannot be compared across arms, and
#   leaving the second one unquoted are the analyst's job.
# * **Prognosis is a different question with a smaller answer.** The composite
#   adds `r sprintf("%+.3f", c_both - c_stage)` to the C-index of stage, grade
#   and age, and at 36 months it is indistinguishable from haemoglobin alone
#   (`r round(td_cmp$delta[td_cmp$comparison == "|NEU% - HGB| vs HGB"], 3)` AUC
#   points, 95% CI `r round(td_cmp$ci_low[td_cmp$comparison == "|NEU% - HGB| vs HGB"], 3)`
#   to `r round(td_cmp$ci_high[td_cmp$comparison == "|NEU% - HGB| vs HGB"], 3)`).
#   That is worth reporting and not worth overselling. A method that returned a
#   spectacular answer to both questions would be the thing to distrust.
# * **The follow-up table is one call, not nine.** `cox_profile()` runs the nine
#   analyses on one set of rows with one seed, so the per-SD hazard ratio, the
#   quartile trend, the spline, the increment, the optimism, the proportional
#   hazards test, the cut point, its stability and the subgroup interaction
#   cannot quietly disagree about who was analysed. Its two load-bearing numbers
#   here are a non-linearity p of `r sprintf("%.3f", rc$p_nonlinear)`, which
#   licenses the per-SD summary, and a cut that reproduces in
#   `r sprintf("%d%%", round(100 * st$share))` of resamples, which confines the
#   dichotomy to the figures.
# * **The number to quote is the procedure's, not the winner's.** A closed-form
#   candidate has no fitted parameters, so there is nothing inside it to
#   overfit; the bias is in the choice, and it is reported as the gap between
#   `auc_full` and the nested estimate rather than as a column of zeros.
#   Re-selecting inside cross-validation returns
#   `r round(cv$nested[["auc"]], 3)` (sd `r round(cv$nested[["sd"]], 3)`) against
#   `r round(cv$candidates$auc_full[1L], 3)` on the full data. The largest AUC the
#   same search space reaches under a permuted outcome is
#   `r round(null_q[3L], 3)`. Those two belong in the abstract; the stability
#   (`r round(100 * cv$stability)`%) belongs beside them as a description of the
#   ranking rather than as its justification. None of the four is in the tables a
#   screening tool prints by default.

# The 89 samples of the validation cohort in the source workbook carry no
# laboratory panel, so nothing here is externally validated, and the cut point
# was chosen and evaluated on the same 352 patients with only a permutation
# correction standing in for a second cohort. A prospective cohort with the same
# panel run on the same instrument is the study this example sets up, not the
# study it performs.
