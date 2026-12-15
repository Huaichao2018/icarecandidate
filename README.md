# icarecandidate

<p align="justify">Systematic derivation and screening of composite clinical indicators.</p>

<p align="center">
  <img src="inst/extdata/1.png" alt="icarecandidate logo" width="112">
</p>

## The idea

<p align="justify">Clinical data sets usually contain a modest number of routine measurements — blood counts, chemistry panels, anthropometrics — that get analysed one at a time. But some of the most useful prognostic markers in the literature are combinations of those measurements.</p>

<p align="justify">The neutrophil-to-lymphocyte ratio (NLR) is the canonical example. Neither count is especially informative on its own; the ratio is. It often outperforms either parent, and it stays legible: a clinician can look at it and reason about "too many neutrophils relative to lymphocytes".</p>

<p align="justify">That combination is not magic, and it is not unique. It is one entry in a search space that is easy to enumerate: take every pair (or triple) of indicators, apply a catalogue of operators, and see what survives. `icarecandidate` does that enumeration, and — importantly — keeps a record of where each candidate came from, so anything that survives screening can still be explained.</p>

## Installation

```r
# install.packages("remotes")
remotes::install_github("Huaichao2018/icarecandidate")
```

## Low-throughput use in the browser

<p align="justify">For a modest number of indicators, nothing needs to be installed: the <a href="https://huaichao2018.github.io/icarecandidate/">icarecandidate web app</a> runs the derivation engine in the browser. Start from the built-in `iris` example or upload your own CSV/TSV, combine the numeric columns two or three at a time, inspect the formula and explanation behind each candidate, and download the derived indicators. It is the same closed-form operator catalogue as the package: `tools/build_web.R` embeds the `R/` sources into `docs/index.html`, which is what the site serves.</p>

## Quick start

```r
library(icarecandidate)

# 1. Wrap the raw table
stat_obj <- create_stat(raw.data = labs, info.data = clinical, group_col = "group")

# 2. Expand into composite indicators (all pairs x all operators)
stat_obj <- derive_candidates(stat_obj, arity = 2L)

# 3. Rank against the outcome
ranked <- rank_derived(stat_obj, y = stat_obj@info.data$group)

# 4. Inspect the winner
explain_derived(stat_obj, ranked$name[1])
```

## Supplementary scripts

<p align="justify">Supplementary scripts are available at <a href="https://zenodo.org/records/25220505">Zenodo (record 25220505)</a>.</p>

### Reproducing the published indices

```r
derive_preset(blood_counts)
#   NLR  PLR  LMR  MLR  NPR  ELR  BLR   SII  SIRI
```

### A real dataset to try it on

<p align="justify">The package ships `utuc_plasma`: 591 plasma samples from a proteogenomic study of upper tract urothelial carcinoma (PMID 37633276) — 239 healthy controls and 352 patients, with 52 routine laboratory measurements and follow-up for the patients. The panel is not uniformly observed, and the vignette makes that the point: the 23 blood counts are complete for every sample, while the biochemistry half is close to absent from the healthy arm — fifteen assays were never run on a control, four were run on two controls out of 239, and the six best-covered ones still lack a value in 172 of 239 — so a composite built from total serum protein is defined on 354 samples of which 352 are patients. The vignette runs the full workflow on the frame it builds from the published supplementary table — which also ships in `inst/extdata`, so the derivation can be checked against `data-raw/make-utuc-plasma.R` — and asks the only question that matters for this kind of engine: does the best combination actually beat the best single measurement?</p>

```r
data(utuc_plasma)
vignette("utuc-composite-indices")
```

### House style for the figures

<p align="justify">Every `plot_*()` function accepts a `theme` and (where colour matters) a `palette`, so a document can fix its look once instead of at every call:</p>

```r
library(ggprism)
theme_icare <- function() ggprism::theme_prism(base_fontface = "plain")
plot_roc(x, y, theme = theme_icare())
```

### Prognostic outcome

<p align="justify">When the outcome is survival rather than a group label, screen with Cox regression instead of the AUC:</p>

```r
stat_obj <- derive_candidates(stat_obj, arity = 2L)
prog <- cox_derived(stat_obj, time = fu$time, status = fu$status)
head(prog[, c("name", "expr", "hr", "hr_low", "hr_high", "p.adjust", "c_index")])
```

<p align="justify">Hazard ratios are reported per one standard deviation, because raw derived indicators sit on wildly different scales and a per-unit HR is not comparable across candidates.</p>

### From a candidate to a paper table

<p align="justify">The rest of the workflow follows the structure of the clinical literature on composite inflammation indices:</p>

```r
# 1. pick the cut point (maximally selected log-rank, permutation-corrected)
cut <- cutoff_survival(stat_obj, time, status, candidates = prog$name[1:2])

# 2. binarise and sum into a combined score, as in "NLR combined with PLR"
score <- combine_score(stat_obj, cut)
group_survival(time, status, score$score)

# 3. univariable and multivariable hazard ratios side by side
cox_table(stat_obj, time, status, covariates = clinical[, c("age", "stage")],
          candidates = prog$name[1:2])
```

### The whole battery in one call

<p align="justify">Nine of those analyses ask the same four arguments --- the score, the time, the event indicator and the adjustment set --- and each one needs its own seed for its own bootstrap. `cox_profile()` takes the four arguments once:</p>

```r
p <- cox_profile(stat_obj, time, status,
                 candidate   = prog$name[1],          # or NULL to screen
                 covariates  = clinical[, c("age", "stage")],
                 by          = clinical[, "sex", drop = FALSE],
                 n_boot = 500, n_perm = 1000, seed = 2026)
p
#> <icare_profile>  NEU_sub_HGB
#>   NEU - HGB
#>   n = 352, events = 108 (31%)   adjusted for age, sex
#>   hazard ratios per standard deviation
#>   Adjusted HR                 1.55 (1.27-1.88)   P<0.001
#>     univariable               1.57 (1.31-1.88)   P<0.001
#>   Q4 vs Q1                    2.62 (1.43-4.82)   trend P<0.001
#>   Non-linearity (4 knots)     P=0.971   overall P<0.001
#>   Increment over base         dC +0.071 (+0.017 to +0.136)   LR P<0.001
#>   Optimism-corrected C        0.632   apparent 0.644, optimism 0.012
#>   Proportional hazards        global P=0.641
#>   Cut point                   -123.25   P<0.001   HR 2.33 (1.59-3.42)
#>   Cut stability               38% of 500 replicates within 0.10 IQR
#>   Interaction (sex)           P=0.992
```

<p align="justify">The object holds the nine results under `p$hazard`, `p$quartiles`, `p$rcs`, `p$increment`, `p$optimism`, `p$ph`, `p$cutoff`, `p$stability` and `p$subgroup`, and a `p$status` table saying which components ran and why any that did not were left out. `summary()` turns the whole thing into one long table, which is what a manuscript table is assembled from:</p>

```r
summary(p)
#> <summary.icare_profile>  NEU_sub_HGB
#>   hazard
#>     HR per SD (adjusted)               1.55 (1.27-1.88)
#>     p (adjusted)                       <0.001
#>   rcs
#>     p overall                          <0.001
#>     p non-linear                       0.971
#>   ...

# the plot method returns one panel, or draws a 2 x 2 of the four figures
plot(p, "rcs")     # ggplot, so ggsave() works
plot(p, "all")     # spline, Kaplan-Meier, Schoenfeld, bootstrap cuts
```

<p align="justify">Save it with `saveRDS()` if the models take a while: the object carries the fitted models and the analysis frame, so `print()`, `summary()` and `plot()` all keep working after `readRDS()`.</p>

### Writing it up

<p align="justify">Once a candidate has survived screening, the remaining work is conventional, so the package ships the conventional figures and tables:</p>

```r
# baseline characteristics, one column per group, with the test named
table_one(clinical, group = "group")

# the diagnostic figure: ROC curves with AUC and its confidence interval
plot_roc(stat_obj, y, top_n = 3)

# the prognostic figure: Kaplan-Meier with a numbers-at-risk table
plot_km(time, status, score$score, risk_table = TRUE)

# the effect-size figure: hazard ratios with intervals, single or side by side
plot_forest(cox_table(stat_obj, time, status, covariates = clinical))

# does the indicator actually separate the groups?
plot_compare(stat_obj, ifelse(y == 1, "Case", "Control"), top_n = 2)

# is a model fitted on the candidate calibrated, and does acting on it help?
plot_calibration(fitted_probability, y)
plot_dca(fitted_probability, y)
```


## What it does

| Step                 | Function                                         | Purpose                                                         |
| -------------------- | ------------------------------------------------ | --------------------------------------------------------------- |
| Wrap                 | `create_stat()`                                  | Raw matrix + metadata into a `IcareStat` object                 |
| Plan                 | `derive_plan()`                                  | Enumerate the search space without computing it                 |
| Operators            | `derive_ops()`                                   | The operator catalogue, by tier and by monotone family          |
| Expand               | `derive_candidates()`                            | Every pair or triple through every operator                     |
| Rebuild              | `apply_derived()`                                | Recompute chosen candidates for new samples from the ledger     |
| Explain              | `derive_book()` / `explain_derived()`            | Provenance of each candidate                                    |
| Screen (diagnosis)   | `rank_derived()`                                 | Rank by univariate AUC, with BH adjustment                      |
| Compare with parents | `compare_auc()` / `auc_ci()`                     | Paired DeLong test and interval against a parent measurement    |
| Screen (prognosis)   | `cox_derived()`                                  | Rank by univariate Cox p-value, with HR and C-index             |
| Compare              | `compare_auc()`                                  | Paired DeLong test between two scores on the same samples       |
| Compare (time)       | `compare_auc_time()`                             | Paired bootstrap difference between two time-dependent AUCs     |
| Interval             | `auc_ci()`                                       | Confidence interval for one AUC, DeLong or bootstrap            |
| Selection bias       | `validate_derived()`                             | Re-select inside cross-validation; nested AUC and the gap       |
| Select               | `select_derived()`                               | Keep the worthwhile candidates                                  |
| Cut point            | `cutoff_diagnosis()` / `cutoff_survival()`       | Youden index / maximally selected log-rank                      |
| Cut-point stability  | `cutoff_stability()` / `plot_cutoff_stability()` | Bootstrap distribution of a data-derived cut, and its plot      |
| Binarise             | `apply_cutoff()`                                 | Turn a continuous candidate into a 0/1 flag                     |
| Combine              | `combine_score()`                                | Sum binarised candidates into an ordered score                  |
| Stratify             | `group_survival()`                               | Per-group counts, medians and log-rank test                     |
| Report               | `cox_table()` / `report_candidates()`            | Univariable vs multivariable HR table                           |
| Quartiles            | `cox_quartiles()`                                | HR per quantile group, with a test for trend                    |
| Dose-response        | `cox_rcs()` / `plot_rcs()`                       | Restricted cubic spline, overall / linear / non-linear tests    |
| Added value          | `cox_increment()`                                | LR test, gain in C and its bootstrap interval over a base model |
| Optimism (model)     | `cox_optimism()`                                 | Bootstrap optimism-corrected concordance                        |
| PH assumption        | `ph_cox()` / `plot_ph()`                         | `cox.zph()` table and scaled Schoenfeld residuals               |
| Subgroups            | `cox_subgroup()`                                 | HR per stratum, interaction test, adjustment set recorded       |
| Compare C            | `compare_c_index()`                              | Harrell's C per marker, paired bootstrap differences            |
| Stratified baseline  | `cox_strata()`                                   | Covariate versus `strata()` fit, side by side                   |
| Whole profile        | `cox_profile()`                                  | The nine analyses above in one call, one object                 |
| Presets              | `derive_presets()` / `derive_preset()`           | Published composite indices                                     |
| Table 1              | `table_one()`                                    | Baseline characteristics, one column per group                  |
| ROC                  | `plot_roc()`                                     | ROC curves with AUC and confidence interval                     |
| ROC at a horizon     | `plot_roc_time()` / `auc_time()`                 | Time-dependent AUC for a survival outcome, IPCW-weighted        |
| Survival             | `plot_km()`                                      | Kaplan-Meier with numbers at risk and log-rank p                |
| Survival, compared   | `plot_km_compare()`                              | One Kaplan-Meier panel per dichotomised candidate               |
| Effect size          | `plot_forest()`                                  | Hazard ratios with intervals, single or two-panel               |
| Group contrast       | `plot_compare()`                                 | Box or violin by group, with the rank test p                    |
| Classification       | `plot_confusion()`                               | The 2 x 2 table behind a sensitivity and a specificity          |
| Calibration          | `plot_calibration()`                             | Predicted against observed risk, binary or survival             |
| Decision curve       | `plot_dca()`                                     | Net benefit against threshold probability                       |

## Two outcomes, two screens

<p align="justify">The screening rule follows the outcome, and mixing them up is the easiest mistake to make in this kind of analysis:</p>

| Outcome   | What you have          | Screen           | Headline statistic                |
| --------- | ---------------------- | ---------------- | --------------------------------- |
| Diagnosis | Group label, 0/1       | `rank_derived()` | AUC (Mann-Whitney), BH-adjusted p |
| Prognosis | Follow-up time + event | `cox_derived()`  | HR per SD, C-index, BH-adjusted p |

<p align="justify">Both report a `gain` column: the candidate's AUC or C-index minus the best value reached by any single original indicator. A combination that does not beat its own parents is hard to defend, however small its p-value.</p>

## Three numbers a screen owes you

<p align="justify">An AUC and a p-value are not enough to read a leaderboard, because both can be computed on a subset of the cohort and against the wrong null.</p>

```r
# 1. how many samples was this computed on, and how were they split?
r <- rank_derived(derived, y, min_group = 20L)
head(r[, c("expr", "auc", "n_used", "n_case", "n_control", "coverage")])

# 2. is it better than the best single measurement, on the same samples?
compare_auc(derived[[r$name[1]]], parent, y, labels = c("composite", "parent"))

# 3. how precisely is its own AUC pinned down?
auc_ci(derived[[r$name[1]]], y)
```

<p align="justify">Coverage. A candidate is scored on the rows where it is defined, so a composite built from a measurement that is missing in one arm is scored on the other arm — on a subset that is not the cohort. `n_case`, `n_control` and `coverage` make that visible, `min_group` refuses to score a candidate whose smaller group is too small to compare anything to, and `derive_candidates(min_coverage = 0.9)` removes such candidates before they are built. All three look only at the data, never at the outcome, so a member of the resulting candidate set cannot have been chosen for agreeing with `y`.</p>

<p align="justify">A paired test, not two intervals. Comparing a composite with its own parent by whether their confidence intervals overlap is the most common error in this literature. Two scores computed on the same samples are strongly correlated, so the variance of their difference is far smaller than the sum of their variances, and `compare_auc()` uses that paired DeLong covariance. It orients each score so that both discriminate in their better direction, and reports `n_used` for the rows where both are defined, because comparing a composite defined on 354 samples with a measurement defined on 591 is not a comparison of two scores.</p>

<p align="justify">Which direction, and what it costs. `auc_ci()`, `compare_auc()`, `auc_time()` and `compare_auc_time()` all take `orient = c("auto", "high", "low")`. `"auto"` — the default — reports `max(A, 1 - A)` and marks the flip in `reversed`; `"high"` and `"low"` fix the reading and let the area fall below 0.5, which is the right answer for a protective marker whose direction is the question. `"auto"` is not free: under the null the reported area is `E[max(A, 1 - A)]`, which is 0.543 on cohorts of 120 and 0.530 for a time-dependent horizon, and it never falls below 0.5, so "the AUC was 0.53" carries no evidence on its own. The interval keeps its two-sided coverage of 0.5 — it can only ever exclude 0.5 from above, so reading "the lower limit clears 0.5" as a one-sided test runs at 5%, not 2.5%.</p>


## Cut points carry a selection cost

<p align="justify">A cut point chosen to maximise a statistic is optimistically biased — try enough thresholds and one of them will look good by chance. Both `cutoff_diagnosis()` and `cutoff_survival()` therefore report the nominal `p.value` beside a permutation-corrected `p.perm`, obtained by repeating the whole selection on permuted data. Quote `p.perm` when the threshold came from the same cohort; its resolution is `1 / (1 + n_perm)`, so raise `n_perm` when you need a finer value than the default. On data with no association at all, the uncorrected diagnostic p rejects at roughly 30% under a nominal 5%, and the corrected one holds its level.</p>

<p align="justify">`cutoff` is always on the original scale of the indicator and `direction` records which side is high risk, so `apply_cutoff()` can act on it directly.</p>

<p align="justify">Both functions search every midpoint of the observed values by default (`n_cut = Inf`). A coarser grid is a speed knob, not a neutral one: it moves the selected cut and the p-value together. On the example cohort the old 40-point grid gave 2.899 where the exhaustive search gives 2.554, and `maxstat` agrees with 2.545 — the peak sat between grid points. Refining the observed search while the permutation null keeps searching a coarse grid would make `p.perm` too small, which is why the grid is never thinned behind your back. The exhaustive search is cheap for the statistic and expensive only for the permutation: on 352 patients, 999 permutations take about 38 s against 14 s at a 100-point grid.</p>

## Operators

<p align="justify">Operators are grouped into families of mutual monotone equivalence. Within each family every formula ranks samples identically, so they share an AUC exactly; the family is represented by one `core` member, with the others kept as monotone rescalings (`log_ratio`, `symmetric_ratio`, `proportion`, ...) for use with scale-sensitive models.</p>

### Four preset groups

<p align="justify">`ops` takes one of four cumulative groups, so you can trade coverage against candidate count without hand-picking formulas. Columns are counted on five log-normal indicators over 200 samples, after de-duplication:</p>

| `ops`        | what it includes                                                 | pairs | triples |
| ------------ | ---------------------------------------------------------------- | ----- | ------- |
| `"basic"`    | the composites that recur in the clinical literature             | 40    | 40      |
| `"advanced"` | `basic` + one representative of every further geometry (default) | 110   | 120     |
| `"plus"`     | `advanced` + the second-order forms, every role assignment       | 140   | 220     |
| `"all"`      | every operator, every monotone rescaling, every role assignment  | 160   | 370     |

```r
derive_candidates(x, arity = 3L, ops = "basic")     # SII / SIRI shapes and friends
derive_candidates(x, arity = 3L, ops = "advanced")  # one per geometric family
derive_candidates(x, arity = 3L, ops = "plus")      # + second-order forms
derive_candidates(x, arity = 3L, ops = "all")       # everything, all role assignments
```

### Every operator is a closed form

<p align="justify">A derived indicator is a function of the indicators in that one sample and of nothing else. No operator estimates a centre, a spread or a regression coefficient from the cohort, so a composite can be recomputed for a single new patient from that patient's own values, and a rule of the form "MPV / PDW above 2" stays the same rule in every cohort. The test suite asserts it: deriving on the first n rows returns exactly the values the full derivation returns for those rows.</p>

<p align="justify">Forms that fail that test — an indicator's distance from the cohort median, a product of two indicators each centred on the cohort mean, the part of an interaction that survives its main effects — are not in the catalogue at all, however attractive they look on paper. Their value for a given patient would change depending on who else was in the study.</p>

### What the second-order forms add

<p align="justify">Nothing in `basic` or `advanced` is second order in any argument. `ops = "plus"` supplies that missing shape:</p>

| operator              | form                              | reading                                                       |
| --------------------- | --------------------------------- | ------------------------------------------------------------- |
| `square_difference`   | `A^2 - B^2`                       | the imbalance between two indicators, weighted by their total |
| `square_over`         | `A^2 / B`                         | one indicator weighed twice against another                   |
| `square_product`      | `A^2 x B`                         | one indicator weighed twice, multiplied by a third            |
| `square_over_product` | `A^2 / (B x C)`                   | one weighed twice against the product of the others           |
| `square_over_pair`    | `A^2 / (B + C)`                   | one weighed twice against their combined burden               |
| `square_product_over` | `A^2 x B / C`                     | the SII shape with one of its two factors squared             |
| `product_diff`        | `A x (B - C)`                     | a contrast amplified or cancelled by a third value            |
| `quadratic_burden`    | `(A^2 + B^2 + C^2) / (A + B + C)` | how concentrated the burden is, not only how large          |

<p align="justify">They are kept out of the default screen because they widen the candidate count, not because they need anything beyond the sample's own values. On the `utuc_plasma` example they add nothing at arity 2 — `MPV / PDW` stays the best pair at AUC 0.916 against 0.903 for `MPV^2 / PDW` — but they do win at arity 3, where `MPV^2 / (HCT x PDW)` reaches 0.936 against 0.926 for the best first-order triple.</p>

### Argument roles

<p align="justify">A combination is an unordered set of indicators, but most operators are not symmetric in their arguments: `A x B / C` and `A x C / B` are different composites built from the same three indicators. The `"basic"` and `"advanced"` groups use one canonical assignment each, so their output is unchanged; `ops = "all"` enumerates every mathematically distinct role assignment and nothing more — three per triple for `A x B / C` (which indicator is the divisor), six for `A x B / (B + C)`, one for the symmetric forms such as `A + B + C`.</p>

<p align="justify">Every `"plus"` operator enumerates its role assignments for the same reason, even under a narrower preset: `A^2 / B` and `B^2 / A` are different composites, and so are the three ways of choosing which indicator carries the square in a triple. There is no canonical assignment for them to fall back on.</p>

<p align="justify">`ordered = TRUE` overrides this and brute-forces all `arity!` orderings. It is there for checking an enumeration, not for routine use: for symmetric operators it regenerates identical columns, and for antisymmetric ones it produces the reversed form, whose AUC is the complement of what is already there.</p>

### `sym` classes

<p align="justify">Each operator declares how many assignments are distinct:</p>

| `sym`  | meaning                                                        | assignments |
| ------ | -------------------------------------------------------------- | ----------- |
| `sym`  | fully symmetric (`A + B`, `max(A, B)`)                         | 1           |
| `anti` | swapping only reverses the ordering (`A - B`, `A / B`)         | 1           |
| `slot` | one distinguished role, the rest interchangeable (`A x B / C`) | `arity`     |
| `full` | every argument plays a different role (`A x B / (B + C)`)      | `arity!`    |

```r
derive_ops(arity = 3L)                 # the whole catalogue with tiers
derive_ops(arity = 3L, core = TRUE)     # basic + advanced
derive_ops(tier = "basic")             # just the literature classics
derive_ops(tier = "plus")              # just the second-order forms
```

<p align="justify">Call `derive_ops()` for the full table including non-core members; pass `ops = "all"` to use every operator of the requested arity.</p>

<p align="justify">After generation, `dedupe = TRUE` (the default) drops any column whose sample ordering duplicates an earlier one. On strictly positive data this collapses the entire `quotient` family and `angular_diff` into a single column — they all rank samples identically. The collapsing happens at ranking time, not at construction, so the call you make and the call screening makes are still both reproducible.</p>


## Design notes

<p align="justify">Names that do not collide. `ggplot2` is attached by almost every R session, so an exported name that ggplot2 already owns is a real defect: the two packages mask each other, and a bare call can reach the wrong function. Two names were renamed in 0.2.0 for that reason — `derive()` is now `derive_candidates()` (it collided with `ggplot2::derive()`, an internal sentinel added in ggplot2 4.0.0), and the S4 class `Stat` is now `IcareStat` (it collided with `ggplot2::Stat`, the ggproto class behind every `stat_*()` layer). There is deliberately no back-compatibility shim: a `derive()` call now reaches ggplot2 and fails loudly, which is a better outcome than quietly doing the wrong thing.</p>

<p align="justify">A small core, a small reporting layer. The derivation and screening engine imports `methods`, `stats`, `utils` and `survival`, and nothing else — combinatorial expansion is memory-hungry enough without a dependency tree fighting it for resources, and the engine should never be the reason an analysis cannot be reproduced. The one place that reaches outside base R is the reporting layer: `table_one()` and the `plot_*()` functions use `ggplot2` and `grid`, because reimplementing publication-quality graphics would be a worse trade than taking the dependency. Nothing in the engine depends on them, so an analysis that never draws a figure never loads them.</p>

<p align="justify">Undefined values are `NA`. Each operator carries its own domain guard. Dividing by zero, or taking the logarithm of a non-positive number, yields `NA` at the point of creation rather than an `Inf` or `NaN` that would silently distort a downstream model.</p>

<p align="justify">No implicit file writes. CRAN policy forbids a package from writing to the user's working directory or home directory without explicit instruction. Every function that can persist output requires the caller to supply a path; otherwise results stay in the returned object.</p>

## Growth is real, not capped

<p align="justify">Supply as many indicators as you like — the package sets no ceiling. `max_features` defaults to `Inf` and only bites if you deliberately set it to a finite number. What does grow is the candidate pool, `choose(p, arity) * length(ops) * length(transforms)`, multiplied by the number of distinct argument-role assignments each operator declares.</p>

<p align="justify">Measured on 200 samples with the `advanced` group:</p>

| Indicators | Pairs: columns | time  | RAM   | Triples: columns | time   | RAM      |
| ---------- | -------------- | ----- | ----- | ---------------- | ------ | -------- |
| 20         | 1,710          | 0.8 s | 5 MB  | 9,120            | 3.9 s  | 30 MB    |
| 30         | 3,915          | 1.8 s | 12 MB | 32,480           | 14.2 s | 106 MB   |
| 50         | 11,025         | 4.8 s | 35 MB | ~ 157,000        | ~ 70 s | ~ 500 MB |

<p align="justify">Pairs scale quadratically and stay comfortable well past 100 indicators. Triples grow cubically — `choose(100, 3)` alone is 161,700 combinations — so they are the practical bottleneck, and that is arithmetic rather than policy. `derive_candidates()` reports the projection above 100,000 columns and carries on; nothing is refused unless `max_features` says so.</p>

<p align="justify">`transforms` rescales every derived indicator with a closed-form monotone function. Since 1.0.5 the honest names are `"identity"`, `"signed_log"`, `"signed_sqrt"` (defined on the whole real line) and `"plain_log"`, `"plain_sqrt"` (genuine `log()` / `sqrt()`, `NA` off their domain). The old `"log"` / `"sqrt"` are deprecated aliases for the signed transforms; they were never `log(v)` / `sqrt(v)`. A rescaling is monotone in the underlying operator, so it shares that operator's AUC; use it when the derived indicators feed a model that is sensitive to scale, not when they feed a rank-based screen. Each rescaling is a function of the one value it is applied to, so `apply_derived()` recomputes it for a new patient from that patient's own measurements. `derive_plan()$term` includes the rescaling, so a formula and the screened column are the same variable. Rescalings that need the cohort -- a rank or a z-score -- are not offered, for the same reason.</p>

## Scope and limits

<p align="justify">`icarecandidate` generates composite indicators and records where each one came from. It does not provide inference on whether a composite is better than the measurements it was built from.</p>

<p align="justify">The candidate count grows with the number of indicators `p` — quadratically for pairs, cubically for triples — while the sample size stays fixed. The top-ranked candidate is therefore the maximum of a large number of correlated statistics, and its in-sample AUC or C-index overstates what a new cohort will show. For a binary outcome, `validate_derived()` estimates that overstatement by repeating the ranking inside cross-validation folds. For a survival outcome there is no equivalent in the package: treat the screening C-index as a maximum, not as an estimate.</p>

<p align="justify">`p.adjust` is a Benjamini-Hochberg adjustment of each candidate's test against no effect (AUC = 0.5, or a hazard ratio of 1). It does not test whether a composite improves on its parents, and a composite that contains one informative measurement will pass it. `gain` reports the difference from the best single parent without a test or a multiplicity correction.</p>

<p align="justify">Downstream analyses — hazard ratios, quantile groups, splines, cut points, combined scores, increments over a base model — are conditional on the candidate having been chosen from the same cohort. When `cox_profile()` is called without `candidate`, the candidate is chosen by C-index and the results that follow carry that selection. Confirm a chosen candidate in an independent cohort.</p>

## 1.0.5: what changed in the generated indicators

<p align="justify">These are corrections to the generation step found in an independent audit of 1.0.4. Any number produced by 1.0.4 with `arity = 3`, or with rescalings, should be regenerated.</p>

- All distinct argument roles are now enumerated under every `ops` preset.  
<p align="justify">Up to 1.0.4 only `ops = "all"` did this: `ops = "advanced"` / `"core"` silently dropped `A x C / B` and `B x C / A`, so the winner depended on the column order of the input. Candidate counts therefore increase: on the real `utuc_plasma` six-marker triple screen, 241 derived columns under 1.0.4 become 549 (580 planned) under 1.0.5; `ops = "all"` gives 1025 (1080 planned) and `ops = "scale_free"` gives 327 (340 planned). `ops` now selects operators only.</p>
- `ops = "scale_free"` keeps only operators whose ordering is invariant  
<p align="justify">to each indicator's own unit conversion; `derive_ops()$scale_invariant` flags them. Additive/geometric operators are still available, but a composite such as `A + B` is dominated by whichever input uses the larger units, so the name of the winner changes under a pure unit conversion. `A ^ B` was the worst case and moved from the default screen to the `"extra"` tier. If those geometries are required, standardise inputs inside the training data (`recipes` / `caret`) and state that the composite is no longer a cohort-free closed form. There is no fix inside the closed-form design that gives both.</p>
- `term` includes the transform, and non-syntactic column names are  
<p align="justify">backticked. Previously `lm(y ~ term)` fitted a different variable from the one the screen ranked whenever `transforms != "identity"`.</p>
- A relative domain guard (`guard = 1e8`, set `Inf` to disable) turns  
<p align="justify">huge but finite values from a near-zero divisor into `NA`. The absolute limit travels in the ledger, so `apply_derived()` scores one new patient by the same rule. `verbose` reports how many values were removed.</p>
- `derive_preset()` refuses percentage-only columns for count-based  
<p align="justify">ratios instead of quietly returning `NLR = pct / pct`; `NEU_pct` and friends are recognised. The result carries `"mapping"` and `"pct_only"` attributes.</p>
- `select_derived()` keeps the ledger in column order, and the published  
<p align="justify">test suite passes again.</p>


## Still open: read these before quoting a number

<p align="justify">Some limitations are deliberate trade-offs of a closed-form catalogue and cannot be repaired without changing the design. Use the packages named for those parts of an analysis.</p>

| What                                              | Why it matters                                                                                                                 | Use instead                                                                                                         |
| ------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------- |
| `rank_derived()` `ci_low` / `ci_high`             | Single-candidate Wald intervals. On pure noise the winner excludes 0.5 in 96.3% of cohorts. Not a selection-corrected interval | `validate_derived()` (nested AUC), `perm_test_derived()` (global max-statistic p), `selectiveInference` / `stabs`   |
| `p.adjust` (BH)                                   | Corrects each candidate's own test, not the choice of the winner                                                               | `rank_derived(..., method = "holm")`, `coin` max-T, `multtest`                                                      |
| `orient = "auto"` in `auc_ci()` / `auc_time()`    | Point estimate can never fall below 0.5 (null mean 0.543 / 0.530); intervals can only exclude 0.5 from above                   | `pROC::roc(direction = "<")`, `timeROC::timeROC(orient = "high")`, `riskRegression::Score()`                        |
| `cutoff_*()` self-written maxstat, `n_perm = 100` | p-value resolution floor 0.0099; `p.perm` prices the threshold search, not the candidate search                                | `maxstat::maxstat()`, `cutpointr`, `survminer::surv_cutpoint()`                                                     |
| Prognostic side                                   | No `validate_derived()` equivalent; `cox_optimism()` prices one fitted model, not the search; optimism can be negative         | `mlr3proba` / `tidymodels` nested resampling, `pec`, `hdnom`, `riskRegression::Score()`                             |
| `cox_rcs()` / `cox_quartiles()`                   | Self-written spline basis and trend test, no PH/contrast ecosystem                                                             | `rms::rcs()` + `cph()` + `validate()`, `survival::cox.zph()`                                                        |
| `combine_score()`                                 | Equal-weight sum of binarised markers, cut points from the same cohort                                                         | `stats::glm()` / `rms::lrm()` with an external validation cohort                                                    |
| `plot_dca()` / `plot_calibration()`               | No confidence intervals, no calibration slope/intercept                                                                        | `dcurves`, `rmda`, `rms::calibrate()`                                                                               |
| `table_one()`                                     | Shapiro-Wilk automatically chooses the summary and test; no SMD                                                                | `tableone`, `gtsummary`                                                                                             |
| `standardize = TRUE` HR                           | SD comes from this cohort; an external cohort must reuse the training SD                                                       | `recipes` / `caret::preProcess()`                                                                                   |
| Low coverage                                      | `min_coverage` is outcome-blind but a structurally missing parent can still be scored on a subpopulation                       | `derive_candidates(min_coverage = 0.9)`, check `coverage_case` / `coverage_control`, `rank_derived(min_group = 20)` |

## Relationship to icare

<p align="justify">This package grew out of `<a href="https://github.com/YuLab-SMU/Icare">icare</a>`, reusing its `IcareStat` container idea while narrowing it: seven slots instead of twelve, one naming convention instead of five, and a dependency list measured in single digits. The derivation engine is new.</p>

## License

<p align="justify">GPL-2</p>

## Maintainer

<p align="justify">Maintainer: Huaichao Luo (<a href="mailto:luohc@uestc.edu.cn">luohc@uestc.edu.cn</a>)</p>
