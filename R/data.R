#' Routine laboratory panel and outcomes in upper tract urothelial carcinoma
#'
#' @description
#' Plasma samples from the discovery cohort of a proteogenomic study of upper
#' tract urothelial carcinoma (UTUC): 239 healthy controls and 352 patients
#' with UTUC, with a routine laboratory panel, the clinical variables a
#' prognostic paper reports, and two survival outcomes.
#'
#' @details
#' ## The panel is complete for the blood counts and not for the biochemistry
#'
#' It is worth stating this precisely, because the difference decides which
#' analysis the data can support. Of the 52 laboratory measurements, **26 are
#' present for all 591 samples**: the 23 blood-count measurements — the
#' white-cell differential, as both a count and a percentage, and the red-cell
#' and platelet indices — together with ALP, ALT and AST. The 23 were made on
#' the same instrument from the same tube of EDTA blood for everyone in both
#' arms, which is why the example in the accompanying vignette screens on those
#' and no others; the three liver enzymes come from a serum chemistry tube and
#' are held back for the wide-panel demonstration.
#'
#' The remaining 26 are not, and the gap is on the control side. The
#' biochemistry and coagulation half of the panel is close to absent from the
#' healthy arm, and it is absent in three different degrees:
#'
#' \itemize{
#'   \item missing in all 239 controls — `Ca`, `P`, `Mg`, `K`, `Na`, `Cl`,
#'     `CO2`, `TBIL`, `DBIL`, `PT`, `FIB`, `APTT`, `TT`, `INR`, `AST_iso`;
#'   \item missing in 237 of 239 controls — `TP`, `ALB`, `GLOB`, `A_G_ratio`;
#'   \item missing in 172 of 239 controls — `LDH`, `GGT`, `PA`, `Urea`,
#'     `CREA`, `UA`;
#'   \item missing in 447 samples altogether, both arms included — `CRP`.
#' }
#'
#' The two complete-looking numbers in that list are the misleading ones: 172
#' of 239 controls missing still leaves 67 controls with a value, which is
#' enough for a variance and not enough for a cohort, and it is exactly the
#' situation in which a screen returns a confident, wrong answer. What matters
#' for the example is the extreme: `TP` is measured in 2 of the 239 controls.
#'
#' This is a property of the study design rather than a data-entry fault: a
#' biochemistry panel is ordered when there is a clinical reason to order one,
#' and healthy volunteers had no such reason. The practical consequence is
#' arithmetic. A composite built from `TP` is defined on 354 of the 591
#' samples, 352 of which are patients, so its AUC is a comparison between 352
#' patients and two controls and is close to 1 by construction. Screening the
#' full 52-measurement panel therefore produces a leaderboard that is really a
#' ranking of how few controls each candidate was computed on — see the
#' vignette for the worked demonstration. [rank_derived()] reports the sample
#' count each candidate was scored on, as `n_used`, `n_case`, `n_control` and
#' `coverage`, so that this is visible rather than flattering.
#'
#' ## Two things about the source table
#'
#' The source workbook also carries 10 normal-tissue and 10 tumour
#' plasma/tissue samples. They are excluded here: this is a plasma cohort, and
#' mixing tissue into it would be a category error.
#'
#' The workbook writes "NA" as literal text rather than leaving cells empty,
#' and the columns that are purely clinical codes carry it as an ordinary
#' level: `"NA"` is a level of `location`, `T_cat`, `N_cat`, `M_cat`,
#' `tnm_stage`, `grade` and `morphology`. That is reproduced here rather than
#' silently repaired, so that a code such as `grade == "High"` behaves as it
#' does in the source, and so that the shipped object remains a checkable
#' restatement of the published table.
#'
#' The columns whose headers say "Days" hold **months**. The stored headers are
#' wrong, and the evidence is a chain of comparisons that only holds on a
#' monthly scale: patients who died did so at a median of 23.98, comfortably
#' after their median time to progression of 14.13; patients who never
#' progressed were followed to a median of 51.18, which lines up with
#' survivors' median last contact of 51.03; and the longest follow-up is 114.36,
#' a plausible nine and a half years rather than 114 days.
#'
#' @format A data frame with 591 rows and 72 columns: identifiers,
#' demographics, tumour characteristics and outcomes, then a 52-column
#' laboratory panel of which 26 columns are complete for all 591 samples.
#' Outcome and tumour variables are `NA` in the 239 controls — except
#' `os_event` and `pfs_event`, which are `0` there, because a control cannot
#' have had the event. Both the count and the percentage are kept for the
#' differential cells because they are not interchangeable: a published index
#' such as the neutrophil-to-lymphocyte ratio is defined on counts, and
#' substituting percentages yields a different quantity.
#' \describe{
#'   \item{id}{Character. Case identifier.}
#'   \item{cohort}{Factor. `"Control"` or `"UTUC"`.}
#'   \item{group}{Integer. `0` for control, `1` for UTUC. The diagnostic
#'     outcome.}
#'   \item{plasma_id}{Character. Plasma proteome identifier.}
#'   \item{age}{Numeric. Age at diagnosis, years.}
#'   \item{sex}{Factor. `"Male"` or `"Female"`.}
#'   \item{smoking}{Numeric. `0`/`1` smoking history flag.}
#'   \item{drinking}{Numeric. `0`/`1` drinking history flag.}
#'   \item{os_months}{Numeric. Overall survival time, months, from the
#'     workbook column "Combined days to last followup or death".}
#'   \item{os_event}{Integer. `1` for death, `0` for censoring or control.}
#'   \item{pfs_months}{Numeric. Progression-free survival time, months.}
#'   \item{pfs_event}{Integer. `1` for progression or recurrence.}
#'   \item{location}{Factor. `"Pelvis"`, `"Ureter"`, `"Pelvis and ureter"`,
#'     or the literal level `"NA"` where the source leaves it blank.}
#'   \item{size_cm}{Numeric. Tumour size.}
#'   \item{T_cat}{Factor. Tumour category (`T1`-`T4`, with `Ta`, `Tx` and the
#'     literal level `"NA"` recorded).}
#'   \item{N_cat}{Factor. Node category (`N0`-`N2`, with `Nx` recorded).}
#'   \item{M_cat}{Factor. Metastasis category (`M0`/`M1`).}
#'   \item{tnm_stage}{Factor. The stage as recorded, including the `"Tx"` and
#'     `"Nx"` codes. See the vignette for collapsing it into a usable
#'     covariate.}
#'   \item{grade}{Factor. `"High"`, `"Low"`, or the literal level `"NA"`.}
#'   \item{morphology}{Factor. `"Papillary"`, `"Non-papillary"`, or the
#'     literal level `"NA"`. The source spells the second with U+2212 MINUS
#'     SIGN; it is normalised to an ASCII hyphen on import, otherwise it
#'     becomes a third, invisible category.}
#'   \item{WBC}{White blood cell count.}
#'   \item{LYM}{Absolute lymphocyte count.}
#'   \item{MONO}{Absolute monocyte count.}
#'   \item{NEU}{Absolute neutrophilic granulocyte count.}
#'   \item{EOS}{Absolute eosinophil count.}
#'   \item{BASO}{Absolute basophil count.}
#'   \item{LYM_pct}{Lymphocyte percentage.}
#'   \item{MONO_pct}{Monocyte percentage.}
#'   \item{NEU_pct}{Neutrophilic granulocyte percentage.}
#'   \item{EOS_pct}{Eosinophil percentage.}
#'   \item{BASO_pct}{Basophil percentage.}
#'   \item{RBC}{Red cell count.}
#'   \item{HGB}{Haemoglobin.}
#'   \item{HCT}{Haematocrit.}
#'   \item{MCV}{Mean cell volume.}
#'   \item{MCH}{Mean cell haemoglobin.}
#'   \item{MCHC}{Mean cell haemoglobin concentration.}
#'   \item{RDW_CV}{Red cell distribution width, coefficient of variation.}
#'   \item{RDW_SD}{Red cell distribution width, standard deviation.}
#'   \item{PLT}{Platelet count.}
#'   \item{MPV}{Mean platelet volume.}
#'   \item{PCT}{Plateletcrit — not procalcitonin.}
#'   \item{PDW}{Platelet volume distribution width.}
#'   \item{ALP}{Alkaline phosphatase.}
#'   \item{ALT}{Alanine aminotransferase.}
#'   \item{AST}{Aspartate aminotransferase.}
#'   \item{AST_iso}{Aspartate aminotransferase isoenzyme (labelled
#'     "Isoenzyme of millet grass" in the source workbook, a mistranslation).}
#'   \item{LDH}{Lactate dehydrogenase.}
#'   \item{GGT}{Gamma-glutamyl transferase.}
#'   \item{TP}{Total serum protein.}
#'   \item{ALB}{Albumin.}
#'   \item{GLOB}{Globulin.}
#'   \item{A_G_ratio}{Albumin-to-globulin ratio.}
#'   \item{PA}{Prealbumin.}
#'   \item{Urea}{Urea.}
#'   \item{CREA}{Creatinine.}
#'   \item{UA}{Uric acid.}
#'   \item{Ca}{Calcium.}
#'   \item{P}{Phosphorus.}
#'   \item{Mg}{Magnesium.}
#'   \item{K}{Potassium.}
#'   \item{Na}{Sodium.}
#'   \item{Cl}{Chloride.}
#'   \item{CRP}{C-reactive protein.}
#'   \item{CO2}{Total carbon dioxide.}
#'   \item{TBIL}{Total bilirubin.}
#'   \item{DBIL}{Direct bilirubin.}
#'   \item{PT}{Prothrombin time.}
#'   \item{FIB}{Fibrinogen.}
#'   \item{APTT}{Activated partial thromboplastin time.}
#'   \item{TT}{Thrombin time.}
#'   \item{INR}{International normalised ratio.}
#' }
#'
#' @return A data frame. See Format.
#'
#' @source
#' Supplementary Table S1B of Luo H, Long F, Lin H, Yuan C, Wang F, Huang J,
#' Yu G. *icare: Intelligent ClinlAbomics Research Expedition*; data from
#' PMID 37633276, "Clinicopathologic information and proteome data matrix",
#' related to Figure 1.
#'
#' The table it was built from is shipped with the package as
#' `inst/extdata/PMID37633276_TableS1B.xlsx`, which carries the `Table S1B`
#' sheet of the published workbook together with the `Description` sheet that
#' indexes it. The other sheets of that workbook are not shipped: `Table S1E`
#' alone is a 47 Mb proteomics expression matrix, and none of them is read by
#' anything here. The two that are shipped are copied out at the level of the
#' file's own cell records rather than re-exported, so the values, the column
#' types and the literal `"NA"` cells read back exactly as they do from the
#' published file; `tests/testthat/test-data.R` is what checks that.
#'
#' That sheet holds 611 rows, and 20 of them are
#' dropped: ten are `Normal-tissue` and ten are labelled
#' `UTUC-plasma/Tissue`, which is a tissue specimen paired with a plasma
#' sample of the same patient and is neither a plasma measurement nor an
#' independent one. The 591 rows kept are the 239 `Normal-plasma` and 352
#' `UTUC-plasma` samples, in workbook order. The 52 laboratory columns are renamed column
#' by column; the label each one carries in the workbook is given in Format
#' above.
#'
#' Three source columns describe one follow-up — last contact, death, and the
#' combined endpoint — and it is the combined one that is carried across as
#' `os_months`. Its header says "Days" and its values are **months**: the
#' median time to death (23.98) exceeds the median time to progression
#' (14.13), which would be impossible if the death column were measured to an
#' earlier event, and the median follow-up of patients who never progressed
#' (51.18) matches the median time to last follow-up of patients still alive
#' (51.03). The largest value, 114.36, is 9.5 years -- a plausible follow-up
#' and an implausible number of days. The columns are therefore documented as
#' `os_months` and `pfs_months` rather than renamed verbatim.
#'
#' The build is reproducible and checked.
#' `data-raw/make-utuc-plasma.R` reads the workbook and writes
#' `data/utuc_plasma.rda`; `data-raw/verify-utuc-plasma.R` rebuilds the frame
#' and asserts that it is identical to the shipped object column by column,
#' and the test suite makes the same comparison, so the workbook and the
#' shipped object cannot drift apart. The vignette `utuc-composite-indices`
#' opens with the same steps, which is where the narrative version lives.
#'
#' @examples
#' data(utuc_plasma)
#' table(utuc_plasma$cohort)
#'
#' ## the outcome only exists in patients
#' with(utuc_plasma, table(cohort, is.na(os_months)))
#'
#' ## a first look at the two canonical indices
#' with(utuc_plasma, tapply(NEU / LYM, cohort, median))
#'
#' ## the blood counts are complete, the biochemistry is not
#' cbc <- c("WBC", "LYM", "MONO", "NEU", "EOS", "BASO", "RBC", "HGB", "HCT",
#'          "MCV", "MCH", "MCHC", "RDW_CV", "RDW_SD", "PLT", "MPV", "PDW")
#' colSums(is.na(utuc_plasma[, cbc]))
#' colSums(is.na(utuc_plasma[, c("TP", "CREA", "CRP")]))
#'
#' ## ... and the missingness is not random: it is the control arm
#' with(utuc_plasma, table(cohort, is.na(TP)))
#'
"utuc_plasma"
