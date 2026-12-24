## =====================================================================================
## Blood Pressure Control by Predicted Kidney Failure Risk Among US Adults With
## Chronic Kidney Disease and Treated Hypertension  --  NHANES 2011-2023
##
## Replication script. Reproduces every estimate in the research letter, checks them
## against the published values, and draws the manuscript figures.
##
## Input  : nhanes_ckd_bp_analytic.csv  (same folder; variables in data_dictionary.csv)
## Run    : set DATA_FILE below, then Rscript replicate_analysis.R  (or source() it from R)
## Needs  : R >= 4.2 and the packages survey, dplyr, tidyr, ggplot2, patchwork
##          (ragg and systemfonts are used for sharper PNG/TIFF text when installed)
## Writes : replication_estimates.csv  every prevalence / mean, with SE, 95% CI and n
##          replication_models.csv     every regression coefficient quoted in the letter
##          cohort_counts.csv          analytic sample sizes
##          replication_check.csv      each number reported in the letter vs. this run (PASS/FAIL/SKIPPED)
##          missing_bp_comparison.csv  people excluded for missing BP vs. those kept (raw NHANES rebuild)
##          cohort_flow_from_raw.csv   exclusion steps rebuilt from the raw NHANES files
##          figure_legends.md          legends for every figure, with n filled in
##          Figure1-4 + FigureLetter_composite  (format set by FIG_FORMAT below)
##
## Three things that silently give wrong answers:
##   1. Use `wcomb` as the weight and `strata2` as the stratum. Raw WTMEC2YR/SDMVSTRA
##      are right for ONE cycle only; pooling five cycles needs the cycle-length-scaled
##      weight and the cycle-specific strata already in the file.
##   2. Every control estimate is restricted to bp_tx == 1 (treated adults). Control
##      computed on everyone measures who has hypertension, not who is managed.
##   3. Prevalences are age- and sex-adjusted predictive margins (svypredmeans), NOT
##      svymean. Do not report crude percentages as if adjusted.
## =====================================================================================

## ---- settings (the only lines you should need to edit) -------------------------------
DATA_FILE  <- "nhanes_ckd_bp_analytic.csv"   # path to the analytic file, e.g. "~/Desktop/nhanes_ckd_bp_analytic.csv"
OUT_DIR    <- "output"                            # tables and figures are written here
RAW_NHANES_CHECK <- TRUE   # rebuild the cohort from the raw NHANES files to compare the people
                           # excluded for missing BP (needs internet on the first run and the
                           # haven package; ~40 MB, kept in RAW_DIR). FALSE skips it.
RAW_DIR    <- Sys.getenv("NHANES_RAW_DIR", file.path(dirname(DATA_FILE), "nhanes_raw"))
FIG_FORMAT <- "tiff"   # "tiff" (600 dpi, LZW; as submitted), "png" (600 dpi) or "pdf" (vector)
FIG_DPI    <- 600
CI_METHOD  <- "logit"  # 95% CI for percentages: "logit" (stays inside 0-100) or
                       # "wald" (estimate +/- 1.96 SE). Means always use Wald.

suppressMessages({
  library(survey); library(dplyr); library(tidyr); library(splines)
  library(ggplot2); library(patchwork)
})
options(survey.lonely.psu = "adjust", dplyr.summarise.inform = FALSE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- data ----------------------------------------------------------------------------
KB <- c("<1%", "1-<5%", ">=5%")                 # KFRE 5-year risk bands
AC <- c("A1 <30", "A2 30-299", "A3 >=300")      # albuminuria stage, mg/g
EG <- c("45-59", "30-44", "15-29")              # eGFR stage, least to most severe
CY <- c("2011-2012", "2013-2014", "2015-2016", "2017-2020", "2021-2023")

D <- read.csv(DATA_FILE, stringsAsFactors = FALSE) |>
  mutate(female = as.integer(as.logical(female)),   # stored as TRUE/FALSE in the csv
         band = factor(band, KB), acr_cat = factor(acr_cat, AC),
         egfr_cat = factor(egfr_cat, EG), cycle = factor(cycle, CY),
         sex = factor(ifelse(female == 1, "Women", "Men"), c("Men", "Women")),
         kfre_hi = factor(ifelse(kfre5_pct >= 5, ">=5%", "<5%"), c("<5%", ">=5%")))
ADJ  <- "ns(age, 3) + female"   # adjustment model for the predictive margins
ADJa <- "ns(age, 3)"            # age only, for estimates within one sex

## Strata are recoded to integers inside des() (same strata, numeric labels). Some survey
## versions keep text strata as text; with survey.lonely.psu = "adjust" they then miscount
## PSUs ("NAs introduced by coercion" in tapply) and give NaN SEs for any design that has a
## stratum with a single PSU, as the regimen-known design does.
des <- function(d) {
  d$strata_id <- as.integer(factor(d$strata2))
  svydesign(ids = ~SDMVPSU, strata = ~strata_id, weights = ~wcomb, data = d, nest = TRUE)
}
CKD   <- filter(D, cohort == "CKD G3-G4")
NOCKD <- filter(D, cohort == "No CKD")
TR    <- filter(CKD, bp_tx == 1)
tCKD  <- subset(des(CKD),   bp_tx == 1)       # treated adults with CKD G3-G4, 5 cycles
tNO   <- subset(des(NOCKD), bp_tx == 1)       # treated adults without CKD, 5 cycles
tALL  <- subset(des(D),     bp_tx == 1)       # both, for the difference in trends
MEDS  <- filter(TR, !is.na(any_aht), any_aht == 1)  # regimen known: 4 cycles to Mar 2020
tMED  <- des(MEDS)
DUR   <- filter(MEDS, !is.na(htn_dur)); tDUR <- des(DUR)

cnt <- function(d, v, sample) {
  t <- table(d[[v]]); data.frame(sample = sample, variable = v, level = names(t),
                                 n = as.integer(t))
}
COUNTS <- bind_rows(
  data.frame(sample = "all", variable = "cohort",
             level = c("CKD G3-G4", "CKD G3-G4, treated", "No CKD", "No CKD, treated",
                       "CKD treated, regimen known (2011-Mar 2020)",
                       "regimen known, hypertension duration known"),
             n = c(nrow(CKD), nrow(TR), nrow(NOCKD), sum(NOCKD$bp_tx == 1),
                   nrow(MEDS), nrow(DUR))),
  cnt(TR, "band", "CKD treated"), cnt(TR, "acr_cat", "CKD treated"),
  cnt(TR, "egfr_cat", "CKD treated"), cnt(TR, "cycle", "CKD treated"),
  cnt(TR, "sex", "CKD treated"), cnt(filter(NOCKD, bp_tx == 1), "cycle", "No CKD treated"),
  cnt(MEDS, "acr_cat", "regimen known"))
## treated adults in the cycles that release drug names, and why some lack a classifiable regimen
TRD <- filter(TR, drug_file_available == 1)
COUNTS <- bind_rows(COUNTS, data.frame(sample = "CKD treated", variable = "regimen",
  level = c("drug-file cycles (2011-Mar 2020)", "regimen known (antihypertensive on file)",
            "no antihypertensive on prescription file", "no prescription data",
            "2021-2023 (drug names not released)"),
  n = c(nrow(TRD), sum(TRD$any_aht %in% 1), sum(TRD$any_aht %in% 0), sum(is.na(TRD$any_aht)),
        sum(TR$drug_file_available == 0))))
write.csv(COUNTS, file.path(OUT_DIR, "cohort_counts.csv"), row.names = FALSE)
cat(sprintf("CKD %d (treated %d) | no CKD %d (treated %d) | regimen known %d | duration known %d\n\n",
            nrow(CKD), nrow(TR), nrow(NOCKD), sum(NOCKD$bp_tx == 1), nrow(MEDS), nrow(DUR)))
cat(sprintf("drug-file cycles: %d treated; %d excluded from treatment analyses (%d no antihypertensive on file, %d no prescription data)\n\n",
            nrow(TRD), nrow(TRD) - nrow(MEDS), sum(TRD$any_aht %in% 0), sum(is.na(TRD$any_aht))))

## ---- helpers ---------------------------------------------------------------------------
ci95 <- function(est, se, pct) {
  if (pct && CI_METHOD == "logit") {
    p <- est / 100; s <- se / 100 / (p * (1 - p))
    cbind(100 * plogis(qlogis(p) - 1.96 * s), 100 * plogis(qlogis(p) + 1.96 * s))
  } else cbind(est - 1.96 * se, est + 1.96 * se)
}
## Korn-Graubard predictive margins: fit the adjustment model WITHOUT the grouping factor,
## then average its fitted values over the sample with everyone set to each level in turn.
adj_by <- function(design, y, group, binomial = TRUE, adj = ADJ) {
  ## do.call passes the evaluated family: svyglm re-evaluates a bare `family =`
  ## expression in another frame, where `binomial` would be stats::binomial
  m  <- do.call(svyglm, list(formula = as.formula(paste(y, "~", adj)), design = design,
                             family = if (binomial) quasibinomial() else gaussian()))
  pm <- svypredmeans(m, as.formula(paste0("~", group)))
  sc <- if (binomial) 100 else 1
  v  <- design$variables[weights(design) > 0, ]
  v  <- v[!is.na(v[[y]]), ]
  lv <- levels(droplevels(factor(v[[group]])))
  o  <- data.frame(level = names(coef(pm)), est = sc * as.numeric(coef(pm)),
                   se = sc * as.numeric(SE(pm)))
  o  <- o[match(lv, o$level), ]
  o$n <- as.integer(table(factor(v[[group]], lv))[o$level])
  if (any(!is.finite(o$se))) stop("non-finite SE for ", y, " by ", group, ": check strata/PSU coding")
  b <- ci95(o$est, o$se, binomial); o$lcl <- b[, 1]; o$ucl <- b[, 2]
  rownames(o) <- NULL; o
}
show <- function(d, label) {
  cat(label, "\n")
  for (i in seq_len(nrow(d)))
    cat(sprintf("  %-12s %6.2f  (95%% CI %6.2f to %6.2f)  n=%d\n", d$level[i], d$est[i],
                d$lcl[i], d$ucl[i], d$n[i]))
  invisible(d)
}
MODELS <- list()
keep <- function(name, m, term, odds = TRUE) {
  co <- summary(m)$coefficients
  b <- co[term, 1]; s <- co[term, 2]; tq <- qt(0.975, df.residual(m))
  if (!is.finite(s)) stop("non-finite SE in model: ", name, ": check strata/PSU coding")
  r <- data.frame(model = name, term = term,
                  estimate = if (odds) exp(b) else b,
                  lcl = if (odds) exp(b - tq * s) else b - tq * s,
                  ucl = if (odds) exp(b + tq * s) else b + tq * s,
                  scale = if (odds) "odds ratio" else "difference",
                  p = co[term, 4], n = sum(m$prior.weights > 0))
  MODELS[[length(MODELS) + 1]] <<- r
  cat(sprintf("  %-46s %s %.3f (%.3f to %.3f)  p=%.2g  n=%d\n", name,
              if (odds) "OR" else "b ", r$estimate, r$lcl, r$ucl, r$p, r$n))
  invisible(r)
}
qglm <- function(f, design, binomial = TRUE)
  do.call(svyglm, list(formula = as.formula(f), design = design,
                       family = if (binomial) quasibinomial() else gaussian()))
tag <- function(d, s) { d$series <- s; d }

## =====================================================================================
cat("=== RESULT 1  Control by predicted kidney failure risk ==========================\n")
k130 <- show(adj_by(tCKD, "ctrl130", "band"), "% at <130/80 mm Hg by KFRE 5-year risk")
k120 <- show(adj_by(tCKD, "ctrl120", "band"), "% at SBP <120 mm Hg by KFRE 5-year risk")
## adjusted risk difference, top vs bottom band, delta-method CI
rd <- function(y) {
  pm <- svypredmeans(qglm(paste(y, "~", ADJ), tCKD), ~band)
  d  <- svycontrast(pm, quote(`>=5%` - `<1%`))
  data.frame(outcome = y, est = 100 * coef(d), lcl = 100 * (coef(d) - 1.96 * SE(d)),
             ucl = 100 * (coef(d) + 1.96 * SE(d)), p = 2 * pnorm(-abs(coef(d) / SE(d))))
}
RD <- bind_rows(rd("ctrl130"), rd("ctrl120"))
for (i in 1:2) cat(sprintf("  difference >=5%% vs <1%%, %s: %+.1f pp (95%% CI %.1f to %.1f), p=%.2g\n",
                           RD$outcome[i], RD$est[i], RD$lcl[i], RD$ucl[i], RD$p[i]))
keep("ctrl130 ~ log KFRE", qglm(paste("ctrl130 ~ log(kfre5_pct) +", ADJ), tCKD), "log(kfre5_pct)")
keep("ctrl130 ~ ordered KFRE band", qglm(paste("ctrl130 ~ as.numeric(band) +", ADJ), tCKD),
     "as.numeric(band)")

cat("\n=== RESULT 2  The gradient is albuminuria, not filtration rate =================\n")
a130 <- show(adj_by(tCKD, "ctrl130", "acr_cat"),  "% at <130/80 by albuminuria stage")
e130 <- show(adj_by(tCKD, "ctrl130", "egfr_cat"), "% at <130/80 by eGFR stage")
a120 <- adj_by(tCKD, "ctrl120", "acr_cat"); e120 <- adj_by(tCKD, "ctrl120", "egfr_cat")
m_b <- qglm(paste("ctrl130 ~ scale(egfr) + log(uacr) +", ADJ), tCKD)
keep("mutually adjusted: eGFR (per SD)", m_b, "scale(egfr)")
keep("mutually adjusted: ACR (per log unit)", m_b, "log(uacr)")
keep("within A1: ctrl130 ~ log KFRE",
     qglm(paste("ctrl130 ~ log(kfre5_pct) +", ADJ), subset(tCKD, acr_cat == "A1 <30")),
     "log(kfre5_pct)")
## within A1, log KFRE and eGFR carry nearly the same information (KFRE is age, sex, eGFR, UACR)
a1 <- filter(TR, acr_cat == "A1 <30")
r_u <- cor(log(a1$kfre5_pct), a1$egfr); z <- atanh(r_u); se_z <- 1 / sqrt(nrow(a1) - 3)
vA1 <- as.matrix(svyvar(~I(log(kfre5_pct)) + egfr, subset(tCKD, acr_cat == "A1 <30")))
r_w <- vA1[1, 2] / sqrt(vA1[1, 1] * vA1[2, 2])
MODELS[[length(MODELS) + 1]] <- data.frame(model = "correlation log KFRE vs eGFR, A1 (unweighted)",
  term = "Pearson r", estimate = r_u, lcl = tanh(z - 1.96 * se_z), ucl = tanh(z + 1.96 * se_z),
  scale = "correlation", p = NA, n = nrow(a1))
MODELS[[length(MODELS) + 1]] <- data.frame(model = "correlation log KFRE vs eGFR, A1 (survey-weighted)",
  term = "Pearson r", estimate = r_w, lcl = NA, ucl = NA, scale = "correlation", p = NA, n = nrow(a1))
cat(sprintf("  within A1: log KFRE vs eGFR r = %.3f (unweighted; 95%% CI %.3f to %.3f), %.3f (survey-weighted), n=%d\n",
            r_u, tanh(z - 1.96 * se_z), tanh(z + 1.96 * se_z), r_w, nrow(a1)))

cat("\n=== RESULT 3  Not undertreatment: intensity, composition, resistance ==========\n")
cls <- show(adj_by(tMED, "n_classes", "acr_cat", binomial = FALSE), "mean antihypertensive classes")
ge3 <- show(adj_by(tMED, "ge3_classes", "acr_cat"), "% on >=3 classes")
ras <- show(adj_by(tMED, "ras_blocker", "acr_cat"), "% on ACE inhibitor / ARB / renin inhibitor")
mra <- show(adj_by(tMED, "mra",         "acr_cat"), "% on spironolactone / eplerenone")
trh <- show(adj_by(tMED, "aTRH",        "acr_cat"), "% apparent treatment-resistant")
ctl <- show(adj_by(tMED, "ctrl130",     "acr_cat"), "% at <130/80 (regimen-known sample)")
keep("n_classes ~ log ACR", qglm(paste("n_classes ~ log(uacr) +", ADJ), tMED, FALSE),
     "log(uacr)", odds = FALSE)
keep("ras_blocker ~ log ACR", qglm(paste("ras_blocker ~ log(uacr) +", ADJ), tMED), "log(uacr)")
## Attenuation: each adjusted model is compared with a base refit on the SAME rows
## (duration is missing for some participants, so its base is the duration subsample).
bc <- function(design, f) coef(qglm(f, design))["log(uacr)"]
b_full <- bc(tMED, paste("ctrl130 ~ log(uacr) +", ADJ))
a_cls  <- bc(tMED, paste("ctrl130 ~ log(uacr) + n_classes +", ADJ))
b_sub  <- bc(tDUR, paste("ctrl130 ~ log(uacr) +", ADJ))
a_dur  <- bc(tDUR, paste("ctrl130 ~ log(uacr) + htn_dur +", ADJ))
a_both <- bc(tDUR, paste("ctrl130 ~ log(uacr) + htn_dur + n_classes +", ADJ))
ATT <- data.frame(adjustment = c("n_classes", "htn_dur", "htn_dur + n_classes"),
                  n = c(nrow(MEDS), nrow(DUR), nrow(DUR)),
                  base_or = exp(c(b_full, b_sub, b_sub)),
                  adjusted_or = exp(c(a_cls, a_dur, a_both)),
                  attenuation_pct = 100 * (1 - c(a_cls / b_full, a_dur / b_sub, a_both / b_sub)))
for (i in 1:3) cat(sprintf("  attenuation for %-20s (n=%d): %.1f%%  (OR %.3f -> %.3f)\n",
                           ATT$adjustment[i], ATT$n[i], ATT$attenuation_pct[i],
                           ATT$base_or[i], ATT$adjusted_or[i]))

cat("\n=== RESULT 4  Secular trend, 2011-2023 ========================================\n")
cyc_ckd <- show(adj_by(tCKD, "ctrl130", "cycle"), "% at <130/80 by cycle, CKD")
cyc_no  <- show(adj_by(tNO,  "ctrl130", "cycle"), "% at <130/80 by cycle, no CKD")
cyc_120 <- show(adj_by(tCKD, "ctrl120", "cycle"), "% at SBP <120 by cycle, CKD")
cyc_lo  <- adj_by(subset(tCKD, kfre_hi == "<5%"),  "ctrl130", "cycle")
cyc_hi  <- show(adj_by(subset(tCKD, kfre_hi == ">=5%"), "ctrl130", "cycle"),
                "% at <130/80 by cycle, CKD with KFRE >=5%")
YR <- "I(mid - 2011.5) +"
keep("trend per year: CKD, <130/80",    qglm(paste("ctrl130 ~", YR, ADJ), tCKD), "I(mid - 2011.5)")
keep("trend per year: CKD, SBP <120",   qglm(paste("ctrl130 ~", YR, ADJ) |> sub("ctrl130", "ctrl120", x = _), tCKD), "I(mid - 2011.5)")
keep("trend per year: no CKD, <130/80", qglm(paste("ctrl130 ~", YR, ADJ), tNO),  "I(mid - 2011.5)")
keep("trend per year: CKD KFRE >=5%, <130/80",
     qglm(paste("ctrl130 ~", YR, ADJ), subset(tCKD, kfre_hi == ">=5%")), "I(mid - 2011.5)")
m_dd <- qglm("ctrl130 ~ I(mid - 2011.5) * I(cohort == 'CKD G3-G4') + ns(age, 3) + female", tALL)
keep("difference in trends (CKD x year)", m_dd,
     grep(":", rownames(summary(m_dd)$coefficients), value = TRUE)[1])

cat("\n=== RESULT 5  Sex-stratified (supplement) =====================================\n")
by_sex <- function(design, y, group, binomial = TRUE)
  bind_rows(lapply(levels(D$sex), function(s)
    adj_by(subset(design, sex == s), y, group, binomial, adj = ADJa) |> mutate(sex = s)))
sx_k130 <- by_sex(tCKD, "ctrl130", "band")
sx_a130 <- by_sex(tCKD, "ctrl130", "acr_cat")
sx_ras  <- by_sex(tMED, "ras_blocker", "acr_cat")
for (d in list(sx_k130, sx_a130, sx_ras))
  for (i in seq_len(nrow(d))) cat(sprintf("  %-6s %-10s %5.1f (%5.1f to %5.1f) n=%d\n",
                                          d$sex[i], d$level[i], d$est[i], d$lcl[i], d$ucl[i], d$n[i]))
keep("women vs men, ctrl130 (adj. age, log KFRE)",
     qglm("ctrl130 ~ female + log(kfre5_pct) + ns(age, 3)", tCKD), "female")
INTER <- list(
  c("ctrl130 x log KFRE",     "ctrl130 ~ log(kfre5_pct) * female + ns(age, 3)", "tCKD", "b"),
  c("ctrl120 x log KFRE",     "ctrl120 ~ log(kfre5_pct) * female + ns(age, 3)", "tCKD", "b"),
  c("ctrl130 x log ACR",      "ctrl130 ~ log(uacr) * female + ns(age, 3)",      "tCKD", "b"),
  c("n_classes x log ACR",    "n_classes ~ log(uacr) * female + ns(age, 3)",    "tMED", "g"),
  c("aTRH x log ACR",         "aTRH ~ log(uacr) * female + ns(age, 3)",         "tMED", "b"),
  c("ras_blocker x log ACR",  "ras_blocker ~ log(uacr) * female + ns(age, 3)",  "tMED", "b"))
for (x in INTER) {
  m <- qglm(x[2], get(x[3]), x[4] == "b")
  keep(paste("sex interaction:", x[1]), m,
       grep(":", rownames(summary(m)$coefficients), value = TRUE)[1], odds = x[4] == "b")
}

## =====================================================================================
cat("\n=== RESULT 6  People excluded for missing blood pressure (raw NHANES) =========\n")
## The analytic file holds only participants with a measured BP, so this rebuilds the cohort
## from the raw NHANES public files with the same steps as the original build, checks that it
## returns exactly the analytic file's participants, and compares the excluded with the kept.
MISS <- NULL; FLOW <- NULL
if (RAW_NHANES_CHECK) MISS <- tryCatch({
  if (!requireNamespace("haven", quietly = TRUE)) stop("package 'haven' is not installed")
  dir.create(RAW_DIR, showWarnings = FALSE, recursive = TRUE)
  RAW <- list(
    `2011-2012` = list(yr = 2011, f = c("DEMO_G", "BIOPRO_G", "ALB_CR_G", "BPX_G"),  sy = "BPXSY",  di = "BPXDI",  wt = "WTMEC2YR", yrs = 2),
    `2013-2014` = list(yr = 2013, f = c("DEMO_H", "BIOPRO_H", "ALB_CR_H", "BPX_H"),  sy = "BPXSY",  di = "BPXDI",  wt = "WTMEC2YR", yrs = 2),
    `2015-2016` = list(yr = 2015, f = c("DEMO_I", "BIOPRO_I", "ALB_CR_I", "BPX_I"),  sy = "BPXSY",  di = "BPXDI",  wt = "WTMEC2YR", yrs = 2),
    `2017-2020` = list(yr = 2017, f = c("P_DEMO", "P_BIOPRO", "P_ALB_CR", "P_BPXO"), sy = "BPXOSY", di = "BPXODI", wt = "WTMECPRP", yrs = 3.2),
    `2021-2023` = list(yr = 2021, f = c("DEMO_L", "BIOPRO_L", "ALB_CR_L", "BPXO_L"), sy = "BPXOSY", di = "BPXODI", wt = "WTMEC2YR", yrs = 2))
  get_xpt <- function(yr, f) {
    p <- file.path(RAW_DIR, paste0(f, ".xpt"))
    if (!file.exists(p) || file.size(p) < 10000) {
      download.file(sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", yr, f),
                    p, mode = "wb", quiet = TRUE)
      if (!identical(readBin(p, "raw", 6), charToRaw("HEADER"))) {
        unlink(p); stop(f, ".xpt: the download is not a SAS transport file") }
    }
    haven::read_xpt(p)
  }
  ckdepi <- function(scr, age, fem) { k <- ifelse(fem, 0.7, 0.9); a <- ifelse(fem, -0.241, -0.302)
    142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^(-1.2) * 0.9938^age * ifelse(fem, 1.012, 1) }
  X <- bind_rows(lapply(names(RAW), function(cy) {
    k <- RAW[[cy]]
    dm <- get_xpt(k$yr, k$f[1]); bi <- get_xpt(k$yr, k$f[2]); al <- get_xpt(k$yr, k$f[3]); bp <- get_xpt(k$yr, k$f[4])
    sm <- as.matrix(bp[, grep(paste0("^", k$sy, "[1-4]$"), names(bp))]); sm[sm == 0] <- NA   # 0 = not obtained
    dm_ <- as.matrix(bp[, grep(paste0("^", k$di, "[1-4]$"), names(bp))]); dm_[dm_ == 0] <- NA
    data.frame(SEQN = dm$SEQN, female = dm$RIAGENDR == 2, age = dm$RIDAGEYR,
               pregnant = !is.na(dm$RIDEXPRG) & dm$RIDEXPRG == 1, wtmec = dm[[k$wt]], yrs = k$yrs) |>
      left_join(data.frame(SEQN = bi$SEQN, scr = bi$LBXSCR), by = "SEQN") |>
      left_join(data.frame(SEQN = al$SEQN, uacr = al$URDACT), by = "SEQN") |>
      left_join(data.frame(SEQN = bp$SEQN, sbp = rowMeans(sm, na.rm = TRUE),
                           dbp = rowMeans(dm_, na.rm = TRUE)), by = "SEQN")
  }))
  X$sbp[!is.finite(X$sbp)] <- NA; X$dbp[!is.finite(X$dbp)] <- NA
  X$egfr <- ckdepi(X$scr, X$age, X$female)
  st <- list(); stp <- function(d, s) { st[[length(st) + 1]] <<- data.frame(step = s, n = nrow(d)); d }
  k0 <- stp(X, "MEC participants, all ages") |> filter(age >= 20) |> stp("Age 20+") |>
    filter(!pregnant) |> stp("Not pregnant") |>
    filter(!is.na(wtmec), wtmec > 0) |> stp("Positive MEC exam weight") |>
    filter(!is.na(egfr)) |> stp("Serum creatinine available") |>
    filter(egfr < 60, egfr >= 15) |> stp("eGFR 15-59 (CKD G3-G4)") |>
    filter(!is.na(uacr)) |> stp("Urine ACR available")
  k0$bp <- !is.na(k0$sbp) & !is.na(k0$dbp)
  FLOW <- bind_rows(st, data.frame(step = "Blood pressure measured", n = sum(k0$bp)))
  k0$w <- k0$wtmec * k0$yrs / sum(sapply(RAW, `[[`, "yrs"))
  wmed <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]] }
  cmp <- function(g, lab) data.frame(group = lab, n = nrow(g),
    age_mean = mean(g$age), female_pct = 100 * mean(g$female),
    egfr_mean = mean(g$egfr), uacr_median = median(g$uacr),
    age_mean_wt = weighted.mean(g$age, g$w), female_pct_wt = 100 * weighted.mean(g$female, g$w),
    egfr_mean_wt = weighted.mean(g$egfr, g$w), uacr_median_wt = wmed(g$uacr, g$w))
  out <- rbind(cmp(k0[!k0$bp, ], "missing BP (excluded)"), cmp(k0[k0$bp, ], "BP measured (analytic cohort)"))
  out$same_participants_as_analytic_file <- setequal(k0$SEQN[k0$bp], CKD$SEQN)
  out
}, error = function(e) { cat("  skipped:", conditionMessage(e), "\n"); NULL })
if (!is.null(MISS)) {
  write.csv(FLOW, file.path(OUT_DIR, "cohort_flow_from_raw.csv"), row.names = FALSE)
  write.csv(MISS, file.path(OUT_DIR, "missing_bp_comparison.csv"), row.names = FALSE)
  print(FLOW, row.names = FALSE)
  cat("  rebuilt cohort = analytic file's participants:", MISS$same_participants_as_analytic_file[1], "\n")
  print(format(MISS[, 1:10], digits = 3, nsmall = 1), row.names = FALSE)
  cat("  (columns without _wt are unweighted sample values; _wt are survey-weighted)\n")
}

## ---- tables ----------------------------------------------------------------------------
EST <- bind_rows(
  tag(k130, "ctrl130 by KFRE band"), tag(k120, "ctrl120 by KFRE band"),
  tag(a130, "ctrl130 by albuminuria"), tag(a120, "ctrl120 by albuminuria"),
  tag(e130, "ctrl130 by eGFR"), tag(e120, "ctrl120 by eGFR"),
  tag(cls, "mean classes by albuminuria"), tag(ge3, "pct >=3 classes by albuminuria"),
  tag(ras, "pct RAS blocker by albuminuria"), tag(mra, "pct MRA by albuminuria"),
  tag(trh, "pct aTRH by albuminuria"), tag(ctl, "ctrl130 by albuminuria, regimen known"),
  tag(cyc_ckd, "ctrl130 by cycle, CKD"), tag(cyc_no, "ctrl130 by cycle, no CKD"),
  tag(cyc_120, "ctrl120 by cycle, CKD"), tag(cyc_lo, "ctrl130 by cycle, CKD KFRE <5%"),
  tag(cyc_hi, "ctrl130 by cycle, CKD KFRE >=5%"),
  tag(sx_k130, "ctrl130 by KFRE band, by sex"), tag(sx_a130, "ctrl130 by albuminuria, by sex"),
  tag(sx_ras, "pct RAS blocker by albuminuria, by sex")) |>
  relocate(series, any_of("sex"))
EST$ci_method <- ifelse(grepl("mean classes", EST$series), "wald", CI_METHOD)
write.csv(EST, file.path(OUT_DIR, "replication_estimates.csv"), row.names = FALSE)
MOD <- bind_rows(MODELS)
write.csv(MOD, file.path(OUT_DIR, "replication_models.csv"), row.names = FALSE)

## ---- check against the published letter -------------------------------------------------
gv <- function(d, lv) d$est[match(lv, d$level)]
gm <- function(name) MOD$estimate[MOD$model == name][1]
CHK <- data.frame(item = character(), published = numeric(), replicated = numeric(),
                  digits = integer())
add <- function(item, pub, rep, dg = 1) {
  rep <- if (length(rep) == 0 || is.null(rep) || is.na(rep[1])) NA_real_ else round(rep[1], dg)
  CHK[nrow(CHK) + 1, ] <<- list(item, pub, rep, dg)
}
add("n CKD G3-G4", 2019, nrow(CKD), 0);  add("n CKD treated", 1409, nrow(TR), 0)
add("n no-CKD treated", 6305, sum(NOCKD$bp_tx == 1), 0); add("n regimen known", 1087, nrow(MEDS), 0)
for (i in 1:3) add(paste("<130/80, KFRE", KB[i]), c(46.5, 43.8, 28.2)[i], k130$est[i])
for (i in 1:3) add(paste("SBP<120, KFRE", KB[i]), c(32.4, 28.2, 15.0)[i], k120$est[i])
add("difference <130/80, >=5% vs <1%", -18.3, RD$est[1]); add("  lower CI", -27.5, RD$lcl[1])
add("  upper CI", -9.1, RD$ucl[1]); add("difference SBP<120, >=5% vs <1%", -17.5, RD$est[2])
add("OR per log KFRE", 0.85, gm("ctrl130 ~ log KFRE"), 2)
for (i in 1:3) add(paste("<130/80,", AC[i]), c(51.0, 37.5, 14.9)[i], a130$est[i])
for (i in 1:3) add(paste("<130/80, eGFR", EG[i]), c(43.3, 48.0, 33.6)[i], e130$est[i])
add("OR per log ACR (mutually adjusted)", 0.70, gm("mutually adjusted: ACR (per log unit)"), 2)
add("OR per SD eGFR (mutually adjusted)", 0.82, gm("mutually adjusted: eGFR (per SD)"), 2)
add("OR per log KFRE within A1", 1.27, gm("within A1: ctrl130 ~ log KFRE"), 2)
for (i in 1:3) add(paste("mean classes,", AC[i]), c(2.17, 2.43, 2.95)[i], cls$est[i], 2)
add("% >=3 classes, A1", 34.4, ge3$est[1]); add("% >=3 classes, A3", 58.6, ge3$est[3])
add("classes per log ACR", 0.142, gm("n_classes ~ log ACR"), 3)
add("attenuation for class count, %", 2.3, ATT$attenuation_pct[1])
add("attenuation for duration, %", 2.9, ATT$attenuation_pct[2])
add("% aTRH, A1", 21.0, trh$est[1]); add("% aTRH, A3", 44.5, trh$est[3])
add("% RAS blocker, A3", 66.0, ras$est[3]); add("RAS blocker OR per log ACR", 0.97, gm("ras_blocker ~ log ACR"), 2)
add("% MRA, A3", 6.2, mra$est[3])
add("no CKD <130/80, 2011-2012", 48.9, cyc_no$est[1]); add("no CKD <130/80, 2021-2023", 40.9, cyc_no$est[5])
add("trend OR/yr, no CKD", 0.974, gm("trend per year: no CKD, <130/80"), 3)
add("trend OR/yr, CKD", 1.016, gm("trend per year: CKD, <130/80"), 3)
add("difference in trends OR", 1.046, gm("difference in trends (CKD x year)"), 3)
add("CKD SBP<120, 2011-2012", 23.4, cyc_120$est[1]); add("CKD SBP<120, 2021-2023", 30.2, cyc_120$est[5])
## confidence intervals reported in the letter
gl <- function(name) MOD$lcl[MOD$model == name][1]; gu <- function(name) MOD$ucl[MOD$model == name][1]
ci2 <- function(lab, name, lo, hi, dg = 2) {
  add(paste(lab, "- lower CI"), lo, gl(name), dg); add(paste(lab, "- upper CI"), hi, gu(name), dg) }
add("difference SBP<120 - lower CI", -24.5, RD$lcl[2]); add("difference SBP<120 - upper CI", -10.4, RD$ucl[2])
for (i in 1:3) {
  add(paste("<130/80, KFRE", KB[i], "- lower CI"), c(42.1, 36.5, 20.6)[i], k130$lcl[i])
  add(paste("<130/80, KFRE", KB[i], "- upper CI"), c(50.9, 51.3, 37.2)[i], k130$ucl[i]) }
ci2("OR per log KFRE", "ctrl130 ~ log KFRE", 0.78, 0.93)
ci2("OR per log ACR (mutually adjusted)", "mutually adjusted: ACR (per log unit)", 0.64, 0.76)
ci2("OR per SD eGFR (mutually adjusted)", "mutually adjusted: eGFR (per SD)", 0.70, 0.96)
ci2("OR per log KFRE within A1", "within A1: ctrl130 ~ log KFRE", 1.07, 1.49)
ci2("classes per log ACR", "n_classes ~ log ACR", 0.09, 0.19)
ci2("RAS blocker OR per log ACR", "ras_blocker ~ log ACR", 0.87, 1.08)
ci2("trend OR/yr, no CKD", "trend per year: no CKD, <130/80", 0.954, 0.994, 3)
ci2("trend OR/yr, CKD", "trend per year: CKD, <130/80", 0.983, 1.051, 3)
ci2("difference in trends OR", "difference in trends (CKD x year)", 1.005, 1.089, 3)
add("trend OR/yr, CKD SBP<120", 1.037, gm("trend per year: CKD, SBP <120"), 3)
ci2("trend OR/yr, CKD SBP<120", "trend per year: CKD, SBP <120", 1.006, 1.070, 3)
## other numbers in the letter
add("P for sex x log KFRE interaction (control)", 0.85, MOD$p[MOD$model == "sex interaction: ctrl130 x log KFRE"][1], 2)
add("r, log KFRE vs eGFR within A1", -0.94, gm("correlation log KFRE vs eGFR, A1 (unweighted)"), 2)
add("n treated excluded from treatment analyses", 30, nrow(TRD) - nrow(MEDS), 0)
add("  of whom no antihypertensive on prescription file", 17, sum(TRD$any_aht %in% 0), 0)
add("  of whom no prescription data", 13, sum(is.na(TRD$any_aht)), 0)
mb <- function(col, row) if (is.null(MISS)) NA else MISS[[col]][row]
add("n excluded for missing BP", 125, mb("n", 1), 0)
add("missing BP vs kept: mean age, excluded", 73.3, mb("age_mean", 1)); add("  mean age, kept", 70.8, mb("age_mean", 2))
add("  % female, excluded", 60, mb("female_pct", 1), 0); add("  % female, kept", 51, mb("female_pct", 2), 0)   # 51.46%
add("  mean eGFR, excluded", 45.7, mb("egfr_mean", 1)); add("  mean eGFR, kept", 48.0, mb("egfr_mean", 2))
add("  median UACR, excluded", 25.7, mb("uacr_median", 1)); add("  median UACR, kept", 15.4, mb("uacr_median", 2))
add("rebuilt cohort = analytic file (1 = yes)", 1, as.numeric(mb("same_participants_as_analytic_file", 1)), 0)
CHK$result <- ifelse(is.na(CHK$replicated), "SKIPPED",
               ifelse(abs(CHK$published - CHK$replicated) < 10^-CHK$digits / 2 + 1e-9, "PASS", "FAIL"))
write.csv(CHK, file.path(OUT_DIR, "replication_check.csv"), row.names = FALSE)
cat(sprintf("\n=== CHECK  %d of %d reported numbers reproduced%s ===\n", sum(CHK$result == "PASS"), nrow(CHK),
            if (any(CHK$result == "SKIPPED")) sprintf(" (%d skipped: see replication_check.csv)", sum(CHK$result == "SKIPPED")) else ""))
if (any(CHK$result != "PASS")) print(CHK[CHK$result != "PASS", ], row.names = FALSE)

## =====================================================================================
## FIGURES  -- drawn in the style of the submitted Research Letter figure
## Uppercase panel letters with a short panel title; legend inside each panel (the y axis
## leaves headroom for it); circles + solid lines for the first series, squares + dashed
## lines for the second, so every panel reads in greyscale. Error bars are 95% CIs.
## Colours: blue <130/80 | purple SBP <120 | red albuminuria, CKD, KFRE >=5%, resistance |
## dark grey comparator | greens treatment | teal/orange men/women (Figure S1)
## =====================================================================================
BLUE <- "#1f5fa8"; PURPLE <- "#7a3b8f"; RED <- "#c0392b"; GREY <- "#404040"
GREEN <- "#2e7d5b"; GREEN_L <- "#4f9a74"; TEAL <- "#00798c"; ORANGE <- "#c45f00"
FONT <- "sans"                     # Arial / Helvetica if installed, else Liberation Sans
if (requireNamespace("systemfonts", quietly = TRUE))
  for (f in c("Arial", "Helvetica", "Liberation Sans"))
    if (tolower(systemfonts::match_fonts(f)$path |> basename() |> sub("[-.].*", "", x = _)) %in%
        tolower(gsub(" ", "", f))) { FONT <- f; break }

theme_letter <- theme_classic(base_size = 8, base_family = FONT) +
  theme(axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 8, colour = "black"),
        axis.line = element_line(linewidth = 0.45), axis.ticks = element_line(linewidth = 0.45),
        axis.ticks.length = unit(2.5, "pt"),
        plot.title = element_text(size = 8, hjust = 0, margin = margin(0, 0, 5, 0)),
        plot.title.position = "panel",
        plot.tag = element_text(size = 9, face = "bold", hjust = 0, vjust = 1),
        plot.tag.location = "plot", plot.tag.position = c(0.005, 0.995),
        legend.position = "inside", legend.position.inside = c(0.02, 1),
        legend.justification = c(0, 1), legend.title = element_blank(),
        legend.text = element_text(size = 8), legend.background = element_blank(),
        legend.key = element_blank(), legend.key.width = unit(17, "pt"),
        legend.key.height = unit(10, "pt"), legend.key.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(3, 6, 3, 3))
DODGE <- position_dodge(width = 0.18)
## a point-and-interval panel: `pal` names the series in legend order
pp <- function(d, pal, title, xlab, ylab, shp = c(16, 15), lty = c("solid", "42")) {
  k <- seq_along(pal); d$series <- factor(d$series, names(pal))
  ggplot(d, aes(x, est, colour = series, shape = series, linetype = series, group = series)) +
    geom_line(linewidth = 0.7, position = DODGE) +
    geom_errorbar(aes(ymin = lcl, ymax = ucl), width = 0.12, linewidth = 0.5,
                  linetype = "solid", position = DODGE, key_glyph = "linerange") +
    geom_point(size = 2.2, position = DODGE) +
    scale_colour_manual(values = pal, breaks = names(pal)) +
    scale_shape_manual(values = setNames(shp[k], names(pal)), breaks = names(pal)) +
    scale_linetype_manual(values = setNames(lty[k], names(pal)), breaks = names(pal)) +
    labs(title = title, x = xlab, y = ylab) + theme_letter
}
## y axis: 0 to the next 10 above the widest interval, plus ~25% headroom for the legend;
## limits always contain every interval, so nothing is clipped
yroom <- function(d, by = 10, head = 1.25, cap = 100) {
  top <- 10 * ceiling(max(d$ucl) / 10); lim <- top * head
  scale_y_continuous(limits = c(0, lim), breaks = seq(0, min(cap, by * floor(lim / by)), by),
                     expand = expansion(mult = c(0.01, 0)))
}
ax  <- function(d, lv, lab) { d$x <- factor(lab[match(d$level, lv)], lab); d }
KBA <- c("<1%", "1% to <5%", "\u22655%")
SEV <- c("Least", "Middle", "Most")
ACA <- c("A1", "A2", "A3")
CY2 <- c("2011\u2013\n2012", "2013\u2013\n2014", "2015\u2013\n2016", "2017\u2013\n2020", "2021\u2013\n2023")

## ---- panels ------------------------------------------------------------------------------
pA <- function() {
  L <- c("<130/80 mm Hg" = BLUE, "SBP <120 mm Hg" = PURPLE)
  d <- rbind(tag(ax(k130, KB, KBA), names(L)[1]), tag(ax(k120, KB, KBA), names(L)[2]))
  pp(d, L, "Control by predicted risk", "KFRE 5-year risk", "At BP goal, %") + yroom(d)
}
pB <- function() {
  L <- c("UACR: <30, 30\u2013299, \u2265300 mg/g" = RED, "eGFR: 45\u201359, 30\u201344, 15\u201329" = GREY)
  d <- rbind(tag(ax(a130, AC, SEV), names(L)[1]), tag(ax(e130, EG, SEV), names(L)[2]))
  pp(d, L, "Control by kidney marker", "Severity category", "At <130/80 mm Hg, %") + yroom(d)
}
pC <- function() {
  L <- c("Mean classes (left)" = GREEN, "On \u22653 classes (right)" = GREEN_L)
  k <- 25                                        # right axis (%) = left axis (classes) x 25
  g <- ax(ge3, AC, ACA); g[c("est", "lcl", "ucl")] <- g[c("est", "lcl", "ucl")] / k
  d <- rbind(tag(ax(cls, AC, ACA), names(L)[1]), tag(g, names(L)[2]))
  top <- ceiling(max(d$ucl))
  pp(d, L, "Treatment intensity", "Albuminuria category", "Antihypertensive classes, n") +
    scale_y_continuous(limits = c(0, top * 1.18), breaks = 0:top,
                       expand = expansion(mult = c(0.01, 0)),
                       sec.axis = sec_axis(~ . * k, name = "On \u22653 classes, %",
                                           breaks = seq(0, 20 * floor((top * k - 1) / 20), 20)))
}
pD <- function() {
  L <- c("ACEi/ARB" = GREEN, "Spironolactone/eplerenone" = GREEN_L)
  d <- rbind(tag(ax(ras, AC, ACA), names(L)[1]), tag(ax(mra, AC, ACA), names(L)[2]))
  pp(d, L, "Use of selected classes", "Albuminuria category", "Treated adults, %") + yroom(d, by = 20)
}
pE <- function() {
  L <- c("Apparent treatment-resistant" = RED, "At <130/80 mm Hg" = BLUE)
  d <- rbind(tag(ax(trh, AC, ACA), names(L)[1]), tag(ax(ctl, AC, ACA), names(L)[2]))
  pp(d, L, "Resistance and control", "Albuminuria category", "Treated adults, %") + yroom(d)
}
trend_panel <- function(a, b, L, title) {
  d <- rbind(tag(ax(a, CY, CY2), names(L)[1]), tag(ax(b, CY, CY2), names(L)[2]))
  p <- pp(d, L, title, "NHANES cycle", "At <130/80 mm Hg, %") + yroom(d)
  ## the shading goes under the data: put it first, after a discrete x scale is set
  p$layers <- c(annotate("rect", xmin = 3.5, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#ececec"),
                annotate("text", x = Inf, y = -Inf, hjust = 1.04, vjust = -0.6, label = "Oscillometric",
                         size = 7 / .pt, family = FONT, colour = "#5f5f5f"),
                p$layers)
  p + scale_x_discrete(limits = CY2)
}
pF  <- function() trend_panel(cyc_ckd, cyc_no, c("CKD G3\u2013G4" = RED, "eGFR \u226560" = GREY),
                              "Temporal trends")
pF2 <- function() trend_panel(cyc_hi, cyc_lo, c("KFRE \u22655%" = RED, "KFRE <5%" = GREY),
                              "Trends by predicted risk")
pS <- function(d, lv, lab, title, xlab, ylab, by = 10) {
  d <- ax(d, lv, lab); d$series <- d$sex
  pp(d, c(Men = TEAL, Women = ORANGE), title, xlab, ylab, shp = c(16, 17)) + yroom(d, by = by)
}

save_fig <- function(p, name, w, h) {
  f <- file.path(OUT_DIR, paste0(name, ".", FIG_FORMAT)); ragg <- requireNamespace("ragg", quietly = TRUE)
  if (FIG_FORMAT == "pdf")
    ggsave(f, p, width = w, height = h, device = if (capabilities("cairo")) cairo_pdf else "pdf")
  else if (FIG_FORMAT == "tiff")
    ggsave(f, p, width = w, height = h, dpi = FIG_DPI, compression = "lzw",
           device = if (ragg) ragg::agg_tiff else "tiff")
  else ggsave(f, p, width = w, height = h, dpi = FIG_DPI,
              device = if (ragg) ragg::agg_png else "png")
  cat("wrote", f, "\n"); invisible(f)
}
TAGS <- plot_annotation(tag_levels = "A")
W <- 7.2   # full page width (183 mm); smallest text is 7 pt at this size

## free(): keep the D and E axis titles next to their own tick labels rather than
## aligned below F's two-line cycle labels (free() needs a flat grid, not nested | and /)
figL <- wrap_plots(pA(), pB(), pC(), free(pD(), type = "label", side = "b"),
                   free(pE(), type = "label", side = "b"), pF(), ncol = 3) + TAGS
fig1 <- (pA() | pB()) + TAGS
fig2 <- (pC() | pD() | pE()) + TAGS
fig3 <- (pF() | pF2()) + TAGS
figS <- (pS(sx_k130, KB, KBA, "Control by predicted risk", "KFRE 5-year risk", "At <130/80 mm Hg, %") |
         pS(sx_a130, AC, ACA, "Control by albuminuria", "Albuminuria category", "At <130/80 mm Hg, %") |
         pS(sx_ras,  AC, ACA, "ACEi/ARB use", "Albuminuria category", "Treated adults, %", by = 20)) + TAGS

FIGS <- c(save_fig(figL, "FigureLetter_composite", W, 5.1),
          save_fig(fig1, "Figure1_control_by_kidney_risk", W, 2.7),
          save_fig(fig2, "Figure2_treatment_by_albuminuria", W, 2.7),
          save_fig(fig3, "Figure3_trends_2011_2023", W, 2.7),
          save_fig(figS, "FigureS1_sex_stratified", W, 2.7))

## ---- legends -----------------------------------------------------------------------------
f1 <- function(x) sub("-", "\u2212", sprintf("%.1f", x))
nC <- nrow(TR); nN <- sum(NOCKD$bp_tx == 1); nM <- nrow(MEDS)
cim <- if (CI_METHOD == "logit") "95% CIs (logit-transformed for percentages)" else "95% CIs"
P <- function(p) if (p < 0.001) "P<0.001" else sprintf("P=%.3f", p)
pI <- setNames(MOD$p, MOD$model)
LEG <- c(
"# Figure legends", "",
paste0("All estimates are age- and sex-adjusted predictive marginal means (Korn\u2013Graubard) from NHANES survey-weighted models pooled over five cycles, 2011\u20132012 to August 2021\u2013August 2023; error bars are ", cim, ". UACR, urine albumin-to-creatinine ratio; KFRE, Kidney Failure Risk Equation; ACEi, ACE inhibitor; ARB, angiotensin receptor blocker."), "",
paste0("**Research Letter Figure. Blood pressure control, treatment composition and secular trend among treated US adults with CKD G3\u2013G4, NHANES 2011\u20132023.** ",
sprintf("**A**, Control at <130/80 mm Hg and at systolic <120 mm Hg across KFRE 5-year kidney failure risk; the adjusted difference between \u22655%% and <1%% was %s percentage points (95%% CI %s to %s) and %s (%s to %s), respectively. **B**, Control at <130/80 mm Hg across albuminuria (UACR) and eGFR (mL/min/1.73 m\u00b2) categories, each ordered least to most severe. **C**, Mean number of antihypertensive classes (left axis) and proportion receiving \u22653 classes (right axis), by albuminuria category (A1 <30, A2 30\u2013299, A3 \u2265300 mg/g). **D**, Use of an ACE inhibitor, ARB or direct renin inhibitor, and of spironolactone or eplerenone. **E**, Apparent treatment-resistant hypertension (uncontrolled on \u22653 classes including a diuretic, or controlled on \u22654) and control at <130/80 mm Hg. **F**, Control at <130/80 mm Hg by survey cycle in adults with CKD G3\u2013G4 and with eGFR \u226560; shading marks cycles measured with an oscillometric device. Panels A, B and F: n=%d treated adults with CKD and %d with eGFR \u226560. Panels C\u2013E: n=%d treated adults with a classifiable regimen, 2011\u2013March 2020, the cycles for which drug names are released.",
        f1(RD$est[1]), f1(RD$lcl[1]), f1(RD$ucl[1]), f1(RD$est[2]), f1(RD$lcl[2]), f1(RD$ucl[2]),
        nC, nN, nM)), "",
paste0("**Figure 1. Blood pressure control falls as predicted kidney failure risk rises, and the gradient follows albuminuria rather than filtration rate.** ",
sprintf("Treated adults aged \u226520 years with CKD G3\u2013G4 (n=%d). **A**, Control at <130/80 mm Hg and at systolic <120 mm Hg by KFRE 5-year risk (n=%s); adjusted difference \u22655%% vs <1%%: %s percentage points (95%% CI %s to %s) and %s (%s to %s). **B**, Control at <130/80 mm Hg by albuminuria category (n=%s) and eGFR category (n=%s), each ordered least to most severe.",
        nC, paste(k130$n, collapse = "/"), f1(RD$est[1]), f1(RD$lcl[1]), f1(RD$ucl[1]),
        f1(RD$est[2]), f1(RD$lcl[2]), f1(RD$ucl[2]),
        paste(a130$n, collapse = "/"), paste(e130$n, collapse = "/"))), "",
paste0("**Figure 2. Treatment intensity rises with albuminuria, but guideline-indicated classes do not.** ",
sprintf("Treated adults with CKD G3\u2013G4 whose antihypertensive regimen could be classified from the prescription file, 2011\u20132012 to March 2020 (n=%d; n=%s in A1/A2/A3). **A**, Mean number of antihypertensive classes (left axis) and proportion on \u22653 classes (right axis). **B**, Use of an ACE inhibitor, ARB or direct renin inhibitor, and of spironolactone or eplerenone. **C**, Apparent treatment-resistant hypertension and control at <130/80 mm Hg.",
        nM, paste(cls$n, collapse = "/"))), "",
paste0("**Figure 3. Blood pressure control over time, 2011\u20132023.** ",
sprintf("Proportion of treated adults at <130/80 mm Hg by survey cycle. **A**, Adults with CKD G3\u2013G4 (n=%d) and with eGFR \u226560 (n=%d); trend per year OR %.3f (P=%.3f) and %.3f (P=%.3f); difference in trends P=%.3f. **B**, Adults with CKD G3\u2013G4 at or above (n=%d) and below (n=%d) the KDIGO nephrology-referral threshold of 5%% KFRE 5-year risk. Shading marks cycles measured with an oscillometric device; earlier cycles used auscultation.",
        nC, nN, MOD$estimate[MOD$model == "trend per year: CKD, <130/80"],
        pI["trend per year: CKD, <130/80"], MOD$estimate[MOD$model == "trend per year: no CKD, <130/80"],
        pI["trend per year: no CKD, <130/80"], pI["difference in trends (CKD x year)"],
        sum(TR$kfre5_pct >= 5), sum(TR$kfre5_pct < 5))), "",
paste0("**Figure S1. Sex-stratified blood pressure control and RAS blockade.** ",
sprintf("Age-adjusted predictive margins within each sex. **A**, Control at <130/80 mm Hg by KFRE 5-year risk (men n=%s; women n=%s). **B**, Control at <130/80 mm Hg by albuminuria category (men n=%s; women n=%s). **C**, Use of an ACE inhibitor, ARB or direct renin inhibitor by albuminuria category, regimen-known sample (men n=%s; women n=%s). Sex interaction on continuous exposures: control \u00d7 log KFRE %s; control \u00d7 log UACR %s; RAS blockade \u00d7 log UACR %s.",
        paste(sx_k130$n[sx_k130$sex == "Men"], collapse = "/"), paste(sx_k130$n[sx_k130$sex == "Women"], collapse = "/"),
        paste(sx_a130$n[sx_a130$sex == "Men"], collapse = "/"), paste(sx_a130$n[sx_a130$sex == "Women"], collapse = "/"),
        paste(sx_ras$n[sx_ras$sex == "Men"], collapse = "/"), paste(sx_ras$n[sx_ras$sex == "Women"], collapse = "/"),
        P(pI["sex interaction: ctrl130 x log KFRE"]), P(pI["sex interaction: ctrl130 x log ACR"]),
        P(pI["sex interaction: ras_blocker x log ACR"]))))
writeLines(LEG, file.path(OUT_DIR, "figure_legends.md"), useBytes = TRUE)
cat("wrote replication_estimates.csv, replication_models.csv, cohort_counts.csv,",
    "replication_check.csv, figure_legends.md\n")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "replication_session_info.txt"))
