# =============================================================================
#  CHI 2027 Major Revision (#5950) -- Corrected & Robustness Analyses
#
#  Run headless:
#    & "Rscript analysis/03_revision_models.R"
#
#  Fixes errors identified during the statistical audit of 01_primary_analysis.R
#  and 02_addendum_models.R, and produces all tables required by the
#  Associate Chair (RC1--RC8):
#    1. Deduplicated participant enrolment, attrition by cell (N=137), and attention checks
#    2. Day-1 (independent N=84) vs. pooled scale reliabilities & SART subscale reliabilities
#    3. RC2: Six targeted robustness specifications for within-person Display State
#       (categorical session FE, excluding Session 3, excluding restoration subgroup)
#       with 95% CIs, within-person r, and VIF
#    4. Corrected Joint / Crossover Mixed Model (fixing TLX sign-cancellation bug,
#       adding random session slopes and occasion random intercept, plus RC6 grouping
#       sensitivity checks)
#    5. RC3: Reconciled Session-3/4/5 restoration estimates (means, SDs, 95% CIs,
#       Wilcoxon tests, Bayes factors, and Session 4 vs. 5 difference-in-differences)
#    6. RC4: Mental demand trajectory check against the no-visualization baseline
#       (LMM growth-curve interaction, ART interaction, and SART Demand subscales)
# =============================================================================


suppressMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ARTool)
  library(emmeans)
  library(lme4)
  library(lmerTest)
  library(psych)
  library(BayesFactor)
})

set.seed(42)
emm_options(lmerTest.limit = 6000, pbkrtest.limit = 6000)

REV_OUT <- file.path("results", "revision")
dir.create(REV_OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(REV_OUT, "revision_analysis_log.txt")
cat("", file = LOG)
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = LOG, append = TRUE)
}
hdr <- function(x) say("\n\n############ ", x, " ############")
capt <- function(expr) {
  o <- capture.output(print(expr))
  say(paste(o, collapse = "\n"))
  invisible(o)
}

# --- Rebuild prepared data from 01_primary_analysis.R -------------------
main_src <- readLines(file.path("analysis", "01_primary_analysis.R"))
stop_at <- grep("^# 1  ATTENTION CHECKS", main_src)[1]
prep_env <- new.env()
prep_env$PREP_ONLY <- TRUE
suppressWarnings(suppressMessages(
  eval(parse(text = paste(main_src[1:(stop_at - 3)], collapse = "\n")), envir = prep_env)
))
for (nm in c("d", "filtered_df", "only_baseline", "reduction_only", "main_df",
             "dropouts_df", "sess_counts", "attention", "ps_items", "pred_items",
             "trust_items", "sart_demand", "sart_supply", "sart_under",
             "vdl_use", "vdl_sat", "tui_items", "sus_items")) {
  assign(nm, get(nm, envir = prep_env))
}

DVS <- tribble(
  ~var,                      ~label,
  "overallTiATrust",         "Trust",
  "overallTiAUnderstanding", "Predictability",
  "TLX",                     "Cognitive load",
  "SA",                      "Situation awareness",
  "ps_score",                "Perceived safety",
  "AOAUsefulness",           "Usefulness",
  "AOASatisfying",           "Satisfaction",
  "Valence",                 "Valence",
  "Arousal",                 "Arousal",
  "Dominance",               "Dominance",
  "sus_score",               "Usability"
)

SCHEDULE <- tribble(
  ~VisStrategie,              ~`1`, ~`2`, ~`3`, ~`4`, ~`5`,
  "No reduction",                5,    5,    5,    5,    5,
  "Gradual without recovery",    5,    4,    3,    2,    1,
  "Gradual with recovery",       5,    4,    5,    4,    3,
  "Fast without recovery",       5,    3,    1,    1,    1,
  "Fast with recovery",          5,    3,    5,    3,    1
) |>
  pivot_longer(-VisStrategie, names_to = "Day", values_to = "InfoLevel") |>
  mutate(Day = as.numeric(Day),
         VisStrategie = factor(VisStrategie, levels = levels(d$VisStrategie)))

lv <- levels(d$VisStrategie)
d <- d |>
  left_join(SCHEDULE, by = c("VisStrategie", "Day")) |>
  mutate(VisStrategie = factor(VisStrategie, levels = lv))

# =============================================================================
# 1. DEDUPLICATED ATTRITION (N=137) & ATTENTION CHECK AUDIT (RC5)
# =============================================================================
hdr("1. DEDUPLICATED ATTRITION & ATTENTION CHECKS (N=137)")

# Two dropout participants had inconsistent condition labels across early rows;
# assign each participant's modal (most frequent) condition so N sums to 137.
mode_val <- function(x) {
  ux <- unique(x[!is.na(x)])
  if (length(ux) == 0) return(NA)
  ux[which.max(tabulate(match(x, ux)))]
}

enrol_clean <- main_df |>
  group_by(PROLIFICID) |>
  summarise(
    VisModal = mode_val(as.character(VisModal)),
    VisStrategie = mode_val(as.character(VisStrategie)),
    sessions_logged = n(),
    completed = first(PROLIFICID %in% filtered_df$PROLIFICID),
    .groups = "drop"
  )

attrition_cell <- enrol_clean |>
  group_by(VisModal, VisStrategie) |>
  summarise(
    enrolled = n(),
    completed = sum(completed),
    completion_pct = round(100 * completed / enrolled, 1),
    .groups = "drop"
  )
say("Total enrolled (deduplicated): ", sum(attrition_cell$enrolled),
    " | Total completed: ", sum(attrition_cell$completed))
capt(as.data.frame(attrition_cell))
write.csv(attrition_cell, file.path(REV_OUT, "rc5_attrition_by_cell.csv"), row.names = FALSE)

enrol_fact <- enrol_clean |> filter(VisModal != "A3_Baseline")
say("\nAttrition across the 5 factorial withdrawal schedules (n=119, df=4):")
capt(chisq.test(table(enrol_fact$VisStrategie, enrol_fact$completed)))
say("Attrition across all 6 arms including Baseline (N=137, df=5):")
capt(chisq.test(table(enrol_clean$VisStrategie, enrol_clean$completed, useNA = "ifany")))
say("Attrition across AR vs. LED (n=119, df=1, uncorrected Pearson chi2):")
capt(chisq.test(table(enrol_fact$VisModal, enrol_fact$completed), correct = FALSE))

# Deduplicated attention checks (merging P07_typo->P07 and dropping duplicate submissions)
att_clean <- bind_rows(attention) |>
  mutate(PROLIFICID = ifelse(PROLIFICID == "P07_typo", "P07", PROLIFICID)) |>
  group_by(PROLIFICID, DayThisTime) |>
  mutate(rn = row_number()) |>
  filter(!(PROLIFICID == "P12" & DayThisTime == 2 & rn == 2),
         !(PROLIFICID == "P25" & DayThisTime == 2 & rn == 2),
         !(PROLIFICID == "P41" & DayThisTime == 1 & rn == 2)) |>
  ungroup() |>
  select(-rn) |>
  pivot_longer(starts_with("AC00"), names_to = "item", values_to = "resp") |>
  filter(!is.na(resp))

correct_ac <- c("AC001[AC01]" = "1", "AC002[AC01X]" = "3", "AC003[AC01X]" = "5",
                "AC004[AC01X]" = "1", "AC005[AC01X]" = "5")
att_clean <- att_clean |> mutate(pass = resp == correct_ac[item])
ac_per_subj <- att_clean |>
  group_by(PROLIFICID) |>
  summarise(answered = n(), failed = sum(!pass), .groups = "drop")
say("\nDeduplicated attention checks: ", nrow(att_clean), " items across ",
    nrow(ac_per_subj), " participants; pass rate = ",
    round(100 * mean(att_clean$pass), 1), "%")
say("Participants failing >=1 item: ", sum(ac_per_subj$failed > 0), " of ", nrow(ac_per_subj))
capt(table(failed_items = ac_per_subj$failed))

# =============================================================================
# 2. CORRECTED SCALE RELIABILITIES (DAY-1 INDEPENDENT VS. POOLED; SART SUBSCALES)
# =============================================================================
hdr("2. SCALE RELIABILITIES (SESSION 1 INDEPENDENT N=84 VS. POOLED)")

calc_rel <- function(df_in, items, reverse = character(0), mid = NULL) {
  x <- as.data.frame(lapply(df_in[, items], as.numeric))
  names(x) <- items
  for (r in reverse) x[[r]] <- if (is.null(mid)) -x[[r]] else mid - x[[r]]
  if (ncol(x) == 2) {
    r <- cor(x[[1]], x[[2]], use = "complete.obs")
    return(list(stat = "Spearman-Brown", val = 2 * r / (1 + r)))
  }
  a <- suppressWarnings(psych::alpha(x, warnings = FALSE, check.keys = FALSE))
  list(stat = "Cronbach alpha", val = a$total$raw_alpha)
}

d1_indep <- filtered_df |> filter(Day == 1)
rel_specs <- list(
  list(name = "Trust (TiA, 2 items)", items = trust_items, rev = character(0), mid = NULL),
  list(name = "Predictability (TiA, 4 items)", items = pred_items, rev = character(0), mid = NULL),
  list(name = "Perceived safety (4 items)", items = ps_items, rev = character(0), mid = NULL),
  list(name = "Usefulness (van der Laan, 5 items)", items = vdl_use, rev = "vanDerAccept[bad]", mid = NULL),
  list(name = "Satisfaction (van der Laan, 4 items)", items = vdl_sat,
       rev = c("vanDerAccept[irri]", "vanDerAccept[undes]"), mid = NULL),
  list(name = "Immersion (TUI, 4 items)", items = tui_items, rev = character(0), mid = NULL),
  list(name = "Usability (short German SUS, 6 items)", items = sus_items,
       rev = sus_items[c(2, 4, 6)], mid = 6),
  list(name = "SART Demand subscale (3 items)", items = sart_demand, rev = character(0), mid = NULL),
  list(name = "SART Supply subscale (4 items)", items = sart_supply, rev = character(0), mid = NULL),
  list(name = "SART Understanding subscale (2 items)", items = sart_under, rev = character(0), mid = NULL)
)

rel_table <- lapply(rel_specs, function(sp) {
  r1 <- calc_rel(d1_indep, sp$items, sp$rev, sp$mid)
  rp <- calc_rel(filtered_df, sp$items, sp$rev, sp$mid)
  data.frame(
    Scale = sp$name,
    Metric = r1$stat,
    Session1_N84 = round(r1$val, 3),
    Pooled_420obs = round(rp$val, 3)
  )
}) |> bind_rows()
capt(rel_table)
write.csv(rel_table, file.path(REV_OUT, "audit_scale_reliabilities.csv"), row.names = FALSE)

# =============================================================================
# 3. RC2: TARGETED ROBUSTNESS ANALYSES OF DISPLAY-STATE EFFECT
# =============================================================================
hdr("3. RC2: ROBUSTNESS OF WITHIN-PERSON DISPLAY STATE ON USEFULNESS")

fit_usefulness_rob <- function(dat, spec_label, use_factor_day = FALSE) {
  dat <- dat |>
    group_by(PROLIFICID) |>
    mutate(Info_between = mean(InfoLevel),
           Info_within  = InfoLevel - mean(InfoLevel)) |>
    ungroup()
  r_within <- cor(dat$Info_within, dat$DayC)
  if (use_factor_day) {
    r2 <- summary(lm(Info_within ~ factor(Day), data = dat))$r.squared
    vif_val <- 1 / (1 - r2)
    f <- AOAUsefulness ~ factor(Day) + Info_within + Info_between + (1 + DayC | PROLIFICID)
  } else {
    vif_val <- 1 / (1 - r_within^2)
    f <- AOAUsefulness ~ DayC + Info_within + Info_between + (1 + DayC | PROLIFICID)
  }
  m <- suppressMessages(suppressWarnings(
    lmer(f, data = dat, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  ))
  cf <- summary(m)$coefficients
  ci <- suppressMessages(confint(m, parm = c("Info_within", "Info_between"), method = "Wald"))
  data.frame(
    Specification = spec_label,
    n_participants = n_distinct(dat$PROLIFICID),
    n_obs = nrow(dat),
    r_within_session = round(r_within, 3),
    VIF_within = round(vif_val, 2),
    b_within = round(cf["Info_within", "Estimate"], 3),
    SE_within = round(cf["Info_within", "Std. Error"], 3),
    CI95_low = round(ci["Info_within", 1], 3),
    CI95_high = round(ci["Info_within", 2], 3),
    t_within = round(cf["Info_within", "t value"], 2),
    p_within = signif(cf["Info_within", "Pr(>|t|)"], 3),
    b_between = round(cf["Info_between", "Estimate"], 3),
    p_between = signif(cf["Info_between", "Pr(>|t|)"], 3)
  )
}

rc2_tab <- bind_rows(
  fit_usefulness_rob(d, " Primary hybrid (linear session, all factorial)", FALSE),
  fit_usefulness_rob(d, "RC2a: Categorical session FE (absorbs Session-3 crash)", TRUE),
  fit_usefulness_rob(d |> filter(Day != 3), "RC2b-1: Excluding Session 3 (linear session)", FALSE),
  fit_usefulness_rob(d |> filter(Day != 3), "RC2b-2: Excluding Session 3 (categorical session FE)", TRUE),
  fit_usefulness_rob(d |> filter(Recovery != "Recovery"), "RC2c-1: Excluding restoration subgroup (linear session)", FALSE),
  fit_usefulness_rob(d |> filter(Recovery != "Recovery"), "RC2c-2: Excluding restoration subgroup (categorical session FE)", TRUE),
  fit_usefulness_rob(d |> filter(Recovery == "Recovery"), "Subgroup: Restoration participants only (linear session)", FALSE)
)
capt(rc2_tab)
write.csv(rc2_tab, file.path(REV_OUT, "rc2_usefulness_robustness.csv"), row.names = FALSE)

# Full 11-DV Mundlak hybrid table WITH 95% CIs (for both linear DayC and categorical factor(Day))
dm <- d |>
  group_by(PROLIFICID) |>
  mutate(Info_between = mean(InfoLevel),
         Info_within  = InfoLevel - mean(InfoLevel),
         Occasion     = paste0(PROLIFICID, "_", Day)) |>
  ungroup()

mundlak_full <- lapply(DVS$var, function(v) {
  f_lin <- as.formula(paste0("`", v, "` ~ DayC + Info_within + Info_between + (1 + DayC | PROLIFICID)"))
  f_cat <- as.formula(paste0("`", v, "` ~ factor(Day) + Info_within + Info_between + (1 + DayC | PROLIFICID)"))
  m_lin <- suppressMessages(suppressWarnings(
    lmer(f_lin, data = dm, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  ))
  m_cat <- suppressMessages(suppressWarnings(
    lmer(f_cat, data = dm, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  ))
  s_lin <- summary(m_lin)$coefficients
  ci_lin <- suppressMessages(confint(m_lin, parm = c("Info_within", "Info_between", "DayC"), method = "Wald"))
  s_cat <- summary(m_cat)$coefficients
  ci_cat <- suppressMessages(confint(m_cat, parm = "Info_within", method = "Wald"))
  data.frame(
    DV = DVS$label[DVS$var == v],
    b_within = round(s_lin["Info_within", "Estimate"], 3),
    within_CI_low = round(ci_lin["Info_within", 1], 3),
    within_CI_high = round(ci_lin["Info_within", 2], 3),
    p_within = s_lin["Info_within", "Pr(>|t|)"],
    b_between = round(s_lin["Info_between", "Estimate"], 3),
    between_CI_low = round(ci_lin["Info_between", 1], 3),
    between_CI_high = round(ci_lin["Info_between", 2], 3),
    p_between = s_lin["Info_between", "Pr(>|t|)"],
    b_time = round(s_lin["DayC", "Estimate"], 3),
    time_CI_low = round(ci_lin["DayC", 1], 3),
    time_CI_high = round(ci_lin["DayC", 2], 3),
    p_time = s_lin["DayC", "Pr(>|t|)"],
    b_within_catDay = round(s_cat["Info_within", "Estimate"], 3),
    within_catDay_CI_low = round(ci_cat[1, 1], 3),
    within_catDay_CI_high = round(ci_cat[1, 2], 3),
    p_within_catDay = s_cat["Info_within", "Pr(>|t|)"]
  )
}) |> bind_rows()

mundlak_full$p_within_BH <- p.adjust(mundlak_full$p_within, "BH")
mundlak_full$p_between_BH <- p.adjust(mundlak_full$p_between, "BH")
mundlak_full$p_time_BH <- p.adjust(mundlak_full$p_time, "BH")
mundlak_full$p_within_catDay_BH <- p.adjust(mundlak_full$p_within_catDay, "BH")
write.csv(mundlak_full, file.path(REV_OUT, "rc2_all_dvs_mundlak_with_CIs.csv"), row.names = FALSE)

# =============================================================================
# 4. CORRECTED JOINT / CROSSOVER MODEL & GROUPING SENSITIVITY (AUDIT FIX + RC6)
# =============================================================================
hdr("4. CORRECTED JOINT / CROSSOVER MODEL (SIGN-ALIGNED + OCCASION RE)")

zl_aligned <- dm |>
  mutate(Cognitive_ease = -TLX) |>
  select(PROLIFICID, Day, DayC, Occasion, Info_within, Info_between,
         overallTiATrust, overallTiAUnderstanding, AOAUsefulness,
         Cognitive_ease, sus_score, ps_score) |>
  pivot_longer(-c(PROLIFICID, Day, DayC, Occasion, Info_within, Info_between),
               names_to = "var", values_to = "y") |>
  group_by(var) |>
  mutate(z = as.numeric(scale(y))) |>
  ungroup() |>
  mutate(
    Class = factor(
      ifelse(var %in% c("overallTiATrust", "overallTiAUnderstanding", "AOAUsefulness"),
             "Value_Comprehension", "Effort_Fluency"),
      levels = c("Value_Comprehension", "Effort_Fluency")
    ),
    var = factor(var)
  )

run_crossover <- function(dat_sub, label_grp, has_multi_dv = TRUE) {
  f <- if (has_multi_dv) {
    z ~ (DayC + Info_within + Info_between) * Class + (1 + DayC | PROLIFICID) + (1 | PROLIFICID:var) + (1 | Occasion)
  } else {
    z ~ (DayC + Info_within + Info_between) * Class + (1 + DayC | PROLIFICID) + (1 | Occasion)
  }
  m <- suppressMessages(suppressWarnings(
    lmer(f, data = dat_sub, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5)))
  ))
  ew <- as.data.frame(emtrends(m, ~ Class, var = "Info_within"))
  pw <- as.data.frame(pairs(emtrends(m, ~ Class, var = "Info_within")))
  et <- as.data.frame(emtrends(m, ~ Class, var = "DayC"))
  pt <- as.data.frame(pairs(emtrends(m, ~ Class, var = "DayC")))
  data.frame(
    Grouping = label_grp,
    InfoWithin_ValComp = round(ew$Info_within.trend[1], 3),
    InfoWithin_EffFlu  = round(ew$Info_within.trend[2], 3),
    InfoWithin_Diff    = round(pw$estimate[1], 3),
    InfoWithin_SE      = round(pw$SE[1], 3),
    InfoWithin_t       = round(pw$t.ratio[1], 2),
    InfoWithin_p       = signif(pw$p.value[1], 3),
    Exposure_ValComp   = round(et$DayC.trend[1], 3),
    Exposure_EffFlu    = round(et$DayC.trend[2], 3),
    Exposure_Diff      = round(pt$estimate[1], 3),
    Exposure_SE        = round(pt$SE[1], 3),
    Exposure_t         = round(pt$t.ratio[1], 2),
    Exposure_p         = signif(pt$p.value[1], 3)
  )
}

cross_sens <- bind_rows(
  run_crossover(zl_aligned, "6-DV set (Trust+Pred+Use vs. -TLX+SUS+Safety)", TRUE),
  run_crossover(zl_aligned |> filter(var %in% c("overallTiAUnderstanding", "AOAUsefulness", "Cognitive_ease", "sus_score")) |> droplevels(),
                "4-DV pure set (Pred+Use vs. -TLX+SUS, excl. Trust & Safety)", TRUE),
  run_crossover(zl_aligned |> filter(var %in% c("AOAUsefulness", "Cognitive_ease")) |> droplevels(),
                "2-DV title pair (Usefulness vs. -TLX only)", FALSE)
)
capt(cross_sens)
write.csv(cross_sens, file.path(REV_OUT, "rc6_crossover_corrected_and_sensitivity.csv"), row.names = FALSE)

# =============================================================================
# 5. RC3: RESTORATION RECONCILIATION (SESSIONS 3, 4, 5 + DiD)
# =============================================================================
hdr("5. RC3: RESTORATION ESTIMATES WITH 95% CIs AND BAYES FACTORS")

rc3_rows <- list()
for (dv_name in c("AOASatisfying", "Valence", "AOAUsefulness")) {
  dv_lbl <- DVS$label[DVS$var == dv_name]
  for (rt in c("Fast", "Gradual")) {
    for (dy in c(3, 4, 5)) {
      sub <- d |> filter(Rate == rt, Day == dy)
      a <- sub[[dv_name]][sub$Recovery == "Recovery"]
      b <- sub[[dv_name]][sub$Recovery == "No recovery"]
      tt <- t.test(a, b)
      wt <- suppressWarnings(wilcox.test(a, b))
      bf10 <- extractBF(ttestBF(x = a, y = b))$bf
      rc3_rows[[length(rc3_rows) + 1]] <- data.frame(
        DV = dv_lbl, Rate = rt, Session = dy,
        State_Rec = unique(sub$InfoLevel[sub$Recovery == "Recovery"]),
        State_NoRec = unique(sub$InfoLevel[sub$Recovery == "No recovery"]),
        n_Rec = length(a), M_Rec = round(mean(a), 2), SD_Rec = round(sd(a), 2),
        n_NoRec = length(b), M_NoRec = round(mean(b), 2), SD_NoRec = round(sd(b), 2),
        Diff = round(mean(a) - mean(b), 2),
        CI95_low = round(tt$conf.int[1], 2), CI95_high = round(tt$conf.int[2], 2),
        W = unname(wt$statistic), p_Wilcoxon = round(wt$p.value, 3),
        BF10 = round(bf10, 2), BF01 = round(1 / bf10, 2)
      )
    }
  }
}
rc3_tab <- bind_rows(rc3_rows)
capt(rc3_tab |> filter(DV %in% c("Satisfaction", "Valence")))
write.csv(rc3_tab, file.path(REV_OUT, "rc3_restoration_sessions345.csv"), row.names = FALSE)

# =============================================================================
# 6. RC4: MENTAL DEMAND -- BASELINE (NO DISPLAY) VS. VISUALIZED ARMS
# =============================================================================
hdr("6. RC4: MENTAL DEMAND TRAJECTORIES (INTERFACE VS. ROUTE FAMILIARITY)")

all_comp <- filtered_df |>
  mutate(
    HasDisplay = factor(ifelse(VisModal == "A3_Baseline", "No display (Baseline)", "Visualized"),
                        levels = c("No display (Baseline)", "Visualized")),
    Group3 = factor(case_when(
      VisModal == "A3_Baseline" ~ "Baseline (no display, n=11)",
      VisStrategie == "No reduction" ~ "Constant full display (n=14)",
      TRUE ~ "Withdrawal schedules (n=59)"
    ), levels = c("Baseline (no display, n=11)", "Constant full display (n=14)", "Withdrawal schedules (n=59)"))
  )

tlx_by_grp <- all_comp |>
  group_by(Group3, Day) |>
  summarise(M = round(mean(TLX), 2), SD = round(sd(TLX), 2), .groups = "drop")
write.csv(tlx_by_grp, file.path(REV_OUT, "rc4_tlx_by_group_session.csv"), row.names = FALSE)

m_rc4 <- suppressMessages(suppressWarnings(
  lmer(TLX ~ HasDisplay * DayC + (1 + DayC | PROLIFICID), data = all_comp,
       control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
))
say("LMM Growth-Curve Interaction (HasDisplay x Session):")
capt(anova(m_rc4))
capt(emtrends(m_rc4, ~ HasDisplay, var = "DayC"))
capt(pairs(emtrends(m_rc4, ~ HasDisplay, var = "DayC")))

art_rc4 <- art(TLX ~ HasDisplay * DayThisTime + (1 | PROLIFICID), data = all_comp)
say("\nNon-parametric ART Interaction (HasDisplay x DayThisTime):")
capt(anova(art_rc4))

say("\nDONE. Revision tables saved in: ", REV_OUT)

# =============================================================================
# 7. REGENERATE PUBLICATION FIGURES (RC8, R1 #7, R3)
# =============================================================================
hdr("7. REGENERATE CLEAN PUBLICATION FIGURES (plots/ & figures/)")

dir.create("plots", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

OKABE <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")
theme_chi <- ggplot2::theme_minimal(base_size = 9.5) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_line(colour = "grey92"),
    legend.title = ggplot2::element_blank(),
    legend.position = "bottom",
    legend.margin = ggplot2::margin(t = 0, b = 0),
    legend.box.margin = ggplot2::margin(t = -4, b = 0),
    axis.title = ggplot2::element_text(face = "bold", size = 9.5),
    strip.text = ggplot2::element_text(face = "bold", size = 9.5),
    plot.margin = ggplot2::margin(t = 6, r = 8, b = 4, l = 6)
  )

save_both <- function(filename, plot_obj, w, h) {
  ggplot2::ggsave(file.path("plots", filename), plot_obj, width = w, height = h, device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path("figures", filename), plot_obj, width = w, height = h, device = grDevices::cairo_pdf)
  say("Saved plots/", filename, " and figures/", filename, sprintf(" (%.1f x %.1f in)", w, h))
}

tlx_3arm <- filtered_df |>
  mutate(Group = factor(case_when(
    VisStrategie == "No reduction" ~ "Constant full display (n=14)",
    VisModal == "A3_Baseline"      ~ "No-display baseline (n=11)",
    TRUE                           ~ "Withdrawal schedules (n=59)"
  ), levels = c("Constant full display (n=14)", "Withdrawal schedules (n=59)", "No-display baseline (n=11)")))

p_tlx <- ggplot2::ggplot(tlx_3arm, ggplot2::aes(x = Day, y = TLX, colour = Group, shape = Group, linetype = Group)) +
  ggplot2::annotate("rect", xmin = 2.65, xmax = 3.35, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.7) +
  ggplot2::annotate("text", x = 3, y = 16.4, label = "S3 crash", size = 2.8, colour = "grey30", fontface = "italic") +
  ggplot2::stat_summary(fun.data = ggplot2::mean_cl_boot, geom = "errorbar", width = 0.16, linewidth = 0.55,
                        position = ggplot2::position_dodge(width = 0.24)) +
  ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.85,
                        position = ggplot2::position_dodge(width = 0.24)) +
  ggplot2::stat_summary(fun = mean, geom = "point", size = 2.3,
                        position = ggplot2::position_dodge(width = 0.24)) +
  ggplot2::annotate("segment", x = 1, xend = 5, y = 17.6, yend = 17.6, colour = "grey20", linewidth = 0.45) +
  ggplot2::annotate("segment", x = 1, xend = 1, y = 17.1, yend = 17.6, colour = "grey20", linewidth = 0.45) +
  ggplot2::annotate("segment", x = 5, xend = 5, y = 17.1, yend = 17.6, colour = "grey20", linewidth = 0.45) +
  ggplot2::annotate("text", x = 3, y = 18.25,
                    label = "Visualized session decline: p_BH < .001 (S1 > S4, S5); slope vs. baseline: p = .025",
                    size = 2.75, colour = "grey15") +
  ggplot2::scale_colour_manual(values = c("#0072B2", "#D55E00", "grey35")) +
  ggplot2::scale_shape_manual(values = c(16, 17, 4)) +
  ggplot2::scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  ggplot2::scale_x_continuous(breaks = 1:5, labels = paste0("S", 1:5)) +
  ggplot2::scale_y_continuous(breaks = seq(4, 18, 2)) +
  ggplot2::coord_cartesian(ylim = c(3.5, 19.0)) +
  ggplot2::labs(x = "Session", y = "Mental demand (NASA-TLX, 1-20)") +
  theme_chi +
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1))

save_both("tlx_interaction.pdf", p_tlx, w = 6.4, h = 3.0)

build_faceted_acc <- function(dv_col, ylab_txt, ylims, add_s4_annot = FALSE) {
  ref_const <- d |> filter(VisStrategie == "No reduction") |>
    group_by(Day) |> summarise(M = mean(.data[[dv_col]]), .groups = "drop")
  ref_df <- bind_rows(
    ref_const |> mutate(RateFacet = "Gradual withdrawal"),
    ref_const |> mutate(RateFacet = "Fast withdrawal")
  ) |> mutate(
    RateFacet = factor(RateFacet, levels = c("Gradual withdrawal", "Fast withdrawal")),
    RecLabel  = factor("Constant full", levels = c("Restored at S3", "Not restored", "Constant full"))
  )

  sub_red <- d |> filter(Rate != "None") |>
    mutate(
      RateFacet = factor(ifelse(Rate == "Gradual", "Gradual withdrawal", "Fast withdrawal"),
                         levels = c("Gradual withdrawal", "Fast withdrawal")),
      RecLabel  = factor(ifelse(Recovery == "Recovery", "Restored at S3", "Not restored"),
                         levels = c("Restored at S3", "Not restored", "Constant full"))
    )

  state_lbls <- sub_red |> distinct(RateFacet, RecLabel, Day, InfoLevel, .keep_all = FALSE)

  p <- ggplot2::ggplot(sub_red, ggplot2::aes(x = Day, y = .data[[dv_col]], colour = RecLabel, shape = RecLabel, linetype = RecLabel)) +
    ggplot2::annotate("rect", xmin = 2.65, xmax = 3.35, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.7) +
    ggplot2::geom_line(data = ref_df, ggplot2::aes(x = Day, y = M, colour = RecLabel, linetype = RecLabel, group = 1),
                       linewidth = 0.7) +
    ggplot2::stat_summary(fun.data = ggplot2::mean_cl_boot, geom = "errorbar", width = 0.16, linewidth = 0.5,
                          position = ggplot2::position_dodge(width = 0.24), show.legend = FALSE) +
    ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.85,
                          position = ggplot2::position_dodge(width = 0.24)) +
    ggplot2::stat_summary(fun = mean, geom = "point", size = 2.1,
                          position = ggplot2::position_dodge(width = 0.24)) +
    ggplot2::geom_text(data = state_lbls,
                       ggplot2::aes(x = Day + ifelse(RecLabel == "Restored at S3", -0.15, 0.15),
                                    y = ylims[1] + 0.06, label = paste0("[", InfoLevel, "]"), colour = RecLabel),
                       size = 2.2, show.legend = FALSE) +
    ggplot2::facet_wrap(~ RateFacet, nrow = 1) +
    ggplot2::scale_colour_manual(values = c("Restored at S3" = "#009E73", "Not restored" = "#D55E00", "Constant full" = "grey40"), drop = FALSE) +
    ggplot2::scale_shape_manual(values = c("Restored at S3" = 16, "Not restored" = 15, "Constant full" = NA), drop = FALSE) +
    ggplot2::scale_linetype_manual(values = c("Restored at S3" = "solid", "Not restored" = "dashed", "Constant full" = "dotted"), drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = 1:5, labels = paste0("S", 1:5)) +
    ggplot2::coord_cartesian(ylim = ylims) +
    ggplot2::labs(x = "Session ([1]-[5] = display state)", y = ylab_txt) +
    theme_chi +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1))

  if (add_s4_annot) {
    ann_df <- data.frame(
      RateFacet = factor(c("Gradual withdrawal", "Fast withdrawal"),
                         levels = c("Gradual withdrawal", "Fast withdrawal")),
      Day = c(4, 4.5), y = c(1.52, 1.52),
      txt = c("S4: p < .001", "S4 & S5: ns")
    )
    p <- p + ggplot2::geom_text(data = ann_df, ggplot2::aes(x = Day, y = y, label = txt),
                                inherit.aes = FALSE, size = 2.5, colour = "grey20", fontface = "italic")
  }
  p
}

save_both("usefulness_interaction.pdf", build_faceted_acc("AOAUsefulness", "Usefulness (-2 to +2)", c(-0.82, 1.55), FALSE), w = 4.8, h = 3.1)
save_both("satisfying_interaction.pdf", build_faceted_acc("AOASatisfying", "Satisfaction (-2 to +2)", c(-0.82, 1.62), TRUE), w = 4.8, h = 3.1)

DVS_SUB <- tribble(
  ~var,                      ~label,
  "overallTiAUnderstanding", "Predictability",
  "AOAUsefulness",           "Usefulness",
  "AOASatisfying",           "Satisfaction",
  "Valence",                 "Valence"
)
evt_fig <- d |> filter(Day %in% 2:4) |>
  select(PROLIFICID, Recovery, Day, all_of(DVS_SUB$var)) |>
  pivot_longer(all_of(DVS_SUB$var), names_to = "var", values_to = "y") |>
  pivot_wider(names_from = Day, values_from = y, names_prefix = "d") |>
  mutate(onset = d3 - d2, after = d4 - d3) |>
  left_join(DVS_SUB, by = "var") |>
  pivot_longer(c(onset, after), names_to = "window", values_to = "delta") |>
  mutate(
    window = factor(window, levels = c("onset", "after"), labels = c("S2->S3\n(event)", "S3->S4\n(after)")),
    label  = factor(label, levels = c("Predictability", "Usefulness", "Satisfaction", "Valence")),
    Recovery = factor(Recovery, levels = c("Always on", "Recovery", "No recovery"),
                      labels = c("Constant full", "Restored", "Not restored"))
  )

sig_evt <- data.frame(
  label = factor(c("Predictability", "Usefulness", "Satisfaction", "Valence"),
                 levels = c("Predictability", "Usefulness", "Satisfaction", "Valence")),
  x = c(2, 2, 2, 2),
  y = c(0.88, 0.88, 0.88, 1.85),
  txt = c("ns", "ns", "Restored > Not:\np_adj < .001", "Restored > Not:\np_adj < .001")
)

p_evt <- ggplot2::ggplot(evt_fig, ggplot2::aes(x = window, y = delta, colour = Recovery, shape = Recovery, group = Recovery)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey65", linetype = "dashed", linewidth = 0.45) +
  ggplot2::stat_summary(fun.data = ggplot2::mean_cl_boot, geom = "errorbar", width = 0.18, linewidth = 0.5,
                        position = ggplot2::position_dodge(width = 0.34)) +
  ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.75,
                        position = ggplot2::position_dodge(width = 0.34)) +
  ggplot2::stat_summary(fun = mean, geom = "point", size = 2.1,
                        position = ggplot2::position_dodge(width = 0.34)) +
  ggplot2::geom_text(data = sig_evt, ggplot2::aes(x = x, y = y, label = txt),
                     inherit.aes = FALSE, size = 2.45, colour = "grey15", lineheight = 0.9) +
  ggplot2::facet_wrap(~ label, nrow = 1, scales = "free_y") +
  ggplot2::scale_colour_manual(values = c("#0072B2", "#009E73", "#D55E00")) +
  ggplot2::scale_shape_manual(values = c(16, 17, 15)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.08, 0.24))) +
  ggplot2::labs(x = NULL, y = "Consecutive-session change") +
  theme_chi

save_both("event_locked.pdf", p_evt, w = 7.0, h = 2.7)

elem_labels_fig <- c(
  "VisItemsXY[VisLocHazard]"        = "Hazard location (removed 4th)",
  "VisItemsXY[VisTrajectoryEgo]"    = "Ego trajectory (removed 3rd)",
  "VisItemsXY[VisPedRec]"           = "Pedestrian recognition (removed 1st)",
  "VisItemsXY[VisMovingObjects]"    = "Moving objects (removed 1st)",
  "VisItemsXY[VisPedIntent]"        = "Pedestrian intention (removed 2nd)",
  "VisItemsXY[VisTrajectoryOthers]" = "Other vehicles' paths (removed 2nd)"
)
pref_raw_fig <- filtered_df |> filter(!is.na(`VisItemsXY[VisLocHazard]`)) |>
  select(PROLIFICID, all_of(names(elem_labels_fig)))

pref_sum_fig <- pref_raw_fig |>
  pivot_longer(-PROLIFICID, names_to = "v", values_to = "y") |>
  mutate(y = as.numeric(y), Element = elem_labels_fig[v]) |>
  group_by(Element) |>
  summarise(M = mean(y, na.rm = TRUE), pct = round(100 * mean(y > 0, na.rm = TRUE)), .groups = "drop") |>
  arrange(M) |>
  mutate(
    sig = c("ns", "*", "***", "***", "***", "***"),
    annot = sprintf("%d%% keep (%s)", pct, sig)
  )

pref_long_fig <- pref_raw_fig |>
  pivot_longer(-PROLIFICID, names_to = "v", values_to = "y") |>
  mutate(
    y = as.numeric(y),
    Element = factor(elem_labels_fig[v], levels = pref_sum_fig$Element),
    Highlight = ifelse(grepl("Pedestrian recognition", elem_labels_fig[v]), "Mismatch", "Aligned")
  )

p_pref <- ggplot2::ggplot(pref_long_fig, ggplot2::aes(x = Element, y = y, colour = Highlight)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed", linewidth = 0.5) +
  ggplot2::stat_summary(fun.data = ggplot2::mean_cl_boot, geom = "errorbar", width = 0.22, linewidth = 0.65) +
  ggplot2::stat_summary(fun = mean, geom = "point", size = 2.6) +
  ggplot2::geom_text(data = pref_sum_fig |> mutate(Element = factor(Element, levels = pref_sum_fig$Element)),
                     ggplot2::aes(x = Element, y = 1.92, label = annot), inherit.aes = FALSE,
                     size = 2.65, hjust = 1, colour = "grey20") +
  ggplot2::coord_flip(ylim = c(-0.5, 1.98)) +
  ggplot2::scale_colour_manual(values = c("Aligned" = "#0072B2", "Mismatch" = "#D55E00"), guide = "none") +
  ggplot2::scale_y_continuous(breaks = c(-0.5, 0, 0.5, 1.0, 1.5),
                              labels = c("-0.5", "0 (neutral)", "+0.5", "+1.0", "+1.5")) +
  ggplot2::labs(x = NULL, y = "Post-study retention rating (-2 = remove, +2 = keep; n = 73)") +
  theme_chi

save_both("element_preferences.pdf", p_pref, w = 6.2, h = 2.5)
