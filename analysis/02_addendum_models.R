# =============================================================================
#  Addendum analyses for the CHI 2027 submission.
#
#  Run AFTER analysis/01_primary_analysis.R; this script re-creates the prepared
#  data by sourcing the preparation part of it, then runs the analyses that an
#  adversarial review identified as missing or mis-specified:
#
#   A  Holm correction ACROSS SESSIONS for the rate/recovery simple effects.
#      emmeans(pairwise ~ f | Day, adjust="holm") is a no-op when f has two
#      levels: there is one contrast per stratum, so nothing is adjusted.
#   B  A hybrid (Mundlak) specification for RQ4. The original model entered
#      InfoLevel raw with only a random intercept, so the no-reduction group,
#      pinned at InfoLevel = 5 on every session, contributed only BETWEEN-person
#      information. Decomposing into person-mean and person-centred components
#      separates "this participant saw more today" from "this participant was
#      in a richer condition", and a random session slope is added.
#   C  A FORMAL test of the dissociation. The paper claimed a dissociation from
#      eleven separate models, which is the difference-between-significant-and-
#      not-significant fallacy. Here all DVs are z-scored and stacked, and the
#      DV x predictor interaction is tested directly.
#   D  Complete reporting: every p < .05 in the rate/recovery family, the
#      omnibus effect that went unenumerated, and honest test counts.
#   E  Attention-check pass rates and the playback-check audit.
#   F  Differential attrition by condition.
#   G  Element rankings by modality, tested rather than eyeballed.
#   H  Immersion stability across sessions and conditions.
#   I  The collinearity figure quoted in the paper, computed from the real data.
# =============================================================================


suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ARTool); library(emmeans)
  library(lme4); library(lmerTest); library(purrr)
})
set.seed(42)
emm_options(lmerTest.limit = 6000, pbkrtest.limit = 6000)

OUT <- "results"
LOG <- file.path(OUT, "addendum_log.txt")
cat("", file = LOG)
say <- function(...) { t <- paste0(...); cat(t, "\n"); cat(t, "\n", file = LOG, append = TRUE) }
hdr <- function(x) say("\n\n############ ", x, " ############")
capt <- function(e) { o <- capture.output(print(e)); say(paste(o, collapse = "\n")); invisible(o) }

# ---- rebuild the prepared data by running the main script up to the analyses --
main <- readLines(file.path("analysis", "01_primary_analysis.R"))
stop_at <- grep("^# 1  ATTENTION CHECKS", main)[1]
prep_env <- new.env()
prep_env$PREP_ONLY <- TRUE
suppressWarnings(suppressMessages(
  eval(parse(text = paste(main[1:(stop_at - 3)], collapse = "\n")), envir = prep_env)))
for (n in c("d", "filtered_df", "only_baseline", "reduction_only", "main_df",
            "dropouts_df", "sess_counts", "attention"))
  assign(n, get(n, envir = prep_env))

# DVS is defined further down in the main script, after the prep block we ran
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

# the schedule, as in section 5b of the main script
SCHEDULE <- tribble(
  ~VisStrategie,              ~`1`, ~`2`, ~`3`, ~`4`, ~`5`,
  "No reduction",                5,    5,    5,    5,    5,
  "Gradual without recovery",    5,    4,    3,    2,    1,
  "Gradual with recovery",       5,    4,    5,    4,    3,
  "Fast without recovery",       5,    3,    1,    1,    1,
  "Fast with recovery",          5,    3,    5,    3,    1
) |> pivot_longer(-VisStrategie, names_to = "Day", values_to = "InfoLevel") |>
  mutate(Day = as.numeric(Day),
         VisStrategie = factor(VisStrategie, levels = levels(d$VisStrategie)))
lv <- levels(d$VisStrategie)
d <- d |> left_join(SCHEDULE, by = c("VisStrategie", "Day")) |>
  mutate(VisStrategie = factor(VisStrategie, levels = lv))
reduction_only <- d |> filter(Rate != "None") |> droplevels()

say("participants: ", n_distinct(d$PROLIFICID), "   observations: ", nrow(d))

# =============================================================================
# A  HOLM CORRECTION ACROSS SESSIONS FOR THE SIMPLE EFFECTS
# =============================================================================
hdr("A  RATE/RECOVERY SIMPLE EFFECTS, HOLM-CORRECTED ACROSS SESSIONS")

simple_effects <- function(dv, fac) {
  f <- as.formula(paste0("`", dv, "` ~ Rate * Recovery * DayThisTime + (1|PROLIFICID)"))
  m <- art(f, data = droplevels(reduction_only))
  em <- emmeans(artlm(m, paste0(fac, ":DayThisTime")),
                as.formula(paste0("pairwise ~ ", fac, " | DayThisTime")))
  con <- as.data.frame(em$contrasts)
  # one contrast per session stratum -> emmeans' own adjustment does nothing.
  # Correct across the five sessions, which is the actual family.
  con$p_holm_across_sessions <- p.adjust(con$p.value, "holm")
  con$DV <- dv
  con[, c("DV", "contrast", "DayThisTime", "estimate", "SE", "df",
          "t.ratio", "p.value", "p_holm_across_sessions")]
}

A <- bind_rows(
  simple_effects("AOASatisfying", "Recovery"),
  simple_effects("Valence",       "Recovery"),
  simple_effects("AOAUsefulness", "Rate")
)
capt(as.data.frame(A |> mutate(across(where(is.numeric), ~signif(.x, 4)))))
write.csv(A, file.path(OUT, "tables", "simple_effects_holm.csv"), row.names = FALSE)
say("\nsurviving Holm across the five sessions:")
capt(as.data.frame(A |> filter(p_holm_across_sessions < .05) |>
                     mutate(across(where(is.numeric), ~signif(.x, 4)))))

# =============================================================================
# B  HYBRID (MUNDLAK) SPECIFICATION FOR RQ4
# =============================================================================
hdr("B  RQ4 REFIT: WITHIN- VS BETWEEN-PERSON DISPLAY STATE, RANDOM SLOPES")

dm <- d |> group_by(PROLIFICID) |>
  mutate(Info_between = mean(InfoLevel),          # participant's average state
         Info_within   = InfoLevel - mean(InfoLevel)) |>   # deviation on the day
  ungroup()

say("Info_within has non-zero variance only where the schedule varies:")
capt(dm |> group_by(VisStrategie) |>
       summarise(sd_within = sd(Info_within), mean_between = mean(Info_between),
                 .groups = "drop"))
say("\nparticipants contributing WITHIN-person display-state variance: ",
    dm |> group_by(PROLIFICID) |> summarise(v = sd(Info_within), .groups = "drop") |>
      filter(v > 0) |> nrow(), " of ", n_distinct(dm$PROLIFICID))

hybrid <- lapply(DVS$var, function(v) {
  f <- as.formula(paste0("`", v, "` ~ DayC + Info_within + Info_between + (1 + DayC|PROLIFICID)"))
  m <- suppressMessages(suppressWarnings(
    lmer(f, data = dm, control = lmerControl(optimizer = "bobyqa",
                                             optCtrl = list(maxfun = 2e5)))))
  s <- summary(m)$coefficients
  data.frame(DV = DVS$label[DVS$var == v],
             b_within  = s["Info_within",  "Estimate"], p_within  = s["Info_within",  "Pr(>|t|)"],
             b_between = s["Info_between", "Estimate"], p_between = s["Info_between", "Pr(>|t|)"],
             b_time    = s["DayC",         "Estimate"], p_time    = s["DayC",         "Pr(>|t|)"],
             singular  = isSingular(m))
}) |> bind_rows()
for (c_ in c("p_within", "p_between", "p_time"))
  hybrid[[paste0(c_, "_BH")]] <- p.adjust(hybrid[[c_]], "BH")
capt(as.data.frame(hybrid |> mutate(across(where(is.numeric), ~signif(.x, 3)))))
write.csv(hybrid, file.path(OUT, "tables", "rq4_hybrid_mundlak.csv"), row.names = FALSE)

say("\n-- how the original (raw InfoLevel, random intercept only) compares --")
orig <- read.csv(file.path(OUT, "tables", "info_state_vs_exposure.csv"))
cmp <- hybrid |> select(DV, b_within, p_within_BH, b_between, p_between_BH,
                        b_time_hybrid = b_time, p_time_hybrid = p_time_BH) |>
  left_join(orig |> select(DV, b_info_orig = b_info, p_info_orig = p_info_BH,
                           b_time_orig = b_time, p_time_orig = p_time_BH), by = "DV")
capt(as.data.frame(cmp |> mutate(across(where(is.numeric), ~signif(.x, 3)))))
write.csv(cmp, file.path(OUT, "tables", "rq4_hybrid_vs_original.csv"), row.names = FALSE)

# =============================================================================
# C  A FORMAL TEST OF THE DISSOCIATION
# =============================================================================
hdr("C  FORMAL TEST: DO THE SLOPES DIFFER ACROSS DEPENDENT VARIABLES?")

zl <- dm |> select(PROLIFICID, DayC, Info_within, Info_between, all_of(DVS$var)) |>
  pivot_longer(all_of(DVS$var), names_to = "var", values_to = "y") |>
  group_by(var) |> mutate(z = as.numeric(scale(y))) |> ungroup() |>
  left_join(DVS[, c("var", "label")], by = "var") |>
  mutate(DV = factor(label))

say("stacked observations: ", nrow(zl), " (", n_distinct(zl$DV), " DVs x ", nrow(dm), ")")

m_full <- suppressMessages(suppressWarnings(lmer(
  z ~ (DayC + Info_within + Info_between) * DV + (1|PROLIFICID) + (1|PROLIFICID:DV),
  data = zl, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5)))))
say("\nomnibus: does each predictor's slope depend on which DV it predicts?")
capt(anova(m_full))

say("\n-- per-DV within-person display-state slopes from the joint model --")
tw <- as.data.frame(emtrends(m_full, ~ DV, var = "Info_within"))
capt(tw |> mutate(across(where(is.numeric), ~round(.x, 3))))
say("\n-- per-DV exposure slopes from the joint model --")
tt <- as.data.frame(emtrends(m_full, ~ DV, var = "DayC"))
capt(tt |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(tw, file.path(OUT, "tables", "joint_slopes_infowithin.csv"), row.names = FALSE)
write.csv(tt, file.path(OUT, "tables", "joint_slopes_dayc.csv"), row.names = FALSE)

# the decisive contrast: is the DIFFERENCE between the two predictors' slopes
# itself different between the two proposed DV groups?
DISPLAY_SET  <- c("Trust", "Predictability", "Usefulness")
EXPOSURE_SET <- c("Cognitive load", "Usability", "Perceived safety")
say("\n-- the crossover contrast --")
say("   display-clock set : ", paste(DISPLAY_SET, collapse = ", "))
say("   exposure-clock set: ", paste(EXPOSURE_SET, collapse = ", "))
say("   NOTE: these groupings were read off the earlier per-DV models, so this")
say("   contrast is confirmatory of a pattern found in the same data, not of an")
say("   independent hypothesis. It is reported as such.")

zl2 <- zl |> filter(as.character(DV) %in% c(DISPLAY_SET, EXPOSURE_SET)) |>
  mutate(Class = factor(ifelse(as.character(DV) %in% DISPLAY_SET,
                               "display-clock", "exposure-clock"),
                        levels = c("display-clock", "exposure-clock")),
         DV = droplevels(DV))
m_cross <- suppressMessages(suppressWarnings(lmer(
  z ~ (DayC + Info_within + Info_between) * Class + (1|PROLIFICID) + (1|PROLIFICID:DV),
  data = zl2, control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5)))))
capt(anova(m_cross))
say("\nslopes by class:")
capt(as.data.frame(emtrends(m_cross, ~ Class, var = "Info_within")) |>
       mutate(across(where(is.numeric), ~round(.x, 3))))
capt(as.data.frame(emtrends(m_cross, ~ Class, var = "DayC")) |>
       mutate(across(where(is.numeric), ~round(.x, 3))))
say("\npairwise class contrasts:")
capt(pairs(emtrends(m_cross, ~ Class, var = "Info_within")))
capt(pairs(emtrends(m_cross, ~ Class, var = "DayC")))

# =============================================================================
# D  COMPLETE REPORTING
# =============================================================================
hdr("D  EFFECTS THAT WERE NOT ENUMERATED IN THE MANUSCRIPT")

rr <- read.csv(file.path(OUT, "tables", "rate_recovery_art.csv"))
say("ALL p < .05 in the rate x recovery family (", nrow(rr), " tests):")
capt(rr |> filter(p < .05) |> arrange(p) |> mutate(across(where(is.numeric), ~signif(.x, 3))))

om <- read.csv(file.path(OUT, "tables", "omnibus_art.csv"))
say("\nALL p < .05 in the main omnibus family (", nrow(om), " tests):")
capt(om |> filter(p < .05) |> arrange(p) |> mutate(across(where(is.numeric), ~signif(.x, 3))))
say("\nhonest omnibus test count: ", nrow(om), " (main) + ", nrow(rr),
    " (rate x recovery) = ", nrow(om) + nrow(rr))

# the post-hoc for the schedule main effect on usefulness, never reported
say("\n-- post-hoc for the withdrawal-schedule main effect on Usefulness --")
mu <- art(AOAUsefulness ~ VisModal * VisStrategie * DayThisTime + (1|PROLIFICID), data = d)
capt(as.data.frame(art.con(mu, "VisStrategie", adjust = "holm")))

# =============================================================================
# E  ATTENTION CHECKS AND THE PLAYBACK CHECK
# =============================================================================
hdr("E  ATTENTION CHECKS AND PLAYBACK CHECK")

att <- bind_rows(attention) |>
  pivot_longer(starts_with("AC00"), names_to = "item", values_to = "resp") |>
  filter(!is.na(resp))
correct <- c("AC001[AC01]" = "1", "AC002[AC01X]" = "3", "AC003[AC01X]" = "5",
             "AC004[AC01X]" = "1", "AC005[AC01X]" = "5")
att <- att |> mutate(pass = resp == correct[item])
say("attention-check items answered: ", nrow(att))
capt(att |> group_by(item) |> summarise(n = n(), passed = sum(pass),
       pass_rate = round(100 * mean(pass), 1), .groups = "drop"))
say("\noverall item-level pass rate: ", round(100 * mean(att$pass), 1), "%")
per_p <- att |> group_by(PROLIFICID) |> summarise(items = n(), failed = sum(!pass), .groups = "drop")
say("participants with at least one failed item: ", sum(per_p$failed > 0), " of ", nrow(per_p))
capt(table(`failed items` = per_p$failed))
write.csv(att |> count(item, resp, pass), file.path(OUT, "tables", "attention_checks.csv"),
          row.names = FALSE)

say("\n-- playback check: what values does VideoKorrekt actually take? --")
capt(table(main_df$VideoKorrekt, useNA = "ifany"))
say("Sessions are retained on non-missingness of this field. Every non-missing")
say("value is 'Y', so no retained session carries a failing value -- but no")
say("session was excluded BY the check either. Both facts belong in the paper.")

# =============================================================================
# F  DIFFERENTIAL ATTRITION BY CONDITION
# =============================================================================
hdr("F  DIFFERENTIAL ATTRITION BY CONDITION")

enrol <- main_df |> filter(!is.na(VisStrategie), !is.na(VisModal)) |>
  group_by(PROLIFICID, VisModal, VisStrategie) |>
  summarise(sessions = n(), .groups = "drop") |>
  mutate(completed = sessions >= 5)
tab_f <- enrol |> group_by(VisModal, VisStrategie) |>
  summarise(enrolled = n(), completed = sum(completed), .groups = "drop") |>
  mutate(rate = round(100 * completed / enrolled, 1))
capt(as.data.frame(tab_f))
write.csv(tab_f, file.path(OUT, "tables", "attrition_by_condition.csv"), row.names = FALSE)

say("\ncompletion by withdrawal schedule:")
by_s <- enrol |> group_by(VisStrategie) |>
  summarise(enrolled = n(), completed = sum(completed), .groups = "drop") |>
  mutate(rate = round(100 * completed / enrolled, 1))
capt(as.data.frame(by_s))
capt(chisq.test(table(enrol$VisStrategie, enrol$completed)))
say("\ncompletion by modality:")
capt(as.data.frame(enrol |> group_by(VisModal) |>
  summarise(enrolled = n(), completed = sum(completed), .groups = "drop") |>
  mutate(rate = round(100 * completed / enrolled, 1))))
capt(chisq.test(table(enrol$VisModal, enrol$completed)))

# =============================================================================
# G  ELEMENT RANKINGS BY MODALITY, TESTED
# =============================================================================
hdr("G  ELEMENT RANKINGS BY MODALITY")

rk <- bind_rows(
  filtered_df |> filter(!is.na(`rankVisualizationsY[1]`)) |>
    select(PROLIFICID, VisModal, num_range("rankVisualizationsY[", 1:6, "]")) |>
    pivot_longer(-c(PROLIFICID, VisModal), names_to = "pos", values_to = "element"),
  filtered_df |> filter(!is.na(`rankVisualizationsX[1]`)) |>
    select(PROLIFICID, VisModal, num_range("rankVisualizationsX[", 1:6, "]")) |>
    pivot_longer(-c(PROLIFICID, VisModal), names_to = "pos", values_to = "element")) |>
  mutate(rank = as.numeric(gsub("\\D", "", sub(".*\\[", "", pos))))

say("rank by element and modality:")
capt(as.data.frame(rk |> group_by(element, VisModal) |>
  summarise(M = round(mean(rank), 2), .groups = "drop") |>
  pivot_wider(names_from = VisModal, values_from = M)))

say("\nMann-Whitney per element, AR vs LED, Holm-corrected:")
rk_test <- rk |> group_by(element) |>
  summarise(p = suppressWarnings(wilcox.test(rank ~ VisModal)$p.value),
            M_AR = mean(rank[VisModal == "AR"]), M_LED = mean(rank[VisModal == "LED"]),
            .groups = "drop") |>
  mutate(p_holm = p.adjust(p, "holm"))
capt(as.data.frame(rk_test |> mutate(across(where(is.numeric), ~round(.x, 4)))))
write.csv(rk_test, file.path(OUT, "tables", "rankings_modality_test.csv"), row.names = FALSE)

say("\nSpearman correlation between the two modalities' mean rank orders:")
w <- rk |> group_by(element, VisModal) |> summarise(M = mean(rank), .groups = "drop") |>
  pivot_wider(names_from = VisModal, values_from = M)
capt(cor.test(w$AR, w$LED, method = "spearman"))

say("\nagreement between the two elicitation methods (retention rating vs rank):")
pref <- read.csv(file.path(OUT, "tables", "element_preferences.csv"))
key <- c("Hazard location" = "LocHa", "Ego trajectory" = "EgoTr",
         "Pedestrian recognition" = "PedRe", "Moving objects" = "MovOb",
         "Pedestrian intention" = "PedIn", "Other vehicles' trajectories" = "TrajO")
rk_all <- rk |> group_by(element) |> summarise(mean_rank = mean(rank), .groups = "drop")
j <- pref |> mutate(element = key[Element]) |> left_join(rk_all, by = "element")
capt(cor.test(j$M, j$mean_rank, method = "spearman"))

# =============================================================================
# H  IMMERSION STABILITY
# =============================================================================
hdr("H  IMMERSION (TUI) STABILITY")

capt(d |> group_by(Day) |> summarise(M = round(mean(tui_score), 2),
                                     SD = round(sd(tui_score), 2), .groups = "drop"))
mi <- art(tui_score ~ VisModal * VisStrategie * DayThisTime + (1|PROLIFICID), data = d)
capt(anova(mi))
say("\nimmersion by modality:")
capt(d |> group_by(VisModal) |> summarise(M = round(mean(tui_score), 2),
                                          SD = round(sd(tui_score), 2), .groups = "drop"))

# =============================================================================
# I  COLLINEARITY, FROM THE REAL DATA
# =============================================================================
hdr("I  COLLINEARITY OF DISPLAY STATE AND SESSION")

r <- cor(d$InfoLevel, d$DayC)
say("r(InfoLevel, session) over the realised data = ", round(r, 3))
say("VIF for the two-predictor model             = ", round(1 / (1 - r^2), 3))
say("r(Info_within, session)                     = ", round(cor(dm$Info_within, dm$DayC), 3))
say("r(Info_between, session)                    = ", round(cor(dm$Info_between, dm$DayC), 3))
capt(d |> group_by(Day) |> summarise(distinct_states = n_distinct(InfoLevel),
                                     min = min(InfoLevel), max = max(InfoLevel), .groups = "drop"))

say("\n\nDONE. Log: ", LOG)
