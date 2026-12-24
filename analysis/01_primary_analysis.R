# =============================================================================
#  01_primary_analysis.R
#  Primary confirmatory and descriptive analyses from de-identified raw exports
#
#  Run from repository root:
#    Rscript analysis/01_primary_analysis.R
# =============================================================================


suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(ARTool); library(emmeans); library(lme4); library(lmerTest)
  library(psych); library(BayesFactor); library(FSA); library(see)
})

set.seed(42)
emm_options(lmerTest.limit = 5000, pbkrtest.limit = 5000)

OUT <- "results"
dir.create(OUT, showWarnings = FALSE)
dir.create(file.path(OUT, "tables"), showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)

LOG <- file.path(OUT, "analysis_log.txt")
cat("", file = LOG)
say <- function(...) { txt <- paste0(...); cat(txt, "\n"); cat(txt, "\n", file = LOG, append = TRUE) }
hdr <- function(x) say("\n\n############ ", x, " ############")
capt <- function(expr) {
  o <- capture.output(print(expr)); say(paste(o, collapse = "\n")); invisible(o)
}

# result macros for the manuscript ------------------------------------------
MACROS <- new.env(parent = emptyenv())
mac <- function(name, value) assign(name, value, envir = MACROS)
fmtp <- function(p) if (is.na(p)) "NA" else if (p < .001) "$<$.001" else sub("^0", "", sprintf("%.3f", p))
fmt  <- function(x, d = 2) sprintf(paste0("%.", d, "f"), x)

# Contrast of a two-level factor within each session; term is "<factor>:DayThisTime".
# These are comparisons between cells, so they need ART-C via art.con(). The ranks
# behind artlm() have both main effects removed (ARTool, vignette "art-contrasts").
session_contrasts <- function(m, term) {
  as.data.frame(art.con(m, term, method = "revpairwise", adjust = "none")) |>
    separate_wider_regex(contrast, c(a = ".*", ",", DayThisTime = ".*", " - ",
                                     b = ".*", ",", day_b = ".*")) |>
    filter(DayThisTime == day_b) |>
    mutate(contrast = paste(a, "-", b), .before = 1) |>
    select(-a, -b, -day_b) |> as.data.frame()
}

# =============================================================================
# 0  DATA PREPARATION
# =============================================================================
hdr("0  DATA PREPARATION")

csv_files <- sort(list.files(file.path("data", "raw"), pattern = "\\.csv$", full.names = TRUE))
say("CSV files read: ", length(csv_files))

new_columns <- c("InfoVisY", "InfoVisZ", "InfoVisX",
                 paste0("rankVisualizationsY[", 1:6, "]"),
                 paste0("rankVisualizationsX[", 1:6, "]"),
                 "VisItemsXY[VisTrajectoryEgo]", "VisItemsXY[VisTrajectoryOthers]",
                 "VisItemsXY[VisMovingObjects]", "VisItemsXY[VisPedRec]",
                 "VisItemsXY[VisPedIntent]", "VisItemsXY[VisLocHazard]")

list_of_dfs <- NULL
attention <- NULL
for (file in csv_files) {
  df <- suppressMessages(read_delim(file, delim = ";", show_col_types = FALSE))
  ac <- df |> select(PROLIFICID, DayThisTime, starts_with("AC00"))
  attention[[file]] <- ac |> mutate(across(everything(), as.character))
  df <- df |> select(-starts_with("AC00")) |>
    select(-starts_with("submitdate")) |> select(-starts_with("startdate")) |>
    select(-starts_with("datestamp"))
  for (col in new_columns) if (!col %in% names(df)) df[[col]] <- NA
  list_of_dfs[[file]] <- df
}

main_df <- do.call(rbind, list_of_dfs)
main_df <- main_df |> select(-c(1:4))

# --- documented single-case logging corrections ------------------------------
main_df <- main_df |>
  mutate(VisStrategie = if_else(PROLIFICID == "P36" & DayThisTime == 1,
                                "B4_Schnell_OHNE recovery angezeigter Information", VisStrategie))
drop_dupe <- function(d, pid, day) {
  d |> group_by(PROLIFICID, DayThisTime) |> mutate(row_num = row_number()) |>
    filter(!(PROLIFICID == pid & DayThisTime == day & row_num == 2)) |>
    ungroup() |> select(-row_num)
}
main_df <- drop_dupe(main_df, "P12", 2)
main_df <- drop_dupe(main_df, "P25", 2)
main_df <- drop_dupe(main_df, "P41", 1)
main_df <- main_df |> group_by(PROLIFICID) |>
  mutate(DayThisTime = case_when(
    PROLIFICID == "P49" & row_number() %in% 1:2 ~ DayThisTime - 1,
    TRUE ~ DayThisTime)) |> ungroup()

replace_values_df <- function(df, from_vec, to_vec) {
  for (k in seq_along(from_vec)) {
    df[] <- lapply(df, function(col) {
      if (is.character(col)) col[col == from_vec[k]] <- to_vec[k]
      col
    })
  }
  df
}
main_df <- replace_values_df(main_df, c("neg3", "neg2", "neg1"), c("-3", "-2", "-1"))
main_df <- replace_values_df(main_df, c("3neg", "2neg", "1neg"), c("-3", "-2", "-1"))

main_df$VisModal[main_df$VisModal == "A1_LED"] <- "LED"
main_df$VisModal[main_df$VisModal == "A2_AR"]  <- "AR"
main_df$VisStrategie[main_df$VisStrategie == "B1_keine Reduktion"] <- "No reduction"
main_df$VisStrategie[main_df$VisStrategie == "B2_Ausfaden_OHNE recovery angezeigter Information"] <- "Gradual without recovery"
main_df$VisStrategie[main_df$VisStrategie == "B3_Ausfaden_MIT recovery angezeigter Information"]  <- "Gradual with recovery"
main_df$VisStrategie[main_df$VisStrategie == "B4_Schnell_OHNE recovery angezeigter Information"]  <- "Fast without recovery"
main_df$VisStrategie[main_df$VisStrategie == "B5_Schnell_MIT recovery angezeigter Information"]   <- "Fast with recovery"
main_df$PROLIFICID[main_df$PROLIFICID == "P07_typo"] <- "P07"

main_df$VisModal     <- factor(main_df$VisModal)
main_df$VisStrategie <- factor(main_df$VisStrategie,
  levels = c("No reduction", "Gradual with recovery", "Gradual without recovery",
             "Fast with recovery", "Fast without recovery", NA), exclude = NULL)
main_df$VisStrategie <- droplevels(main_df$VisStrategie)
main_df$DayThisTime  <- factor(main_df$DayThisTime)
main_df$PROLIFICID   <- factor(main_df$PROLIFICID)
main_df <- main_df |> mutate(ConditionID = factor(paste(VisModal, VisStrategie, sep = "\n")))

# --- scale construction -------------------------------------------------------
ps_items <- paste0("perceivedSafety[SQ00", 1:4, "]")
for (v in ps_items) main_df[[v]] <- as.numeric(main_df[[v]])
main_df$ps_score <- rowMeans(main_df[, ps_items])

main_df$`Trust[SQ004]` <- 6 - as.numeric(main_df$`Trust[SQ004]`)   # reverse coded
main_df$`Trust[SQ006]` <- 6 - as.numeric(main_df$`Trust[SQ006]`)   # reverse coded
pred_items  <- c("Trust[SQ003]", "Trust[SQ004]", "Trust[SQ005]", "Trust[SQ006]")
trust_items <- c("Trust[SQ001]", "Trust[SQ002]")
main_df$overallTiAUnderstanding <- rowMeans(main_df[, pred_items])
main_df$overallTiATrust         <- rowMeans(main_df[, trust_items])

sart_demand <- paste0("SituAware[SART0", 1:3, "]")
sart_supply <- paste0("SituAware[SART0", 4:7, "]")
sart_under  <- paste0("SituAware[SART0", 8:9, "]")
main_df$Demand        <- rowSums(main_df[, sart_demand])
main_df$Supply        <- rowSums(main_df[, sart_supply])
main_df$Understanding <- rowSums(main_df[, sart_under])
main_df$SA            <- main_df$Understanding - (main_df$Demand - main_df$Supply)

vdl_use <- paste0("vanDerAccept[", c("useful", "bad", "effe", "assis", "rais"), "]")
vdl_sat <- paste0("vanDerAccept[", c("pleas", "nice", "irri", "undes"), "]")
for (v in c(vdl_use, vdl_sat)) main_df[[v]] <- as.numeric(main_df[[v]])
main_df$AOAUsefulness <- (main_df$`vanDerAccept[useful]` - main_df$`vanDerAccept[bad]` +
                          main_df$`vanDerAccept[effe]` + main_df$`vanDerAccept[assis]` +
                          main_df$`vanDerAccept[rais]`) / 5
main_df$AOASatisfying <- (main_df$`vanDerAccept[pleas]` + main_df$`vanDerAccept[nice]` -
                          main_df$`vanDerAccept[irri]` - main_df$`vanDerAccept[undes]`) / 4

tui_items <- paste0("TUI[SQ00", 1:4, "]")
main_df$tui_score <- rowSums(main_df[, tui_items])

# short German SUS (6 items, odd = positively, even = negatively worded);
# collected after every session.
sus_items <- paste0("SUSGerman[SQ00", 1:6, "]")
for (v in sus_items) main_df[[v]] <- as.numeric(main_df[[v]])
main_df$sus_score <- (rowSums(main_df[, sus_items[c(1, 3, 5)]] - 1) +
                      rowSums(5 - main_df[, sus_items[c(2, 4, 6)]])) * 100 / 24

names(main_df)[names(main_df) == "TLX[TLXme]"] <- "TLX"
names(main_df)[names(main_df) == "SAM0[SQ001]"] <- "Valence"
names(main_df)[names(main_df) == "SAM1[SQ001]"] <- "Arousal"
names(main_df)[names(main_df) == "SAM2[SQ001]"] <- "Dominance"

# --- completers / dropouts ----------------------------------------------------
sess_counts <- main_df |> group_by(PROLIFICID) |> summarise(n = n(), .groups = "drop")
completers  <- sess_counts$PROLIFICID[sess_counts$n >= 5]
dropouts_df <- main_df |> filter(!PROLIFICID %in% completers)

filtered_df <- main_df |> filter(PROLIFICID %in% completers) |>
  filter(!is.na(DayThisTime), !is.na(VideoKorrekt))

filtered_df <- filtered_df |>
  mutate(
    Phase = factor(case_when(DayThisTime %in% c(1, 2) ~ "Pre",
                             DayThisTime == 3         ~ "Event",
                             TRUE                     ~ "Post"),
                   levels = c("Pre", "Event", "Post")),
    Day   = as.numeric(as.character(DayThisTime)),
    DayC  = as.numeric(as.character(DayThisTime)) - 1,   # 0-centred at first session
    Rate  = factor(case_when(grepl("^Gradual", VisStrategie) ~ "Gradual",
                             grepl("^Fast", VisStrategie)    ~ "Fast",
                             TRUE                            ~ "None"),
                   levels = c("None", "Gradual", "Fast")),
    Recovery = factor(case_when(grepl("with recovery", VisStrategie)    ~ "Recovery",
                                grepl("without recovery", VisStrategie) ~ "No recovery",
                                TRUE                                    ~ "Always on"),
                      levels = c("Always on", "Recovery", "No recovery")))

main_df_no_baseline <- filtered_df |> filter(VisModal != "A3_Baseline") |> droplevels()
only_baseline       <- filtered_df |> filter(VisModal == "A3_Baseline") |> droplevels()
reduction_only      <- main_df_no_baseline |> filter(Rate != "None") |> droplevels()

d  <- main_df_no_baseline
N_TOTAL   <- length(unique(filtered_df$PROLIFICID))
N_FACT    <- length(unique(d$PROLIFICID))
N_BASE    <- length(unique(only_baseline$PROLIFICID))
N_STARTED <- nrow(sess_counts)

say("participants started      : ", N_STARTED)
say("completed all 5 sessions  : ", N_TOTAL, "  (", fmt(100 * N_TOTAL / N_STARTED, 1), "%)")
say("  in the 2x5 factorial    : ", N_FACT, "  (", nrow(d), " observations)")
say("  in the baseline group   : ", N_BASE, "  (", nrow(only_baseline), " observations)")
say("sessions completed by dropouts:"); capt(table(sess_counts$n[sess_counts$n < 5]))
capt(d |> group_by(VisModal, VisStrategie) |>
       summarise(participants = n_distinct(PROLIFICID), obs = n(), .groups = "drop"))

mac("Nstarted", N_STARTED); mac("Ncompleters", N_TOTAL); mac("Nfactorial", N_FACT)
mac("Nbaseline", N_BASE);   mac("Nobs", nrow(d))
mac("Retention", fmt(100 * N_TOTAL / N_STARTED, 1))

# =============================================================================
# 1  ATTENTION CHECKS AND DROPOUT BIAS
# =============================================================================
hdr("1  ATTENTION CHECKS AND DROPOUT BIAS")

att <- bind_rows(attention)
att_long <- att |> pivot_longer(starts_with("AC00"), names_to = "item", values_to = "resp") |>
  filter(!is.na(resp))
say("attention-check items answered: ", nrow(att_long),
    " by ", n_distinct(att_long$PROLIFICID), " participants")
capt(att_long |> count(item, resp) |> arrange(item, desc(n)) |> head(20))

DVS <- tribble(
  ~var,                      ~label,                 ~construct,                        ~instrument,
  "overallTiATrust",         "Trust",                "Trust in automation",             "TiA (trust subscale)",
  "overallTiAUnderstanding", "Predictability",       "Mental model / transparency",     "TiA (understanding subscale)",
  "TLX",                     "Cognitive load",       "Information processing cost",     "NASA-TLX mental demand",
  "SA",                      "Situation awareness",  "Awareness of the traffic scene",  "SART",
  "ps_score",                "Perceived safety",     "Felt safety",                     "4 semantic differentials",
  "AOAUsefulness",           "Usefulness",           "Acceptance (instrumental)",       "van der Laan usefulness",
  "AOASatisfying",           "Satisfaction",         "Acceptance (affective)",          "van der Laan satisfying",
  "Valence",                 "Valence",              "Affective response",              "SAM valence",
  "Arousal",                 "Arousal",              "Affective response",              "SAM arousal",
  "Dominance",               "Dominance",            "Perceived control",               "SAM dominance",
  "sus_score",               "Usability",            "Perceived usability",             "6-item short SUS (German)"
)

# dropout bias: first-session scores of completers vs. participants who left
first_comp <- d |> filter(Day == 1)
first_drop <- dropouts_df |> filter(DayThisTime == 1, VisModal != "A3_Baseline")
say("dropouts with a usable first session: ", nrow(first_drop))
drop_tab <- lapply(DVS$var, function(v) {
  a <- first_comp[[v]]; b <- first_drop[[v]]
  a <- a[!is.na(a)];    b <- b[!is.na(b)]
  if (length(b) < 5) return(NULL)
  w <- suppressWarnings(wilcox.test(a, b))
  data.frame(DV = DVS$label[DVS$var == v], M_completers = mean(a), M_dropouts = mean(b),
             W = unname(w$statistic), p = w$p.value)
}) |> bind_rows()
drop_tab$p_holm <- p.adjust(drop_tab$p, "holm")
capt(drop_tab)
write.csv(drop_tab, file.path(OUT, "tables", "dropout_bias.csv"), row.names = FALSE)
mac("DropoutNsig", sum(drop_tab$p_holm < .05))
mac("Ndropfirst", nrow(first_drop))

# =============================================================================
# 2  SCALE RELIABILITIES
# =============================================================================
hdr("2  SCALE RELIABILITIES")

# `reverse` names the negatively keyed items; they are flipped before the
# reliability estimate, exactly as they are flipped in the scale score itself.
rel_of <- function(items, name, reverse = character(0), mid = NULL) {
  x <- as.data.frame(lapply(filtered_df[, items], as.numeric))
  names(x) <- items
  for (r in reverse) x[[r]] <- if (is.null(mid)) -x[[r]] else mid - x[[r]]
  if (ncol(x) == 2) {
    r  <- cor(x[[1]], x[[2]], use = "complete.obs")
    sb <- 2 * r / (1 + r)                       # Spearman-Brown for 2 items
    return(data.frame(Scale = name, k = 2, alpha = NA, spearman_brown = sb))
  }
  a <- suppressWarnings(psych::alpha(x, warnings = FALSE, check.keys = FALSE))
  data.frame(Scale = name, k = ncol(x), alpha = a$total$raw_alpha, spearman_brown = NA)
}
rel <- bind_rows(
  rel_of(trust_items, "Trust (TiA)"),
  # SQ004 and SQ006 were already reverse-scored when the scale was built
  rel_of(pred_items,  "Predictability (TiA)"),
  rel_of(ps_items,    "Perceived safety"),
  rel_of(vdl_use,     "Usefulness (van der Laan)",   reverse = "vanDerAccept[bad]"),
  rel_of(vdl_sat,     "Satisfaction (van der Laan)",
         reverse = c("vanDerAccept[irri]", "vanDerAccept[undes]")),
  rel_of(tui_items,   "Immersion (TUI)"),
  rel_of(sus_items,   "Usability (short SUS)",
         reverse = sus_items[c(2, 4, 6)], mid = 6),
  rel_of(c(sart_demand, sart_supply, sart_under), "SART (all items)")
)
capt(rel)
write.csv(rel, file.path(OUT, "tables", "reliabilities.csv"), row.names = FALSE)

# =============================================================================
# 3  OMNIBUS ART FOR EVERY DEPENDENT VARIABLE
# =============================================================================
hdr("3  OMNIBUS ART -- ALL DEPENDENT VARIABLES")

TERMS <- c("VisModal", "VisStrategie", "DayThisTime",
           "VisModal:VisStrategie", "VisModal:DayThisTime",
           "VisStrategie:DayThisTime", "VisModal:VisStrategie:DayThisTime")

art_models <- list()
omni <- list()
for (i in seq_len(nrow(DVS))) {
  v <- DVS$var[i]
  f <- as.formula(paste0("`", v, "` ~ VisModal * VisStrategie * DayThisTime + (1|PROLIFICID)"))
  m <- art(f, data = d)
  art_models[[v]] <- m
  a <- as.data.frame(anova(m))
  a$DV <- DVS$label[i]
  # partial eta^2 from F and its degrees of freedom
  a$peta2 <- (a$F * a$Df) / (a$F * a$Df + a$Df.res)
  omni[[v]] <- a[, c("DV", "Term", "Df", "Df.res", "F", "Pr(>F)", "peta2")]
}
omni <- bind_rows(omni)
names(omni) <- c("DV", "Term", "df1", "df2", "F", "p", "peta2")

# multiplicity control WITHIN each effect term ACROSS the family of DVs
omni <- omni |> group_by(Term) |> mutate(p_BH = p.adjust(p, "BH")) |> ungroup()
capt(as.data.frame(omni |> arrange(Term, p) |> mutate(across(c(F, peta2), ~round(.x, 3)),
                                                      across(c(p, p_BH), ~signif(.x, 3)))))
write.csv(omni, file.path(OUT, "tables", "omnibus_art.csv"), row.names = FALSE)

say("\n-- effects surviving BH correction within their term family --")
capt(as.data.frame(omni |> filter(p_BH < .05) |> arrange(Term, p)))
say("\n-- uncorrected p < .05 --")
capt(as.data.frame(omni |> filter(p < .05) |> arrange(Term, p)))

mac("NsigRaw", sum(omni$p < .05))
mac("NsigBH",  sum(omni$p_BH < .05))
mac("NtestsOmnibus", nrow(omni))

# --- sensitivity: Type I repeated-measures ART (the CHI 2026 specification) ---
# The cell sizes range from 6 to 12 participants, so the design is unbalanced and
# Type I sums of squares are order-dependent. The models above therefore use
# Type III Wald F tests with Kenward-Roger degrees of freedom. This block
# documents how much the conclusions move if the earlier specification is used.
hdr("3b  SENSITIVITY: Type I repeated-measures ART (unbalanced-design check)")
omni_t1 <- list()
for (i in seq_len(nrow(DVS))) {
  v <- DVS$var[i]
  f <- as.formula(paste0("`", v, "` ~ VisModal * VisStrategie * DayThisTime + Error(PROLIFICID/(DayThisTime))"))
  a <- as.data.frame(anova(art(f, data = d)))
  a$DV <- DVS$label[i]
  omni_t1[[v]] <- a[, c("DV", "Term", "Df", "Df.res", "F value", "Pr(>F)")]
}
omni_t1 <- bind_rows(omni_t1); names(omni_t1) <- c("DV", "Term", "df1", "df2", "F_typeI", "p_typeI")
cmp <- omni |> select(DV, Term, F_typeIII = F, p_typeIII = p, p_BH) |>
  left_join(omni_t1, by = c("DV", "Term")) |>
  mutate(flips = (p_typeI < .05) != (p_typeIII < .05))
say("effects whose significance flips between the two specifications:")
capt(as.data.frame(cmp |> filter(flips) |>
       mutate(across(c(F_typeIII, F_typeI), ~round(.x, 2)),
              across(c(p_typeIII, p_typeI, p_BH), ~signif(.x, 3)))))
write.csv(cmp, file.path(OUT, "tables", "sensitivity_typeI_vs_typeIII.csv"), row.names = FALSE)
mac("NflipTypeI", sum(cmp$flips))

say("\ncell-size imbalance (participants per modality x strategy cell):")
cs <- d |> group_by(VisModal, VisStrategie) |> summarise(n = n_distinct(PROLIFICID), .groups = "drop")
say("min = ", min(cs$n), ", max = ", max(cs$n))
mac("CellMin", min(cs$n)); mac("CellMax", max(cs$n))

# --- LaTeX master results table ----------------------------------------------
term_pretty <- c(
  "VisModal" = "M", "VisStrategie" = "S", "DayThisTime" = "T",
  "VisModal:VisStrategie" = "M$\\times$S", "VisModal:DayThisTime" = "M$\\times$T",
  "VisStrategie:DayThisTime" = "S$\\times$T",
  "VisModal:VisStrategie:DayThisTime" = "M$\\times$S$\\times$T")

wide <- omni |>
  mutate(cell = sprintf("%s%s / %.2f",
           ifelse(p < .05, sprintf("\\textbf{%.2f}", F), sprintf("%.2f", F)),
           ifelse(p_BH < .05, "$^{\\dagger}$", ""), peta2),
         Term = term_pretty[Term]) |>
  select(DV, Term, cell) |>
  pivot_wider(names_from = Term, values_from = cell)

tex <- c(
  "\\begin{table*}[ht]",
  "\\centering\\small",
  "\\caption{Omnibus aligned rank transform results for all dependent variables. Cells report $F$ / $\\eta^2_p$; \\textbf{bold} marks $p<.05$ uncorrected and $\\dagger$ marks effects that additionally survive Benjamini--Hochberg correction across the eleven dependent variables within the same effect family. $M$ = display modality ($df=1,63$), $S$ = reduction and recovery strategy ($df=4,63$), $T$ = session ($df=4,252$); interactions with $T$ have $df=4$, $16$ and $16$ over $252$. A second family of the same size, decomposing $S$ into withdrawal rate and restoration, is reported in Section~6.4.}",
  "\\label{tab:omnibus}",
  paste0("\\begin{tabular}{l", strrep("r", ncol(wide) - 1), "}"),
  "\\toprule",
  paste0(paste(c("Dependent variable", names(wide)[-1]), collapse = " & "), " \\\\"),
  "\\midrule",
  apply(wide, 1, function(r) paste0(paste(r, collapse = " & "), " \\\\")),
  "\\bottomrule", "\\end{tabular}", "\\end{table*}")
writeLines(tex, file.path(OUT, "tables", "tab_omnibus.tex"))
say("\nwrote ", file.path(OUT, "tables", "tab_omnibus.tex"))

# =============================================================================
# 4  POST-HOC CONTRASTS FOR EVERY SIGNIFICANT EFFECT
# =============================================================================
hdr("4  POST-HOC CONTRASTS (repeated-measures aware, art.con)")

sig <- omni |> filter(p < .05)
posthoc <- list()
for (i in seq_len(nrow(sig))) {
  v <- DVS$var[DVS$label == sig$DV[i]]
  term <- sig$Term[i]
  if (grepl(":", term)) next                      # handled separately below
  say("\n--- ", sig$DV[i], " ~ ", term, " ---")
  con <- try(as.data.frame(art.con(art_models[[v]], term, adjust = "holm")), silent = TRUE)
  if (inherits(con, "try-error")) { say("  contrast failed"); next }
  con$DV <- sig$DV[i]; con$Term <- term
  capt(con[, c("contrast", "estimate", "SE", "df", "t.ratio", "p.value")])
  posthoc[[paste(v, term)]] <- con
}
posthoc <- bind_rows(posthoc)
if (nrow(posthoc)) write.csv(posthoc, file.path(OUT, "tables", "posthoc_main.csv"), row.names = FALSE)

# descriptive means per day for every DV (needed for the prose)
day_means <- d |> select(Day, all_of(DVS$var)) |>
  pivot_longer(-Day, names_to = "var", values_to = "y") |>
  group_by(var, Day) |> summarise(M = mean(y), SD = sd(y), .groups = "drop") |>
  left_join(DVS[, c("var", "label")], by = "var")
capt(as.data.frame(day_means |> mutate(across(c(M, SD), ~round(.x, 2)))))
write.csv(day_means, file.path(OUT, "tables", "means_by_day.csv"), row.names = FALSE)

strat_means <- d |> select(VisStrategie, all_of(DVS$var)) |>
  pivot_longer(-VisStrategie, names_to = "var", values_to = "y") |>
  group_by(var, VisStrategie) |> summarise(M = mean(y), SD = sd(y), .groups = "drop") |>
  left_join(DVS[, c("var", "label")], by = "var")
write.csv(strat_means, file.path(OUT, "tables", "means_by_strategy.csv"), row.names = FALSE)

# =============================================================================
# 5  DECOMPOSING THE STRATEGY FACTOR: RATE x RECOVERY
# =============================================================================
hdr("5  RATE x RECOVERY DECOMPOSITION (reduction conditions only)")

say("participants in the reduction subset: ", n_distinct(reduction_only$PROLIFICID),
    " (", nrow(reduction_only), " observations)")
capt(reduction_only |> group_by(Rate, Recovery) |>
       summarise(participants = n_distinct(PROLIFICID), .groups = "drop"))

rr <- list(); rr_models <- list()
red <- droplevels(reduction_only)
for (i in seq_len(nrow(DVS))) {
  v <- DVS$var[i]
  f <- as.formula(paste0("`", v, "` ~ Rate * Recovery * DayThisTime + (1|PROLIFICID)"))
  m <- try(art(f, data = red), silent = TRUE)
  if (inherits(m, "try-error")) { say("model failed for ", v); next }
  rr_models[[v]] <- m
  a <- as.data.frame(anova(m))
  a$DV <- DVS$label[i]
  a$peta2 <- (a$F * a$Df) / (a$F * a$Df + a$Df.res)
  rr[[v]] <- a[, c("DV", "Term", "Df", "Df.res", "F", "Pr(>F)", "peta2")]
}
rr <- bind_rows(rr); names(rr) <- c("DV", "Term", "df1", "df2", "F", "p", "peta2")
rr <- rr |> group_by(Term) |> mutate(p_BH = p.adjust(p, "BH")) |> ungroup()
capt(as.data.frame(rr |> filter(p < .05) |> arrange(Term, p)))
write.csv(rr, file.path(OUT, "tables", "rate_recovery_art.csv"), row.names = FALSE)

# --- contrasts for the surviving Rate/Recovery effects ------------------------
say("\n-- simple effects for the Rate/Recovery effects that survive BH --")
rr_post <- list()
for (i in which(rr$p_BH < .05)) {
  v <- DVS$var[DVS$label == rr$DV[i]]; term <- rr$Term[i]
  if (!grepl(":", term) || !grepl("DayThisTime", term)) next
  fac <- setdiff(strsplit(term, ":")[[1]], "DayThisTime")
  say("\n--- ", rr$DV[i], " : ", fac, " within each session ---")
  con <- try(session_contrasts(rr_models[[v]], term), silent = TRUE)
  if (inherits(con, "try-error")) { say("  contrast failed"); next }
  con$DV <- rr$DV[i]; con$Term <- term
  capt(con[, c("contrast", "DayThisTime", "estimate", "SE", "df", "t.ratio", "p.value")])
  rr_post[[paste(v, term)]] <- con
}
if (length(rr_post))
  write.csv(bind_rows(rr_post), file.path(OUT, "tables", "rate_recovery_posthoc.csv"), row.names = FALSE)

# descriptive trajectories behind those interactions
rr_means <- red |> select(Rate, Recovery, Day, all_of(DVS$var)) |>
  pivot_longer(all_of(DVS$var), names_to = "var", values_to = "y") |>
  group_by(var, Recovery, Day) |> summarise(M = mean(y), SD = sd(y), n = n(), .groups = "drop") |>
  left_join(DVS[, c("var", "label")], by = "var")
say("\n-- trajectories by recovery mechanism --")
capt(as.data.frame(rr_means |> filter(var %in% c("AOASatisfying", "Valence", "AOAUsefulness")) |>
                     mutate(across(c(M, SD), ~round(.x, 2)))))
write.csv(rr_means, file.path(OUT, "tables", "means_by_recovery_day.csv"), row.names = FALSE)

rr_means_rate <- red |> select(Rate, Day, all_of(DVS$var)) |>
  pivot_longer(all_of(DVS$var), names_to = "var", values_to = "y") |>
  group_by(var, Rate, Day) |> summarise(M = mean(y), SD = sd(y), .groups = "drop") |>
  left_join(DVS[, c("var", "label")], by = "var")
say("\n-- trajectories by reduction rate --")
capt(as.data.frame(rr_means_rate |> filter(var == "AOAUsefulness") |>
                     mutate(across(c(M, SD), ~round(.x, 2)))))
write.csv(rr_means_rate, file.path(OUT, "tables", "means_by_rate_day.csv"), row.names = FALSE)

# =============================================================================
# 5b  INFORMATION STATE vs. EXPOSURE HISTORY
#
#  The reduction schedule (see the study materials) steps through five display
#  states, from the full set down to basic information only:
#     5 = basic + hazard location + ego trajectory + pedestrian intention
#         + other vehicles' trajectories + pedestrian recognition + moving objects
#     4 = basic + hazard location + ego trajectory + pedestrian intention
#         + other vehicles' trajectories
#     3 = basic + hazard location + ego trajectory
#     2 = basic + hazard location
#     1 = basic information only
#  Recovery restores the full set during the critical event, after which the
#  reduction resumes at the same pace -- so the recovery conditions also show
#  MORE information on days 4 and 5 than their no-recovery counterparts.
#  That is a confound between "information was restored at the event" and
#  "more information is on screen now", and it has to be separated.
# =============================================================================
hdr("5b  INFORMATION STATE vs. EXPOSURE HISTORY")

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

strategy_levels <- levels(d$VisStrategie)
d <- d |> left_join(SCHEDULE, by = c("VisStrategie", "Day")) |>
  mutate(VisStrategie = factor(VisStrategie, levels = strategy_levels))
stopifnot(!any(is.na(d$InfoLevel)), is.factor(d$VisStrategie))
say("display state by condition and session:")
capt(as.data.frame(SCHEDULE |> pivot_wider(names_from = Day, values_from = InfoLevel,
                                           names_prefix = "Day ")))

# --- randomisation check: on day 1 every condition showed the identical display
say("\n-- day 1 randomisation check (all conditions saw the full display) --")
d1 <- d |> filter(Day == 1)
rand_check <- lapply(DVS$var, function(v) {
  k <- kruskal.test(d1[[v]] ~ d1$VisStrategie)
  data.frame(DV = DVS$label[DVS$var == v], chi2 = unname(k$statistic), p = k$p.value)
}) |> bind_rows()
rand_check$p_BH <- p.adjust(rand_check$p, "BH")
capt(rand_check |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(rand_check, file.path(OUT, "tables", "day1_randomisation_check.csv"), row.names = FALSE)
mac("RandCheckNsig", sum(rand_check$p_BH < .05))

# --- does the outcome track what is on screen now, or how long you have used it?
say("\n-- competing predictors: current display state vs. elapsed exposure --")
info_vs_time <- lapply(DVS$var, function(v) {
  f0 <- as.formula(paste0("`", v, "` ~ DayC + (1|PROLIFICID)"))
  f1 <- as.formula(paste0("`", v, "` ~ InfoLevel + (1|PROLIFICID)"))
  f2 <- as.formula(paste0("`", v, "` ~ DayC + InfoLevel + (1|PROLIFICID)"))
  m0 <- suppressMessages(lmer(f0, data = d)); m1 <- suppressMessages(lmer(f1, data = d))
  m2 <- suppressMessages(lmer(f2, data = d))
  s  <- summary(m2)$coefficients
  data.frame(DV = DVS$label[DVS$var == v],
             AIC_time = AIC(m0), AIC_info = AIC(m1), AIC_both = AIC(m2),
             b_time = s["DayC", "Estimate"],      p_time = s["DayC", "Pr(>|t|)"],
             b_info = s["InfoLevel", "Estimate"], p_info = s["InfoLevel", "Pr(>|t|)"])
}) |> bind_rows()
info_vs_time$p_time_BH <- p.adjust(info_vs_time$p_time, "BH")
info_vs_time$p_info_BH <- p.adjust(info_vs_time$p_info, "BH")
info_vs_time$better <- with(info_vs_time,
  ifelse(AIC_time < AIC_info - 2, "exposure",
  ifelse(AIC_info < AIC_time - 2, "display state", "indistinguishable")))
capt(info_vs_time |> mutate(across(where(is.numeric), ~signif(.x, 3))))
write.csv(info_vs_time, file.path(OUT, "tables", "info_state_vs_exposure.csv"), row.names = FALSE)

# --- the confound-free test of recovery -------------------------------------
# On day 5 the two FAST conditions show exactly the same display (basic
# information only). Any difference between them at that point cannot come from
# what is on screen; it can only come from having experienced restoration
# during the critical event two sessions earlier.
say("\n-- confound-free carry-over test: day 5, Fast with vs. without recovery",
    " (identical display: basic information only) --")
carry <- d |> filter(Day == 5, Rate == "Fast") |> droplevels()
capt(carry |> group_by(Recovery) |> summarise(n = n(), .groups = "drop"))
carry_tab <- lapply(DVS$var, function(v) {
  a <- carry[[v]][carry$Recovery == "Recovery"]
  b <- carry[[v]][carry$Recovery == "No recovery"]
  w  <- suppressWarnings(wilcox.test(a, b))
  bf <- extractBF(ttestBF(x = a, y = b))$bf
  data.frame(DV = DVS$label[DVS$var == v], n_rec = length(a), n_norec = length(b),
             M_recovery = mean(a), M_norecovery = mean(b),
             W = unname(w$statistic), p = w$p.value, BF10 = bf)
}) |> bind_rows()
carry_tab$p_BH <- p.adjust(carry_tab$p, "BH")
capt(carry_tab |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(carry_tab, file.path(OUT, "tables", "carryover_day5_identical_display.csv"), row.names = FALSE)

# and the same comparison on day 4, where the displays do differ -- reported so
# that the reader can see which part of the effect is confounded
say("\n-- day 4 comparison (displays DIFFER: state 3 vs state 1) --")
cmp4 <- d |> filter(Day == 4, Rate == "Fast") |> droplevels()
cmp4_tab <- lapply(DVS$var, function(v) {
  a <- cmp4[[v]][cmp4$Recovery == "Recovery"]; b <- cmp4[[v]][cmp4$Recovery == "No recovery"]
  w <- suppressWarnings(wilcox.test(a, b))
  data.frame(DV = DVS$label[DVS$var == v], M_recovery = mean(a), M_norecovery = mean(b),
             p = w$p.value)
}) |> bind_rows()
cmp4_tab$p_BH <- p.adjust(cmp4_tab$p, "BH")
capt(cmp4_tab |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(cmp4_tab, file.path(OUT, "tables", "day4_fast_with_vs_without.csv"), row.names = FALSE)

# =============================================================================
# 6  EVENT-LOCKED ANALYSIS AROUND THE DAY-3 CRITICAL EVENT
# =============================================================================
hdr("6  EVENT-LOCKED ANALYSIS (day 2 -> 3 -> 4)")

evt <- d |> filter(Day %in% 2:4) |>
  select(PROLIFICID, VisModal, VisStrategie, Recovery, Day, all_of(DVS$var)) |>
  pivot_longer(all_of(DVS$var), names_to = "var", values_to = "y") |>
  pivot_wider(names_from = Day, values_from = y, names_prefix = "d") |>
  mutate(onset = d3 - d2,      # change when the critical event happens
         after = d4 - d3)      # change once it is over

evt_tab <- evt |> group_by(var, Recovery) |>
  summarise(n = n(), M_onset = mean(onset, na.rm = TRUE), SD_onset = sd(onset, na.rm = TRUE),
            M_after = mean(after, na.rm = TRUE), SD_after = sd(after, na.rm = TRUE),
            .groups = "drop") |>
  left_join(DVS[, c("var", "label")], by = "var")
capt(as.data.frame(evt_tab |> mutate(across(where(is.numeric), ~round(.x, 2)))))
write.csv(evt_tab, file.path(OUT, "tables", "event_locked_means.csv"), row.names = FALSE)

# does the recovery mechanism change the reaction to the event?
evt_tests <- lapply(DVS$var, function(v) {
  s <- evt |> filter(var == v)
  k1 <- kruskal.test(onset ~ Recovery, data = s)
  k2 <- kruskal.test(after ~ Recovery, data = s)
  data.frame(DV = DVS$label[DVS$var == v],
             chi_onset = unname(k1$statistic), p_onset = k1$p.value,
             chi_after = unname(k2$statistic), p_after = k2$p.value)
}) |> bind_rows()
evt_tests$p_onset_BH <- p.adjust(evt_tests$p_onset, "BH")
evt_tests$p_after_BH <- p.adjust(evt_tests$p_after, "BH")
# epsilon^2 effect size for Kruskal-Wallis: chi2 / (n - 1)
n_evt <- n_distinct(evt$PROLIFICID)
evt_tests$eps2_onset <- evt_tests$chi_onset / (n_evt - 1)
evt_tests$eps2_after <- evt_tests$chi_after / (n_evt - 1)
capt(evt_tests |> mutate(across(where(is.numeric), ~signif(.x, 3))))
write.csv(evt_tests, file.path(OUT, "tables", "event_locked_tests.csv"), row.names = FALSE)

say("\n-- pairwise Dunn tests on the post-event change, where the omnibus survives BH --")
evt_dunn <- list()
for (i in which(evt_tests$p_after_BH < .05)) {
  v <- DVS$var[DVS$label == evt_tests$DV[i]]
  s <- evt |> filter(var == v) |> as.data.frame()
  say("\n--- ", evt_tests$DV[i], ": change from session 3 to 4 by recovery mechanism ---")
  dt <- dunnTest(after ~ Recovery, data = s, method = "holm")
  capt(dt$res)
  r <- dt$res; r$DV <- evt_tests$DV[i]; evt_dunn[[v]] <- r
}
if (length(evt_dunn))
  write.csv(bind_rows(evt_dunn), file.path(OUT, "tables", "event_locked_dunn.csv"), row.names = FALSE)

# also: did anything change at the event at all, collapsing over conditions?
evt_within <- lapply(DVS$var, function(v) {
  s <- evt |> filter(var == v)
  w1 <- suppressWarnings(wilcox.test(s$d3, s$d2, paired = TRUE))
  w2 <- suppressWarnings(wilcox.test(s$d4, s$d3, paired = TRUE))
  data.frame(DV = DVS$label[DVS$var == v],
             M_d2 = mean(s$d2), M_d3 = mean(s$d3), M_d4 = mean(s$d4),
             p_23 = w1$p.value, p_34 = w2$p.value)
}) |> bind_rows()
evt_within$p_23_BH <- p.adjust(evt_within$p_23, "BH")
evt_within$p_34_BH <- p.adjust(evt_within$p_34, "BH")
capt(evt_within |> mutate(across(where(is.numeric), ~signif(.x, 3))))
write.csv(evt_within, file.path(OUT, "tables", "event_within.csv"), row.names = FALSE)

# =============================================================================
# 7  GROWTH-CURVE MODELS -- THE LONGITUDINAL CLAIM
# =============================================================================
hdr("7  LINEAR GROWTH-CURVE MODELS (session as a continuous predictor)")

growth <- list(); growth_slopes <- list()
for (i in seq_len(nrow(DVS))) {
  v <- DVS$var[i]
  f <- as.formula(paste0("`", v, "` ~ VisModal * VisStrategie * DayC + (1 + DayC | PROLIFICID)"))
  m <- suppressMessages(suppressWarnings(lmer(f, data = d,
        control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))))
  a <- as.data.frame(anova(m))
  a$DV <- DVS$label[i]; a$Term <- rownames(a)
  growth[[v]] <- a[, c("DV", "Term", "NumDF", "DenDF", "F value", "Pr(>F)")]

  # average per-session slope and its CI, marginal over the design
  tr <- try(as.data.frame(emtrends(m, ~ 1, var = "DayC")), silent = TRUE)
  if (!inherits(tr, "try-error")) {
    growth_slopes[[v]] <- data.frame(DV = DVS$label[i], slope = tr$DayC.trend,
                                     lower = tr$lower.CL, upper = tr$upper.CL)
  }
  # slope per strategy -- the decay-rate parameter of the framework
  trs <- try(as.data.frame(emtrends(m, ~ VisStrategie, var = "DayC")), silent = TRUE)
  if (!inherits(trs, "try-error")) {
    trs$DV <- DVS$label[i]
    growth_slopes[[paste0(v, "_by_strategy")]] <- trs
  }
}
growth <- bind_rows(growth); names(growth) <- c("DV", "Term", "df1", "df2", "F", "p")
growth <- growth |> group_by(Term) |> mutate(p_BH = p.adjust(p, "BH")) |> ungroup()
capt(as.data.frame(growth |> filter(p < .05) |> arrange(Term, p) |>
                     mutate(across(c(F, df2), ~round(.x, 2)), across(c(p, p_BH), ~signif(.x, 3)))))
write.csv(growth, file.path(OUT, "tables", "growth_anova.csv"), row.names = FALSE)

slopes_marginal <- bind_rows(growth_slopes[DVS$var])
capt(slopes_marginal |> mutate(across(where(is.numeric), ~round(.x, 3))))
slopes_marginal$sig <- with(slopes_marginal, (lower > 0 & upper > 0) | (lower < 0 & upper < 0))
write.csv(slopes_marginal, file.path(OUT, "tables", "growth_slopes.csv"), row.names = FALSE)

slopes_by_strategy <- bind_rows(growth_slopes[grep("_by_strategy$", names(growth_slopes))])
write.csv(slopes_by_strategy, file.path(OUT, "tables", "growth_slopes_by_strategy.csv"), row.names = FALSE)
say("\n-- per-strategy slopes --")
capt(as.data.frame(slopes_by_strategy |> mutate(across(where(is.numeric), ~round(.x, 3)))))

# =============================================================================
# 8  BAYES FACTORS FOR THE NULL RESULTS
# =============================================================================
hdr("8  BAYES FACTORS FOR THE NULL RESULTS")

# aggregate to one score per participant, then a between-subjects BF for modality
agg <- d |> group_by(PROLIFICID, VisModal) |>
  summarise(across(all_of(DVS$var), mean), .groups = "drop")
bf_mod <- lapply(DVS$var, function(v) {
  b <- ttestBF(formula = as.formula(paste0("`", v, "` ~ VisModal")), data = as.data.frame(agg))
  e <- extractBF(b)
  data.frame(DV = DVS$label[DVS$var == v], BF10 = e$bf, BF01 = 1 / e$bf,
             M_AR  = mean(agg[[v]][agg$VisModal == "AR"]),
             M_LED = mean(agg[[v]][agg$VisModal == "LED"]))
}) |> bind_rows()
say("-- modality (AR vs LED), participant-level means --")
capt(bf_mod |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(bf_mod, file.path(OUT, "tables", "bf_modality.csv"), row.names = FALSE)
mac("BFmodMin", fmt(min(bf_mod$BF01), 1)); mac("BFmodMax", fmt(max(bf_mod$BF01), 1))

# same logic for the strategy factor on the DVs where the ART found nothing
bf_strat <- lapply(DVS$var, function(v) {
  ag <- d |> group_by(PROLIFICID, VisStrategie) |>
    summarise(y = mean(.data[[v]]), .groups = "drop") |> as.data.frame()
  b <- anovaBF(y ~ VisStrategie, data = ag, progress = FALSE)
  e <- extractBF(b)
  data.frame(DV = DVS$label[DVS$var == v], BF10 = e$bf[1], BF01 = 1 / e$bf[1])
}) |> bind_rows()
say("-- strategy (5 levels), participant-level means --")
capt(bf_strat |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(bf_strat, file.path(OUT, "tables", "bf_strategy.csv"), row.names = FALSE)

# =============================================================================
# 9  BASELINE (NO VISUALIZATION) COMPARISONS
# =============================================================================
hdr("9  BASELINE COMPARISONS")

base_cmp <- filtered_df |>
  mutate(Cond = factor(ifelse(VisModal == "A3_Baseline", "Baseline",
                              as.character(VisStrategie)),
                       levels = c("Baseline", levels(d$VisStrategie))))
agg_b <- base_cmp |> group_by(PROLIFICID, Cond) |>
  summarise(across(all_of(DVS$var), mean), .groups = "drop")

base_tab <- lapply(DVS$var, function(v) {
  k <- kruskal.test(agg_b[[v]] ~ agg_b$Cond)
  out <- data.frame(DV = DVS$label[DVS$var == v], chi2 = unname(k$statistic),
                    df = unname(k$parameter), p = k$p.value,
                    M_baseline = mean(agg_b[[v]][agg_b$Cond == "Baseline"]),
                    M_visualised = mean(agg_b[[v]][agg_b$Cond != "Baseline"]))
  out
}) |> bind_rows()
base_tab$p_BH <- p.adjust(base_tab$p, "BH")
capt(base_tab |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(base_tab, file.path(OUT, "tables", "baseline_kruskal.csv"), row.names = FALSE)

# direct baseline-vs-visualised contrast per DV, with a Bayes factor
base_direct <- lapply(DVS$var, function(v) {
  a <- agg_b[[v]][agg_b$Cond == "Baseline"]; b <- agg_b[[v]][agg_b$Cond != "Baseline"]
  w <- suppressWarnings(wilcox.test(a, b))
  bf <- extractBF(ttestBF(x = a, y = b))$bf
  data.frame(DV = DVS$label[DVS$var == v], M_baseline = mean(a), M_vis = mean(b),
             W = unname(w$statistic), p = w$p.value, BF10 = bf, BF01 = 1 / bf)
}) |> bind_rows()
base_direct$p_BH <- p.adjust(base_direct$p, "BH")
capt(base_direct |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(base_direct, file.path(OUT, "tables", "baseline_vs_visualised.csv"), row.names = FALSE)

# baseline trajectory over days -- is the day effect just repeated testing?
base_day <- lapply(DVS$var, function(v) {
  s <- only_baseline
  fr <- try(friedman.test(y = s[[v]], groups = s$DayThisTime, blocks = s$PROLIFICID), silent = TRUE)
  if (inherits(fr, "try-error")) return(NULL)
  data.frame(DV = DVS$label[DVS$var == v], chi2 = unname(fr$statistic),
             df = unname(fr$parameter), p = fr$p.value,
             M_d1 = mean(s[[v]][s$Day == 1]), M_d5 = mean(s[[v]][s$Day == 5]))
}) |> bind_rows()
base_day$p_BH <- p.adjust(base_day$p, "BH")
say("-- day effects WITHIN the no-visualization baseline group (n = ", N_BASE, ") --")
capt(base_day |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(base_day, file.path(OUT, "tables", "baseline_day_effects.csv"), row.names = FALSE)

# =============================================================================
# 10  POST-STUDY ELEMENT PREFERENCES AND RANKINGS
# =============================================================================
hdr("10  ELEMENT RETENTION PREFERENCES AND RANKINGS")

elem_labels <- c(
  "VisItemsXY[VisLocHazard]"        = "Hazard location",
  "VisItemsXY[VisTrajectoryEgo]"    = "Ego trajectory",
  "VisItemsXY[VisPedRec]"           = "Pedestrian recognition",
  "VisItemsXY[VisMovingObjects]"    = "Moving objects",
  "VisItemsXY[VisPedIntent]"        = "Pedestrian intention",
  "VisItemsXY[VisTrajectoryOthers]" = "Other vehicles' trajectories")

pref_raw <- filtered_df |> filter(!is.na(`VisItemsXY[VisLocHazard]`)) |>
  select(PROLIFICID, VisModal, VisStrategie, all_of(names(elem_labels)))
say("participants providing retention preferences: ", nrow(pref_raw))

pref <- lapply(names(elem_labels), function(v) {
  x <- as.numeric(pref_raw[[v]]); x <- x[!is.na(x)]
  w <- suppressWarnings(wilcox.test(x, mu = 0))
  data.frame(Element = elem_labels[[v]], n = length(x), M = mean(x), SD = sd(x),
             Mdn = median(x), V = unname(w$statistic), p = w$p.value,
             pct_keep = 100 * mean(x > 0), pct_drop = 100 * mean(x < 0))
}) |> bind_rows()
pref$p_holm <- p.adjust(pref$p, "holm")
pref <- pref |> arrange(desc(M))
capt(pref |> mutate(across(where(is.numeric), ~round(.x, 3))))
write.csv(pref, file.path(OUT, "tables", "element_preferences.csv"), row.names = FALSE)

# do the elements differ from each other?
pm <- as.matrix(sapply(pref_raw[names(elem_labels)], as.numeric))
pm <- pm[complete.cases(pm), ]
say("Friedman across the six elements (n = ", nrow(pm), "):")
capt(friedman.test(pm))

# forced rankings, collected separately per modality
rk_long <- bind_rows(
  filtered_df |> filter(!is.na(`rankVisualizationsY[1]`)) |>
    select(PROLIFICID, VisModal, num_range("rankVisualizationsY[", 1:6, "]")) |>
    pivot_longer(-c(PROLIFICID, VisModal), names_to = "pos", values_to = "element"),
  filtered_df |> filter(!is.na(`rankVisualizationsX[1]`)) |>
    select(PROLIFICID, VisModal, num_range("rankVisualizationsX[", 1:6, "]")) |>
    pivot_longer(-c(PROLIFICID, VisModal), names_to = "pos", values_to = "element")) |>
  mutate(rank = as.numeric(gsub("\\D", "", sub(".*\\[", "", pos))))
say("participants providing a ranking: ", n_distinct(rk_long$PROLIFICID))
capt(rk_long |> count(VisModal, PROLIFICID) |> count(VisModal, name = "participants"))
rk_summary <- rk_long |> group_by(element) |>
  summarise(mean_rank = mean(rank), sd = sd(rank), n = n(), .groups = "drop") |>
  arrange(mean_rank)
capt(as.data.frame(rk_summary |> mutate(across(where(is.numeric), ~round(.x, 2)))))
rk_by_mod <- rk_long |> group_by(VisModal, element) |>
  summarise(mean_rank = mean(rank), .groups = "drop") |>
  pivot_wider(names_from = VisModal, values_from = mean_rank)
capt(as.data.frame(rk_by_mod |> mutate(across(where(is.numeric), ~round(.x, 2)))))
write.csv(rk_summary, file.path(OUT, "tables", "element_rankings.csv"), row.names = FALSE)
write.csv(rk_by_mod,  file.path(OUT, "tables", "element_rankings_by_modality.csv"), row.names = FALSE)

rk_wide <- rk_long |> select(PROLIFICID, element, rank) |>
  pivot_wider(names_from = element, values_from = rank) |>
  select(-PROLIFICID) |> as.matrix()
rk_wide <- rk_wide[complete.cases(rk_wide), ]
say("Friedman across ranked elements (n = ", nrow(rk_wide), "):")
capt(friedman.test(rk_wide))

# =============================================================================
# 11  FREE-TEXT CORPUS EXPORT
# =============================================================================
hdr("11  FREE-TEXT CORPUS")

qual <- filtered_df |>
  filter(Day == 5) |>
  select(PROLIFICID, VisModal, VisStrategie, Rate, Recovery,
         behaviourExpectation = behaviorOpen, visualizationOpinion = opinion,
         desiredImprovement = ImprovementVis)
say("day-5 respondents: ", nrow(qual))
for (v in c("behaviourExpectation", "visualizationOpinion", "desiredImprovement")) {
  say(v, ": ", sum(!is.na(qual[[v]]) & nchar(trimws(qual[[v]])) > 2), " non-empty responses, ",
      "median ", median(nchar(qual[[v]]), na.rm = TRUE), " characters")
}
write.csv(qual, file.path(OUT, "freetext_corpus.csv"), row.names = FALSE, fileEncoding = "UTF-8")
say("wrote ", file.path(OUT, "freetext_corpus.csv"),
    " -- this is the input for the thematic analysis reported in the paper")

# =============================================================================
# 12  DEMOGRAPHICS
# =============================================================================
hdr("12  DEMOGRAPHICS")

demo <- filtered_df |> filter(!is.na(age)) |> distinct(PROLIFICID, .keep_all = TRUE)
say("demographic records: ", nrow(demo))
say("age  M = ", fmt(mean(demo$age)), "  SD = ", fmt(sd(demo$age)),
    "  range ", min(demo$age), "-", max(demo$age))
capt(table(demo$gender, useNA = "ifany"))
capt(table(demo$job, useNA = "ifany"))
capt(table(demo$education, useNA = "ifany"))
capt(table(demo$drivingfrequency, useNA = "ifany"))
capt(table(demo$distance, useNA = "ifany"))
for (v in c("interest[interest]", "interest[ease]", "interest[reality]",
            "concerns[impact]", "concerns[infra]", "concerns[safety]")) {
  x <- as.numeric(demo[[v]])
  say(sprintf("%-22s M = %.2f  SD = %.2f  (n = %d)", v, mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), sum(!is.na(x))))
}
say("immersion (TUI) M = ", fmt(mean(d$tui_score)), " SD = ", fmt(sd(d$tui_score)))
say("short SUS       M = ", fmt(mean(d$sus_score)), " SD = ", fmt(sd(d$sus_score)))
mac("AgeM", fmt(mean(demo$age), 1)); mac("AgeSD", fmt(sd(demo$age), 1))
mac("TUIM", fmt(mean(d$tui_score))); mac("TUISD", fmt(sd(d$tui_score)))
mac("SUSM", fmt(mean(d$sus_score), 1)); mac("SUSSD", fmt(sd(d$sus_score), 1))

# =============================================================================
# 13  FIGURES
# =============================================================================
hdr("13  FIGURES")

OKABE <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")
theme_paper <- theme_minimal(base_size = 22) +
  theme(panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.background = element_rect(fill = "white", colour = "grey80"),
        axis.title = element_text(face = "bold"))

traj_plot <- function(dv, ylab, legend_pos = c(0.5, 0.9), baseline_y = NULL) {
  base_mean <- only_baseline |> group_by(DayThisTime) |>
    summarise(y = mean(.data[[dv]]), .groups = "drop")
  p <- ggplot(d, aes(x = DayThisTime, y = .data[[dv]],
                     colour = VisStrategie, group = VisStrategie,
                     shape = VisStrategie, linetype = VisStrategie)) +
    annotate("rect", xmin = 2.5, xmax = 3.5, ymin = -Inf, ymax = Inf,
             fill = "grey85", alpha = 0.55) +
    stat_summary(fun = mean, geom = "line", linewidth = 1.1) +
    stat_summary(fun = mean, geom = "point", size = 4) +
    stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = .25, linewidth = .8) +
    geom_line(data = base_mean, aes(x = DayThisTime, y = y, group = 1),
              inherit.aes = FALSE, colour = "grey30", linetype = "dotted", linewidth = 1.1) +
    geom_point(data = base_mean, aes(x = DayThisTime, y = y),
               inherit.aes = FALSE, colour = "grey30", size = 3, shape = 4) +
    scale_colour_manual(values = OKABE) +
    scale_shape_manual(values = c(16, 17, 15, 18, 8)) +
    scale_linetype_manual(values = c("solid", "longdash", "dashed", "dotdash", "twodash")) +
    labs(x = "Session (day)", y = ylab) +
    theme_paper + theme(legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 2))
  if (!is.null(baseline_y))
    p <- p + annotate("text", x = 0.85, y = baseline_y, label = "no visualization",
                      colour = "grey30", size = 5, hjust = 0)
  p <- p + annotate("text", x = 3, y = Inf, label = "critical event",
                    vjust = 1.4, size = 5, colour = "grey25")
  p
}

figs <- list(
  list(dv = "overallTiAUnderstanding", f = "predictability_interaction.pdf", y = "Predictability"),
  list(dv = "AOAUsefulness",           f = "usefulness_interaction.pdf",     y = "Usefulness"),
  list(dv = "AOASatisfying",           f = "satisfying_interaction.pdf",     y = "Satisfaction"),
  list(dv = "Valence",                 f = "valence_interaction.pdf",        y = "Valence"),
  list(dv = "TLX",                     f = "tlx_interaction.pdf",            y = "Cognitive load"),
  list(dv = "overallTiATrust",         f = "trust_interaction.pdf",          y = "Trust"),
  list(dv = "ps_score",                f = "ps_interaction.pdf",             y = "Perceived safety"),
  list(dv = "SA",                      f = "sa_interaction.pdf",             y = "Situation awareness"),
  list(dv = "tui_score",               f = "tui_interaction.pdf",            y = "Immersion (TUI)")
)
for (g in figs) {
  p <- traj_plot(g$dv, g$y)
  ggsave(file.path("plots", g$f), p, width = 9, height = 7, device = cairo_pdf)
  say("wrote plots/", g$f)
}

# element retention preference figure
pref_plot_df <- pref_raw |>
  pivot_longer(all_of(names(elem_labels)), names_to = "v", values_to = "y") |>
  mutate(Element = factor(elem_labels[v], levels = rev(pref$Element)), y = as.numeric(y))
p <- ggplot(pref_plot_df, aes(x = Element, y = y)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = .2, linewidth = .9) +
  stat_summary(fun = mean, geom = "point", size = 4.5, colour = OKABE[1]) +
  coord_flip() +
  scale_y_continuous(limits = c(-2, 2),
                     breaks = -2:2,
                     labels = c("-2\nremove", "-1", "0", "+1", "+2\nkeep")) +
  labs(x = NULL, y = "Should this element be kept after five sessions?") +
  theme_paper
ggsave("plots/element_preferences.pdf", p, width = 9, height = 6, device = cairo_pdf)
say("wrote plots/element_preferences.pdf")

# event-locked change figure
evt_plot_df <- evt |> filter(var %in% c("AOASatisfying", "AOAUsefulness",
                                        "overallTiAUnderstanding", "Valence")) |>
  left_join(DVS[, c("var", "label")], by = "var") |>
  select(label, Recovery, onset, after) |>
  pivot_longer(c(onset, after), names_to = "window", values_to = "delta") |>
  mutate(window = factor(window, levels = c("onset", "after"),
                         labels = c("session 2 -> 3\n(event)", "session 3 -> 4\n(after)")))
p <- ggplot(evt_plot_df, aes(x = window, y = delta, colour = Recovery, group = Recovery,
                             shape = Recovery)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  stat_summary(fun = mean, geom = "line", linewidth = 1.1,
               position = position_dodge(width = .3)) +
  stat_summary(fun = mean, geom = "point", size = 4, position = position_dodge(width = .3)) +
  stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = .2,
               position = position_dodge(width = .3)) +
  facet_wrap(~label, scales = "free_y") +
  scale_colour_manual(values = OKABE) +
  labs(x = NULL, y = "Change between consecutive sessions") +
  theme_paper + theme(legend.position = "bottom")
ggsave("plots/event_locked.pdf", p, width = 11, height = 8, device = cairo_pdf)
say("wrote plots/event_locked.pdf")

# =============================================================================
# 14  RESULT MACROS FOR THE MANUSCRIPT
# =============================================================================
hdr("14  RESULT MACROS")

# \providecommand rather than \newcommand so that this file can be \input into a
# manuscript that already hard-codes some of the same macros without clashing.
macro_lines <- sort(vapply(ls(MACROS), function(n)
  sprintf("\\providecommand{\\res%s}{%s\\xspace}", n, get(n, envir = MACROS)), character(1)))
writeLines(c("% auto-generated by 01_primary_analysis.R -- do not edit by hand",
             macro_lines), file.path(OUT, "result_macros.tex"))
say(paste(macro_lines, collapse = "\n"))
say("\nwrote ", file.path(OUT, "result_macros.tex"))
say("\nDONE. Full log: ", LOG)
