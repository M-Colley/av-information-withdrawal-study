# =============================================================================
#  Regenerate CHI 2027 Revision Figures & Two-Sided Effect-Size CIs
#  Appended to / sourced alongside analysis/03_revision_models.R
# =============================================================================

suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(effectsize)
})
set.seed(42)

# 1. Print exact two-sided 95% CIs for partial eta^2 on all omnibus & rate x recovery tests
om <- read.csv("results/tables/omnibus_art.csv")
rr <- read.csv("results/tables/rate_recovery_art.csv")

two_sided_eta <- function(df_in, name) {
  cat("\n=== TWO-SIDED 95% CIs ON PARTIAL ETA^2:", name, "===\n")
  for (i in seq_len(nrow(df_in))) {
    r <- df_in[i, ]
    es <- effectsize::F_to_eta2(r$F, r$df1, r$df2, ci = 0.95, alternative = "two.sided")
    cat(sprintf("%-20s | %-28s | F(%.0f, %.0f) = %.2f, p = %.4g, p_BH = %.3f, peta2 = %.3f, 95%% CI [%.3f, %.3f]\n",
                r$DV, r$Term, r$df1, r$df2, r$F, r$p, r$p_BH, es$Eta2_partial, es$CI_low, es$CI_high))
  }
}
two_sided_eta(om |> filter(p < .065 | Term == "VisModal") |> arrange(Term, p), "OMNIBUS")
two_sided_eta(rr |> filter(p < .05) |> arrange(p), "RATE x RECOVERY")

# 2. Rebuild data for publication-grade figures
main_src <- readLines(file.path("analysis", "01_primary_analysis.R"))
stop_at <- grep("^# 1  ATTENTION CHECKS", main_src)[1]
prep_env <- new.env()
suppressWarnings(suppressMessages(
  eval(parse(text = paste(main_src[1:(stop_at - 3)], collapse = "\n")), envir = prep_env)
))
filtered_df   <- prep_env$filtered_df
d             <- prep_env$d
only_baseline <- prep_env$only_baseline

SCHEDULE <- tribble(
  ~VisStrategie,              ~`1`, ~`2`, ~`3`, ~`4`, ~`5`,
  "No reduction",                5,    5,    5,    5,    5,
  "Gradual without recovery",    5,    4,    3,    2,    1,
  "Gradual with recovery",       5,    4,    5,    4,    3,
  "Fast without recovery",       5,    3,    1,    1,    1,
  "Fast with recovery",          5,    3,    5,    3,    1
) |> pivot_longer(-VisStrategie, names_to = "Day", values_to = "InfoLevel") |>
  mutate(Day = as.numeric(Day), VisStrategie = factor(VisStrategie, levels = levels(d$VisStrategie)))
lv <- levels(d$VisStrategie)
d <- d |> left_join(SCHEDULE, by = c("VisStrategie", "Day")) |>
  mutate(VisStrategie = factor(VisStrategie, levels = lv))

dir.create("plots", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

OKABE <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")
theme_chi <- theme_minimal(base_size = 9.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "grey92"),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.margin = margin(t = 0, b = 0),
    legend.box.margin = margin(t = -4, b = 0),
    axis.title = element_text(face = "bold", size = 9.5),
    strip.text = element_text(face = "bold", size = 9.5),
    plot.margin = margin(t = 6, r = 8, b = 4, l = 6)
  )

save_both <- function(filename, plot_obj, w, h) {
  ggsave(file.path("plots", filename), plot_obj, width = w, height = h, device = cairo_pdf)
  ggsave(file.path("figures", filename), plot_obj, width = w, height = h, device = cairo_pdf)
  cat("Saved plots/", filename, "and figures/", filename, sprintf("(%.1f x %.1f in)\n", w, h))
}

# --- FIGURE 4: Mental Demand (TLX) -- Primary Contrast + Schedule Breakdown ---
tlx_3arm <- filtered_df |>
  mutate(Group = factor(case_when(
    VisStrategie == "No reduction" ~ "Constant full display (n=14)",
    VisModal == "A3_Baseline"      ~ "No-display baseline (n=11)",
    TRUE                           ~ "Withdrawal schedules (n=59)"
  ), levels = c("Constant full display (n=14)", "Withdrawal schedules (n=59)", "No-display baseline (n=11)")))

p_tlx <- ggplot(tlx_3arm, aes(x = Day, y = TLX, colour = Group, shape = Group, linetype = Group)) +
  annotate("rect", xmin = 2.65, xmax = 3.35, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.7) +
  annotate("text", x = 3, y = 16.4, label = "S3 crash", size = 2.8, colour = "grey30", fontface = "italic") +
  stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = 0.16, linewidth = 0.55,
               position = position_dodge(width = 0.24)) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.85,
               position = position_dodge(width = 0.24)) +
  stat_summary(fun = mean, geom = "point", size = 2.3,
               position = position_dodge(width = 0.24)) +
  # Supported session decline bracket
  annotate("segment", x = 1, xend = 5, y = 17.6, yend = 17.6, colour = "grey20", linewidth = 0.45) +
  annotate("segment", x = 1, xend = 1, y = 17.1, yend = 17.6, colour = "grey20", linewidth = 0.45) +
  annotate("segment", x = 5, xend = 5, y = 17.1, yend = 17.6, colour = "grey20", linewidth = 0.45) +
  annotate("text", x = 3, y = 18.25,
           label = "Visualized session decline: p_BH < .001 (S1 > S4, S5); slope vs. baseline: p = .025",
           size = 2.75, colour = "grey15") +
  scale_colour_manual(values = c("#0072B2", "#D55E00", "grey35")) +
  scale_shape_manual(values = c(16, 17, 4)) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  scale_x_continuous(breaks = 1:5, labels = paste0("S", 1:5)) +
  scale_y_continuous(breaks = seq(4, 18, 2)) +
  coord_cartesian(ylim = c(3.5, 19.0)) +
  labs(x = "Session", y = "Mental demand (NASA-TLX, 1-20)") +
  theme_chi +
  guides(colour = guide_legend(nrow = 1))

save_both("tlx_interaction.pdf", p_tlx, w = 6.4, h = 3.0)

# --- FIGURE 5a & 5b: Faceted by Withdrawal Rate (Gradual vs. Fast) with State Labels ---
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

  p <- ggplot(sub_red, aes(x = Day, y = .data[[dv_col]], colour = RecLabel, shape = RecLabel, linetype = RecLabel)) +
    annotate("rect", xmin = 2.65, xmax = 3.35, ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.7) +
    geom_line(data = ref_df, aes(x = Day, y = M, colour = RecLabel, linetype = RecLabel, group = 1),
              linewidth = 0.7) +
    stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = 0.16, linewidth = 0.5,
                 position = position_dodge(width = 0.24), show.legend = FALSE) +
    stat_summary(fun = mean, geom = "line", linewidth = 0.85,
                 position = position_dodge(width = 0.24)) +
    stat_summary(fun = mean, geom = "point", size = 2.1,
                 position = position_dodge(width = 0.24)) +
    geom_text(data = state_lbls,
              aes(x = Day + ifelse(RecLabel == "Restored at S3", -0.15, 0.15),
                  y = ylims[1] + 0.06, label = paste0("[", InfoLevel, "]"), colour = RecLabel),
              size = 2.2, show.legend = FALSE) +
    facet_wrap(~ RateFacet, nrow = 1) +
    scale_colour_manual(values = c("Restored at S3" = "#009E73", "Not restored" = "#D55E00", "Constant full" = "grey40"), drop = FALSE) +
    scale_shape_manual(values = c("Restored at S3" = 16, "Not restored" = 15, "Constant full" = NA), drop = FALSE) +
    scale_linetype_manual(values = c("Restored at S3" = "solid", "Not restored" = "dashed", "Constant full" = "dotted"), drop = FALSE) +
    scale_x_continuous(breaks = 1:5, labels = paste0("S", 1:5)) +
    coord_cartesian(ylim = ylims) +
    labs(x = "Session ([1]-[5] = display state)", y = ylab_txt) +
    theme_chi +
    guides(colour = guide_legend(nrow = 1))

  if (add_s4_annot) {
    ann_df <- data.frame(
      RateFacet = factor(c("Gradual withdrawal", "Fast withdrawal"),
                         levels = c("Gradual withdrawal", "Fast withdrawal")),
      Day = c(4, 4.5), y = c(1.52, 1.52),
      txt = c("S4: p < .001", "S4 & S5: ns")
    )
    p <- p + geom_text(data = ann_df, aes(x = Day, y = y, label = txt),
                       inherit.aes = FALSE, size = 2.5, colour = "grey20", fontface = "italic")
  }
  p
}

p_use <- build_faceted_acc("AOAUsefulness", "Usefulness (-2 to +2)", c(-0.82, 1.55), add_s4_annot = FALSE)
p_sat <- build_faceted_acc("AOASatisfying", "Satisfaction (-2 to +2)", c(-0.82, 1.62), add_s4_annot = TRUE)

save_both("usefulness_interaction.pdf", p_use, w = 4.8, h = 3.1)
save_both("satisfying_interaction.pdf", p_sat, w = 4.8, h = 3.1)

# --- FIGURE 6: Event-Locked Change (1x4 horizontal row, compact & annotated) ---
DVS_SUB <- tribble(
  ~var,                      ~label,
  "overallTiAUnderstanding", "Predictability",
  "AOAUsefulness",           "Usefulness",
  "AOASatisfying",           "Satisfaction",
  "Valence",                 "Valence"
)
evt <- d |> filter(Day %in% 2:4) |>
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

p_evt <- ggplot(evt, aes(x = window, y = delta, colour = Recovery, shape = Recovery, group = Recovery)) +
  geom_hline(yintercept = 0, colour = "grey65", linetype = "dashed", linewidth = 0.45) +
  stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = 0.18, linewidth = 0.5,
               position = position_dodge(width = 0.34)) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.75,
               position = position_dodge(width = 0.34)) +
  stat_summary(fun = mean, geom = "point", size = 2.1,
               position = position_dodge(width = 0.34)) +
  geom_text(data = sig_evt, aes(x = x, y = y, label = txt),
            inherit.aes = FALSE, size = 2.45, colour = "grey15", lineheight = 0.9) +
  facet_wrap(~ label, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c("#0072B2", "#009E73", "#D55E00")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.24))) +
  labs(x = NULL, y = "Consecutive-session change") +
  theme_chi

save_both("event_locked.pdf", p_evt, w = 7.0, h = 2.7)

# --- FIGURE 7: Element Retention Preferences (Compact & Annotated) ---
elem_labels <- c(
  "VisItemsXY[VisLocHazard]"        = "Hazard location (removed 4th)",
  "VisItemsXY[VisTrajectoryEgo]"    = "Ego trajectory (removed 3rd)",
  "VisItemsXY[VisPedRec]"           = "Pedestrian recognition (removed 1st)",
  "VisItemsXY[VisMovingObjects]"    = "Moving objects (removed 1st)",
  "VisItemsXY[VisPedIntent]"        = "Pedestrian intention (removed 2nd)",
  "VisItemsXY[VisTrajectoryOthers]" = "Other vehicles' paths (removed 2nd)"
)
pref_raw <- filtered_df |> filter(!is.na(`VisItemsXY[VisLocHazard]`)) |>
  select(PROLIFICID, all_of(names(elem_labels)))

pref_sum <- pref_raw |>
  pivot_longer(-PROLIFICID, names_to = "v", values_to = "y") |>
  mutate(y = as.numeric(y), Element = elem_labels[v]) |>
  group_by(Element) |>
  summarise(M = mean(y, na.rm = TRUE), pct = round(100 * mean(y > 0, na.rm = TRUE)), .groups = "drop") |>
  arrange(M) |>
  mutate(
    sig = c("ns", "*", "***", "***", "***", "***"),
    annot = sprintf("%d%% keep (%s)", pct, sig)
  )

pref_long <- pref_raw |>
  pivot_longer(-PROLIFICID, names_to = "v", values_to = "y") |>
  mutate(
    y = as.numeric(y),
    Element = factor(elem_labels[v], levels = pref_sum$Element),
    Highlight = ifelse(grepl("Pedestrian recognition", elem_labels[v]), "Mismatch", "Aligned")
  )

p_pref <- ggplot(pref_long, aes(x = Element, y = y, colour = Highlight)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed", linewidth = 0.5) +
  stat_summary(fun.data = mean_cl_boot, geom = "errorbar", width = 0.22, linewidth = 0.65) +
  stat_summary(fun = mean, geom = "point", size = 2.6) +
  geom_text(data = pref_sum |> mutate(Element = factor(Element, levels = pref_sum$Element)),
            aes(x = Element, y = 1.92, label = annot), inherit.aes = FALSE,
            size = 2.65, hjust = 1, colour = "grey20") +
  coord_flip(ylim = c(-0.5, 1.98)) +
  scale_colour_manual(values = c("Aligned" = "#0072B2", "Mismatch" = "#D55E00"), guide = "none") +
  scale_y_continuous(breaks = c(-0.5, 0, 0.5, 1.0, 1.5),
                     labels = c("-0.5", "0 (neutral)", "+0.5", "+1.0", "+1.5")) +
  labs(x = NULL, y = "Post-study retention rating (-2 = remove, +2 = keep; n = 73)") +
  theme_chi

save_both("element_preferences.pdf", p_pref, w = 6.2, h = 2.5)
