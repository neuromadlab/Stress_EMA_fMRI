########################################################################
# Stronger brain responses to acute stress reflect greater everyday
# stress variability -- Kördel et al.
#
# R analysis script includes data from
# the screening session (S0), fMRI Session 1 (S1) and EMA.
#
# This script reproduces all statistical analyses and figures that were
# run in R for the manuscript. Whole-brain fMRI analyses (first- and
# second-level GLM, gPPI, leave-one-out consensus masks, cluster-level
# FWE correction) were performed in SPM12/MATLAB and are NOT part of
# this script.
#
########################################################################

# ======================================================================
# 0. Setup
# ======================================================================

rm(list = ls())

library(ggplot2)
library(cowplot)
library(readxl)
library(tidyverse)
library(ggridges)
library(ggdist)
library(dplyr)
library(ggeffects)
library(lmerTest)
library(emmeans)
library(ggsignif)
library(patchwork)

theme_set(theme_cowplot(font_size = 12))

# Shared colour used across several scatterplots
highlight_colour <- "#0072B2"

# ======================================================================
# 1. Load data
# ======================================================================

data   <- read_excel("stress_EMA_S1.xlsx")            # main session-level data
dCort  <- read_excel("cortisol_S0.xlsx")               # fasting cortisol, screening (S0)
dEMA   <- read_excel("EMA_S1.xlsx")                    # raw EMA data
dfMRI  <- read_excel("fMRI.xlsx")                      # mean activation / deactivation (consensus masks)

# ROI estimates extracted from the SPM group-level stress vs. control contrast
dROI <- read.csv("extracted_estimates_stress_control_HOEx.csv")

# Voxel-wise t-values assigned to Yeo networks (BOLD)
StressvsControl_tbl <- read.csv("StressvsControl_Voxel_Yeo_HOe.csv")
EMAsdpos_tbl        <- read.csv("EMAsdpos_Voxel_Yeo_HOe.csv")

# Participant-level mean contrast estimates per Yeo network (BOLD)
net <- read_csv("stress_control_subject_Yeo_means.csv")

# Voxel-wise t-values assigned to Yeo networks (functional connectivity, gPPI)
FC_StressvsControl_tbl <- read.csv("FC_StressvsControl_Voxel_Yeo_HOe.csv")
FC_EMAsdpos_tbl        <- read.csv("FC_EMAsdpos_Voxel_Yeo_HOe.csv")

# Participant-level mean contrast estimates per Yeo network (functional connectivity)
FC_net <- read_csv("FC_stress_control_subject_Yeo_means.csv")

# ======================================================================
# 2. Prepare data
# ======================================================================

## -- 2.1 Main session-level data (`data`) -----------------------------
data$cBMI        <- data$BMI - mean(data$BMI, na.rm = TRUE)
data$cAge        <- data$age_s1 - mean(data$age_s1, na.rm = TRUE)
data$cTaskStress <- data$taskStress - mean(data$taskStress, na.rm = TRUE)
data$cOC_use     <- ifelse(data$OC_use == "1", 0.5, -0.5)   # effect-coded (0.5 = use, -0.5 = no use)

## -- 2.2 Cortisol (`dCort`) and merge into `data` ----------------------
dCort <- dCort %>%
  filter(!is.na(cortisol)) %>%
  mutate(ID = substr(ID, nchar(ID) - 2, nchar(ID)))

data <- data %>%
  left_join(dCort, by = "ID")

data$OC_group[data$ID == "021"] <- 1   # correct missing OC_group label for ID 021

# merge mean activation / deactivation (consensus-mask fMRI summaries) into `data`
data <- data %>%
  left_join(dfMRI, by = "ID")

## -- 2.3 EMA data (`dEMA`) ---------------------------------------------
dEMA$OC_use <- as.numeric(dEMA$OC_use)

dEMA <- dEMA %>%
  inner_join(
    data %>% dplyr::select(
      ID, age_s1, BMI, stress_t2, stress_t3, HR_resting_state,
      HR_MIST_mean, HR_control_mean, HR_stress_mean, diffhr_meanMIST_resting,
      diffhr_meanstress_resting, diffhr_meancontrol_resting
    ),
    by = "ID"
  )

# Mood state = composite of satisfied and depressed (scaled to 1-10)
dEMA <- dEMA %>%
  mutate(MoodState = (satisfied - depressed) / 10) %>%
  group_by(ID) %>%
  ungroup()

# task-induced stress = post-MIST minus pre-MIST subjective stress rating
dEMA$taskStress <- dEMA$stress_t3 - dEMA$stress_t2

# grand-mean centering for interpretable mixed-model coefficients
dEMA$cBMI        <- dEMA$BMI - mean(dEMA$BMI, na.rm = TRUE)
dEMA$cAge        <- dEMA$age_s1 - mean(dEMA$age_s1, na.rm = TRUE)
dEMA$cMoodState  <- dEMA$MoodState - mean(dEMA$MoodState, na.rm = TRUE)
dEMA$cSatisfied  <- dEMA$satisfied / 10 - mean(dEMA$satisfied / 10, na.rm = TRUE)
dEMA$cDepressed  <- dEMA$depressed / 10 - mean(dEMA$depressed / 10, na.rm = TRUE)
dEMA$cTaskStress <- dEMA$taskStress - mean(dEMA$taskStress, na.rm = TRUE)
dEMA$cOC_use     <- dEMA$OC_use - 0.5   # effect-coded

dEMA <- dEMA %>%
  left_join(dCort, by = "ID")

dEMA$OC_group[dEMA$ID == "021"] <- 1
dEMA$cCortisol <- dEMA$cortisol - mean(dEMA$cortisol, na.rm = TRUE)

## -- 2.4 ROI data (`dROI`) ----------------------------------------------
dROI <- dROI %>%
  mutate(ID = substr(as.character(ID), 2, 4)) %>%
  left_join(data %>% dplyr::select(ID, cAge, cBMI, cOC_use, sd_stress_moment), by = "ID")

## -- 2.5 Yeo-network data (BOLD and functional connectivity) -----------
net <- net %>%
  mutate(ID = str_sub(ID, -3, -1))
dnetworks <- net %>%
  mutate(ID = as.character(ID)) %>%
  left_join(data, by = "ID")

FC_net <- FC_net %>%
  mutate(ID = str_sub(ID, -3, -1))
FC_dnetworks <- FC_net %>%
  mutate(ID = as.character(ID)) %>%
  left_join(data, by = "ID")

# ======================================================================
# 3. Manipulation check: heart rate across conditions (Figure 2a)
# ======================================================================

hr_vars <- c(
  "C1_HR", "S1_HR", "C2_HR", "S2_HR", "C3_HR", "S3_HR",
  "C4_HR", "S4_HR", "C5_HR", "S5_HR", "C6_HR", "S6_HR"
)

# participants excluded for excessive missing HR data (reported for transparency)
data %>%
  mutate(n_missing_hr = rowSums(is.na(pick(all_of(hr_vars))))) %>%
  filter(n_missing_hr > 6) %>%
  dplyr::select(ID, n_missing_hr)

data_long_hr <- data %>%
  mutate(n_missing_hr = rowSums(is.na(pick(all_of(hr_vars))))) %>%
  filter(n_missing_hr <= 6) %>%
  rowwise() %>%
  mutate(
    resting_state     = HR_resting_state,
    control_condition = mean(c(C1_HR, C2_HR, C3_HR, C4_HR, C5_HR, C6_HR), na.rm = TRUE),
    stress_condition   = mean(c(S1_HR, S2_HR, S3_HR, S4_HR, S5_HR, S6_HR), na.rm = TRUE)
  ) %>%
  ungroup() %>%
  pivot_longer(
    cols = c(resting_state, control_condition, stress_condition),
    names_to = "Condition", values_to = "HR"
  ) %>%
  filter(!is.na(HR)) %>%
  mutate(
    Condition = factor(
      Condition,
      levels = c("resting_state", "control_condition", "stress_condition"),
      labels = c("resting\nstate", "control\ncondition", "stress\ncondition")
    )
  )

# LME: does HR differ across resting state, control, and stress conditions?
LME1 <- lmer(HR ~ Condition + cOC_use + cAge + cBMI + (1 | ID), data = data_long_hr)
anova(LME1)
summary(LME1)

emmeans_HR <- emmeans(LME1, pairwise ~ Condition)
emmeans_HR$contrasts

condition_colors <- c(
  "resting\nstate"    = "#07A0C3",
  "control\ncondition" = "#FFB800",
  "stress\ncondition"  = "#B5446E"
)

fig2a_hr <- ggplot(data_long_hr, aes(x = Condition, y = HR, fill = Condition, colour = Condition)) +
  geom_violin(trim = FALSE, alpha = 0.3, linewidth = 0.5, width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white",
               colour = "black", linewidth = 0.5, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.5, shape = 16) +
  geom_signif(
    comparisons = list(
      c("resting\nstate", "control\ncondition"),  # p < .001 -> ***
      c("resting\nstate", "stress\ncondition"),    # p < .001 -> ***
      c("control\ncondition", "stress\ncondition") # n.s.
    ),
    annotations = c("***", "***", "n.s."),
    y_position = c(160, 180, 168),
    tip_length = 0.01, textsize = 5, colour = "black"
  ) +
  scale_fill_manual(values = condition_colors) +
  scale_colour_manual(values = condition_colors) +
  scale_y_continuous(limits = c(40, 190), breaks = seq(40, 190, by = 25)) +
  labs(title = "Heart rate increases\nduring stress task", x = "", y = "Average heart rate [bpm]") +
  theme(
    text = element_text(face = "bold", size = 14),
    axis.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 13.0, hjust = 0.5),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure_2a.png", plot = fig2a_hr, height = 4.5, width = 6.5, units = "in", dpi = 600, bg = "white")

# ======================================================================
# 4. Manipulation check: subjective stress across timepoints (Figure 2b)
# ======================================================================

data_long_subj <- data %>%
  mutate(ID = row_number()) %>%
  pivot_longer(
    cols = starts_with("stress_t"),
    names_to = "Time", names_prefix = "stress_t",
    values_to = "StressRating", values_drop_na = TRUE
  ) %>%
  mutate(Time = case_when(
    Time == "1" ~ "-65",
    Time == "2" ~ "0",
    Time == "3" ~ "25",
    Time == "4" ~ "45",
    Time == "5" ~ "60",
    Time == "6" ~ "90",
    TRUE ~ Time
  )) %>%
  mutate(Time = factor(Time, levels = c("-65", "0", "25", "45", "60", "90")))

grouped_subj <- data_long_subj %>%
  group_by(Time) %>%
  dplyr::summarize(
    mean_StressRating = mean(StressRating, na.rm = TRUE),
    sd_StressRating   = sd(StressRating, na.rm = TRUE),
    se_StressRating   = sd(StressRating, na.rm = TRUE) / sqrt(n())
  )

# LME: do subjective stress ratings differ across timepoints?
LME2 <- lmer(StressRating ~ Time + cAge + cBMI + cOC_use + (1 | ID), data = data_long_subj)
anova(LME2)
summary(LME2)

emmeans_subj <- emmeans(LME2, pairwise ~ Time)
emmeans_subj$contrasts

fig2b_subj <- ggplot(grouped_subj, aes(x = Time)) +
  annotate("rect", xmin = "0", xmax = "25", ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.6) +
  geom_line(aes(y = mean_StressRating, group = 1), linewidth = 0.9, color = "black") +
  geom_errorbar(
    aes(y = mean_StressRating,
        ymin = mean_StressRating - 1.96 * se_StressRating,
        ymax = mean_StressRating + 1.96 * se_StressRating),
    width = 0.14, color = "black", linewidth = 0.7
  ) +
  geom_point(aes(y = mean_StressRating), size = 2, color = "black", shape = 16) +
  annotate("text", x = 2.5, y = 10, label = "MIST", size = 4, fontface = "bold", colour = "black") +
  annotate("segment", x = "0", xend = "25", y = 9.0, yend = 9.0, linewidth = 0.5, color = "black") +
  annotate("segment", x = "0", xend = "0", y = 8.8, yend = 9.0, linewidth = 0.5, color = "black") +
  annotate("segment", x = "25", xend = "25", y = 8.8, yend = 9.0, linewidth = 0.5, color = "black") +
  annotate("text", x = 2.5, y = 9.20, label = "***", size = 5, fontface = "bold", color = "black") +
  labs(x = "Timepoint [min]", y = "Task-induced stress rating",
       title = "Increased subjective stress ratings\nfollowing the stress task") +
  scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, by = 2),
                      expand = expansion(mult = c(0, 0.05))) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.7) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.7) +
  theme(
    text = element_text(face = "bold", size = 14),
    axis.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 13.0, hjust = 0.5),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
    plot.margin = margin(15, 20, 10, 15)
  )

figure2ab <- plot_grid(fig2a_hr, fig2b_subj, labels = c("a", "b"), label_size = 12,
                        ncol = 2, rel_widths = c(1.13, 1.13), align = "h")
ggsave("Figure 2ab.png", plot = figure2ab, height = 4, width = 7.1, units = "in", dpi = 600, bg = "white")


# ======================================================================
# 5. Stress-related BOLD responses by ROI and network (Figure 3)
# ======================================================================

## -- 5.1 Figure 3b: bilateral ROI bar plot ------------------------------

# Averages all atlas columns matching a regex pattern (bilateral ROI mean)
roi_mean <- function(data, pattern, ignore_case = TRUE) {
  selected_columns <- grep(pattern, names(data), value = TRUE, ignore.case = ignore_case)
  if (length(selected_columns) == 0) {
    stop("No atlas columns matched pattern: ", pattern)
  }
  message(pattern, " matched: ", paste(selected_columns, collapse = ", "))
  selected_data <- data[, selected_columns, drop = FALSE]
  result <- rowMeans(selected_data, na.rm = TRUE)
  result[rowSums(!is.na(selected_data)) == 0] <- NA_real_  # avoid NaN when all values missing
  result
}

roi_patterns <- c(
  "ACC"                   = "^AC\\.\\.Cingulate\\.Gyrus\\.\\.anterior\\.divis",
  "Angular gyrus"         = "AG\\.[rl]\\.\\.Angular\\.Gyrus\\.(Right|Left)",
  "OFC"                   = "FOrb\\.[rl]\\.\\.Frontal\\.Orbital\\.Cortex",
  "Amygdala"              = "^Amygdala\\.[rl]$",
  "Parahippocampal gyrus" = "PaHC\\.[rl]\\.\\.Parahippocampal\\.Gyrus"
)

roi_values <- lapply(roi_patterns, \(pattern) roi_mean(dROI, pattern)) |> as_tibble()
roi_data <- bind_cols(dROI |> select(ID), roi_values)

roi_long <- roi_data |>
  pivot_longer(cols = -ID, names_to = "ROI", values_to = "contrast_estimate") |>
  mutate(ROI = factor(ROI, levels = names(roi_patterns)))

roi_summary <- roi_long |>
  group_by(ROI) |>
  summarise(
    n = sum(!is.na(contrast_estimate)),
    mean = mean(contrast_estimate, na.rm = TRUE),
    se = sd(contrast_estimate, na.rm = TRUE) / sqrt(n),
    lower = mean - se,
    upper = mean + se,
    .groups = "drop"
  )

fig3b <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "gray50") +
  geom_col(data = roi_summary, aes(x = ROI, y = mean), width = 0.65) +
  geom_jitter(data = roi_long, aes(x = ROI, y = contrast_estimate), width = 0.10, alpha = 0.20, size = 1.4) +
  geom_errorbar(data = roi_summary, aes(x = ROI, ymin = lower, ymax = upper), width = 0.18, linewidth = 0.8) +
  labs(x = NULL, y = "Mean stress-related BOLD response", title = "BOLD responses during the stress condition") +
  theme(
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "bold", size = 16),
    axis.text.x = element_text(size = 14, angle = 30, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 15),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 13.0, hjust = 0.5),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure_3b.png", plot = fig3b, height = 6.2, width = 4.8, units = "in", dpi = 600, bg = "white")

## -- 5.2 Figure 3c: ridgeline plot of voxel-wise t-values per Yeo network ----

# Order networks by their median Stress > Control t-value (low to high)
yeo_order <- StressvsControl_tbl %>%
  filter(!is.na(Yeo), Yeo != "NA") %>%
  group_by(Yeo) %>%
  dplyr::summarize(median_StressvsControl = median(StressvsControl, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_StressvsControl) %>%
  pull(Yeo)

# same network order and medians, printed for inspection
StressvsControl_tbl %>%
  filter(!is.na(Yeo), Yeo != "NA") %>%
  group_by(Yeo) %>%
  dplyr::summarize(median_StressvsControl = median(StressvsControl, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_StressvsControl)

StressvsControl_tbl <- StressvsControl_tbl %>% mutate(Yeo = factor(Yeo, levels = yeo_order))
EMAsdpos_tbl         <- EMAsdpos_tbl %>% mutate(Yeo = factor(Yeo, levels = yeo_order))

fig3c <- StressvsControl_tbl %>%
  filter(!is.na(Yeo)) %>%
  ggplot(aes(x = StressvsControl, y = Yeo, fill = after_stat(x))) +
  stat_density_ridges(geom = "density_ridges_gradient") +
  theme_cowplot() +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_fill_gradient2(low = "deepskyblue", mid = "white", high = "firebrick",
                        midpoint = 0, space = "Lab", na.value = "grey50",
                        guide = "colorbar", aesthetics = "fill") +
  theme(
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "plain", size = 16),
    axis.text.x = element_text(face = "bold", size = 17),
    axis.text.y = element_text(face = "bold", size = 17),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  ) +
  labs(y = element_blank(), x = "t-values: Stress > Control", title = "Stress vs. control\ncondition")

ggsave("Figure_3c.png", plot = fig3c, height = 6.2, width = 5, units = "in", dpi = 600, bg = "white")

## -- 5.3 One-sample t-tests per Yeo network (BOLD, underlies Figure 3c) ----
main_effects <- dnetworks %>%
  group_by(Yeo) %>%
  group_modify(~ {
    tt <- t.test(.x$mean_contrast, mu = 0)
    tibble(mean = mean(.x$mean_contrast, na.rm = TRUE),
           t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
  }) %>%
  ungroup()
main_effects

main_effects <- main_effects %>% mutate(p_FDR = p.adjust(p, method = "BH"))
main_effects


# ======================================================================
# 6. Task-induced stress and everyday stress (Figure 4)
# ======================================================================

## -- 6.1 Figure 4a: individual EMA trajectories for high task-stress participants ---
fig4a <- function(pid, task_score, sd_value, mean_activation) {
  stats <- data |>
    filter(ID == pid) |>
    select(mean_stress_moment, sd_stress_moment, mean_activation)

  dEMA |>
    filter(ID == pid) |>
    ggplot(aes(x = run, y = stress_moment)) +
    geom_hline(yintercept = stats$mean_stress_moment, colour = "#6D1A36", linetype = "dashed", linewidth = 0.9) +
    geom_hline(yintercept = stats$mean_stress_moment + stats$sd_stress_moment, colour = "#38618C", linetype = "dotted", linewidth = 0.7) +
    geom_hline(yintercept = stats$mean_stress_moment - stats$sd_stress_moment, colour = "#38618C", linetype = "dotted", linewidth = 0.7) +
    geom_line(colour = "grey20", linewidth = 0.9, alpha = 0.8) +
    geom_point(colour = "grey20", size = 0.9, alpha = 0.6) +
    labs(
      title = sprintf("Participant %s", pid),
      subtitle = sprintf("task stress score = %d, EMA SD = %.1f,\n mean activation = %.1f", task_score, sd_value, mean_activation),
      x = "Run", y = "EMA stress rating"
    ) +
    scale_y_continuous(limits = c(1, 10), breaks = seq(1, 10, 2), expand = c(0.01, 0.1)) +
    scale_x_continuous(expand = c(0.01, 0.07), breaks = seq(0, 30, 10), limits = c(0, 30)) +
    theme_bw(base_size = 16) +
    theme(
      axis.text.x = element_text(colour = "black", size = 16, face = "bold"),
      axis.text.y = element_text(colour = "black", size = 16, face = "bold"),
      axis.title.x = element_text(colour = "black", size = 18, face = "bold"),
      axis.title.y = element_text(colour = "black", size = 18, face = "bold"),
      plot.subtitle = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = "top",
      legend.title = element_blank(),
      legend.text = element_text(face = "bold", size = 14),
      plot.title = element_text(face = "bold", size = 17, hjust = 0.5),
      plot.caption.position = "plot",
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      plot.margin = margin(15, 20, 10, 15)
    )
}

# ID, task stress score, EMA SD, mean brain activation (consensus mask)
participant_007 <- fig4a("007", 8, 2.0, 0.47)
participant_016 <- fig4a("016", 6, 1.9, 0.75)
participant_040 <- fig4a("040", 9, 3.6, 0.69)

ggsave("participant_007.png", plot = participant_007, height = 4, width = 4, units = "in", dpi = 600, bg = "white")
ggsave("participant_016.png", plot = participant_016, height = 4, width = 4, units = "in", dpi = 600, bg = "white")
ggsave("participant_040.png", plot = participant_040, height = 4, width = 4, units = "in", dpi = 600, bg = "white")

## -- 6.2 Figure 4b: higher task-induced stress -> lower EMA stress -------
LME3 <- lmer(stress_moment ~ taskStress + cMoodState + cBMI + cAge + cOC_use 
             + (1 + cMoodState | ID),  data = dEMA)
summary(LME3)

# population-level predictions across the observed task-stress range
taskstress_pred <- predict_response(
  LME3, terms = "taskStress [all]", type = "fixed", ci_level = 0.95
)

fig4b <- ggplot(taskstress_pred, aes(x = x, y = predicted)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "#E5E5E5") +
  geom_line(colour = highlight_colour, linewidth = 1.15) +
  scale_x_continuous(limits = c(0, 9), breaks = seq(0, 9, by = 2), expand = expansion(mult = c(0, 0.05))) +
  scale_y_continuous(limits = c(2, 5), breaks = seq(2, 5, by = 1), expand = expansion(mult = c(0.1, 0.05))) +
  labs(
    x = "Task-induced stress [post\u2013pre]", y = "Predicted EMA stress ratings",
    title = "Higher predicted EMA stress ratings are\n associated with lower task stress"
  ) +
  theme(
    text = element_text(face = "bold", size = 14),
    axis.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 15, hjust = 0.5),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure4b.png", plot = fig4b, height = 4.5, width = 4.6, units = "in", dpi = 600, bg = "white")

## -- 6.3 Autonomic (HR) response to task stress vs. EMA stress -----------
LME4 <- lmer(stress_moment ~ diffhr_meanMIST_resting + cMoodState + cBMI + cAge 
             + cOC_use + (1 + cMoodState | ID),  data = dEMA)
summary(LME4)

# ======================================================================
# 7. EMA stress variability and BOLD responses (Figure 5)
# ======================================================================

## -- 7.1 Mean / SD EMA stress vs. mean activation / deactivation --------
# average EMA stress vs. mean activation in the consensus mask (not significant)
LM5 <- lm(mean_stress_moment ~ mean_activation + cAge + cBMI + cOC_use, data = data)
summary(LM5)

# average of EMA stress vs. mean deactivation in the consensus mask (not significant)
LM6 <- lm(mean_stress_moment ~ mean_deactivation + cAge + cBMI + cOC_use, data = data)
summary(LM6)

cor.test(data$mean_stress_moment, data$mean_activation)   # not significant
cor.test(data$mean_stress_moment, data$mean_deactivation) # not significant

# SD of EMA stress vs. mean activation in the consensus mask (main effect, Figure 5b)
LM7 <- lm(sd_stress_moment ~ mean_activation + cAge + cBMI + cOC_use, data = data)
summary(LM7)

# SD of EMA stress vs. mean deactivation in the consensus mask (not significant)
LM8 <- lm(sd_stress_moment ~ mean_deactivation + cAge + cBMI + cOC_use, data = data)
summary(LM8)

cor.test(data$sd_stress_moment, data$mean_activation)   # significant
cor.test(data$sd_stress_moment, data$mean_deactivation) # not significant
  
## -- 7.2 Figure 5b: mean activation vs. SD of EMA stress ----------------
fig5b <- ggplot(data, aes(x = mean_activation, y = sd_stress_moment)) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.4, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, colour = highlight_colour, alpha = 0.25) +
  scale_y_continuous(limits = c(0, 4), breaks = seq(0, 4, by = 1), expand = c(0, 0.1)) +
  scale_x_continuous(limits = c(-0.25, 1), breaks = seq(-0.25, 1, by = 0.25), expand = c(0.0, 0.01)) +
  labs(
    x = "Mean stress-related activation", y = "EMA stress variability (SD)",
    title = "Higher brain activation is\n linked to greater EMA stress variability"
  ) +
  theme(
    text = element_text(face = "bold", size = 14),
    axis.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 15, hjust = 0.5),
    plot.title.position = "plot",
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure5b.png", plot = fig5b, height = 4.8, width = 4.2, units = "in", dpi = 600, bg = "white")


## -- 7.3 Figure 5c: ridgeline plot of the EMA-SD effect per Yeo network ------
fig5c <- EMAsdpos_tbl %>%
  filter(!is.na(Yeo)) %>%
  ggplot(aes(x = EMAsdpos, y = Yeo, fill = after_stat(x))) +
  stat_density_ridges(geom = "density_ridges_gradient") +
  theme_cowplot() +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_fill_gradient2(low = "darkgreen", mid = "white", high = "darkorange",
                        midpoint = 0, space = "Lab", na.value = "grey50",
                        guide = "colorbar", aesthetics = "fill") +
  theme(
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "plain", size = 16),
    axis.text.x = element_text(face = "bold", size = 17),
    axis.text.y = element_text(face = "bold", size = 17),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  ) +
  labs(y = element_blank(), x = "t-values: positive EMA stress-SD effect")

ggsave("Figure_5c.png", plot = fig5c, width = 6.7, height = 6, units = "in", dpi = 600, bg = "white")

## -- 7.4 Per-network regressions: BOLD ~ mean/SD EMA stress (Figure 5c) ------
EMA_results <- dnetworks %>%
  group_by(Yeo) %>%
  group_modify(~ {
    m <- lm(mean_contrast ~ mean_stress_moment + sd_stress_moment + cAge + cBMI + cOC_use, data = .x)
    coefs <- summary(m)$coefficients
    tibble(
      n = nobs(m),
      b = coefs["sd_stress_moment", "Estimate"],
      SE = coefs["sd_stress_moment", "Std. Error"],
      t = coefs["sd_stress_moment", "t value"],
      p = coefs["sd_stress_moment", "Pr(>|t|)"]
    )
  }) %>%
  ungroup() %>%
  mutate(p_FDR = p.adjust(p, method = "BH"))

EMA_results

# ======================================================================
# 8. EMA stress and functional connectivity (Figure 6)
# ======================================================================

## -- 8.1 Figure 6c: ridgeline plot, FC stress vs. control per Yeo network ---
yeo_order_FC <- FC_StressvsControl_tbl %>%
  filter(!is.na(Yeo), Yeo != "NA") %>%
  group_by(Yeo) %>%
  dplyr::summarize(median_FC_StressvsControl = median(FCstressvsControl, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_FC_StressvsControl) %>%
  pull(Yeo)

FC_StressvsControl_tbl <- FC_StressvsControl_tbl %>% mutate(Yeo = factor(Yeo, levels = yeo_order_FC))
FC_EMAsdpos_tbl         <- FC_EMAsdpos_tbl %>% mutate(Yeo = factor(Yeo, levels = yeo_order_FC))

fig6c <- FC_StressvsControl_tbl %>%
  filter(!is.na(Yeo)) %>%
  ggplot(aes(x = FCstressvsControl, y = Yeo, fill = after_stat(x))) +
  stat_density_ridges(geom = "density_ridges_gradient") +
  theme_cowplot() +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_fill_gradient2(low = "deepskyblue", mid = "white", high = "firebrick",
                        midpoint = 0, space = "Lab", na.value = "grey50",
                        guide = "colorbar", aesthetics = "fill") +
  theme(
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "plain", size = 16),
    axis.text.x = element_text(face = "bold", size = 17),
    axis.text.y = element_text(face = "bold", size = 17),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  ) +
  labs(y = element_blank(), x = "t-values: Stress > Control")

ggsave("Figure 6c.png", plot = fig6c, width = 6.7, height = 6, dpi = 600, bg = "white")

## -- 8.2 One-sample t-tests per Yeo network (functional connectivity) ------
FC_main_effects <- FC_dnetworks %>%
  group_by(Yeo) %>%
  group_modify(~ {
    tt <- t.test(.x$mean_contrast, mu = 0)
    tibble(mean = mean(.x$mean_contrast, na.rm = TRUE),
           t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
  }) %>%
  ungroup()
FC_main_effects

FC_main_effects <- FC_main_effects %>% mutate(p_FDR = p.adjust(p, method = "BH"))
FC_main_effects

## -- 8.3 Figure 6d: ridgeline plot of the FC EMA-SD effect per Yeo network --
fig6d <- FC_EMAsdpos_tbl %>%
  filter(!is.na(Yeo)) %>%
  ggplot(aes(x = FCEMAsdpos, y = Yeo, fill = after_stat(x))) +
  stat_density_ridges(geom = "density_ridges_gradient") +
  theme_cowplot() +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  scale_fill_gradient2(low = "darkgreen", mid = "white", high = "darkorange",
                        midpoint = 0, space = "Lab", na.value = "grey50",
                        guide = "colorbar", aesthetics = "fill") +
  theme(
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "plain", size = 16),
    axis.text.x = element_text(face = "bold", size = 17),
    axis.text.y = element_text(face = "bold", size = 17),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  ) +
  labs(y = element_blank(), x = "t-values: positive EMA stress-SD effect")

ggsave("Figure 6d.png", plot = fig6d, width = 6.7, height = 6, dpi = 600, bg = "white")

## -- 8.4 Per-network regressions: FC ~ mean/SD EMA stress (Figure 6d) -------
FC_EMA_results <- FC_dnetworks %>%
  group_by(Yeo) %>%
  group_modify(~ {
    m <- lm(mean_contrast ~ mean_stress_moment + sd_stress_moment + cAge + cBMI + cOC_use, data = .x)
    coefs <- summary(m)$coefficients
    tibble(
      n = nobs(m),
      b = coefs["sd_stress_moment", "Estimate"],
      SE = coefs["sd_stress_moment", "Std. Error"],
      t = coefs["sd_stress_moment", "t value"],
      p = coefs["sd_stress_moment", "Pr(>|t|)"]
    )
  }) %>%
  ungroup() %>%
  mutate(p_FDR = p.adjust(p, method = "BH"))

FC_EMA_results

# ======================================================================
# 9. Sensitivity analysis: OC group comparisons
# ======================================================================

data$OC_group <- factor(data$OC_group)
data$OC_group <- relevel(data$OC_group, ref = "3")

LM9 <- lm(sd_stress_moment ~ OC_group + cAge + cBMI, data = data)
anova(LM9)

LM10 <- lm(mean_stress_moment ~ OC_group + cAge + cBMI, data = data)
anova(LM10)

emmeans(LM9, pairwise ~ OC_group, adjust = "tukey")
emmeans(LM10, pairwise ~ OC_group, adjust = "tukey")

# ======================================================================
# 10. Supplement Materials: Additional analyses and figures
# ======================================================================

# ======================================================================
# Cortisol associations (Figure S1)
# ======================================================================

# Higher fasting cortisol is associated with higher mean HR during the task
cor.test(data$cortisol, data$HR_MIST_mean)

cor.test(data$cortisol, data$HR_MIST_mean) # significant
cor.test(data$cortisol, data$HR_resting_state) # not significant
cor.test(data$cortisol, data$taskStress) # not significant
cor.test(data$cortisol, data$sd_stress_moment) # not significant
cor.test(data$cortisol, data$mean_stress_moment) # not significant


figS1 <- ggplot(data, aes(x = HR_MIST_mean, y = cortisol)) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.4, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, colour = highlight_colour, alpha = 0.25) +
  scale_x_continuous(breaks = seq(50, 150, by = 25), limits = c(50, 150), expand = c(0.07, 0)) +
  scale_y_continuous(breaks = seq(250, 1500, by = 250), limits = c(250, 1500), expand = c(0.07, 0)) +
  labs(
    x = "Mean HR during the task [bpm]",
    y = "Baseline cortisol levels [nmol/L]",
    title = "Higher baseline cortisol is associated\n with higher HR during the task"
  ) +
  theme(
    text = element_text(face = "bold", size = 14),
    axis.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 16, hjust = 0.5),
    plot.title.position = "plot",
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure_S1.png", plot = figS1, height = 4.7, width = 4.5, units = "in", dpi = 600, bg = "white")

# ======================================================================
# EMA stress ratings: descriptives and example trajectories (Figure S2)
# ======================================================================

## -- Figure S2a: example participants (low / medium / high SD) -----
sd_ref <- data |>
  select(ID, sd_stress_moment, mean_stress_moment) |>
  filter(!is.na(sd_stress_moment))

target_q <- quantile(sd_ref$sd_stress_moment, probs = c(0.1, 0.5, 0.9))

pick_id <- function(target) {
  sd_ref$ID[which.min(abs(sd_ref$sd_stress_moment - target))]
}

# selected participants illustrating low/medium/high EMA stress variability
example_ids <- tibble(
  group = factor(c("Low variability", "Medium variability", "High variability"),
                 levels = c("Low variability", "Medium variability", "High variability")),
  ID = c("006", "069", "055")
) |>
  left_join(sd_ref, by = "ID") |>
  mutate(facet_label = sprintf("%s\n(SD = %.1f)", group, sd_stress_moment)) |>
  arrange(group)

print(example_ids)

plot_data_examples <- dEMA |>
  mutate(ID = as.character(ID)) |>
  filter(ID %in% example_ids$ID) |>
  select(ID, run, stress_moment) |>
  filter(!is.na(stress_moment)) |>
  left_join(example_ids, by = "ID") |>
  mutate(facet_label = factor(facet_label, levels = example_ids$facet_label)) |>
  mutate(
    sd_upper = mean_stress_moment + sd_stress_moment,
    sd_lower = mean_stress_moment - sd_stress_moment
  )

figS2a <- ggplot(plot_data_examples, aes(x = run, y = stress_moment)) +
  geom_hline(aes(yintercept = mean_stress_moment), linetype = "dashed", colour = "#6D1A36", linewidth = 0.9) +
  geom_hline(aes(yintercept = mean_stress_moment - sd_stress_moment), linetype = "dotted", colour = "#38618C", linewidth = 0.6) +
  geom_hline(aes(yintercept = mean_stress_moment + sd_stress_moment), linetype = "dotted", colour = "#38618C", linewidth = 0.6) +
  geom_line(colour = "grey20", linewidth = 1, alpha = 0.8) +
  geom_point(colour = "grey20", size = 1, alpha = 0.4) +
  facet_wrap(~facet_label, nrow = 1) +
  scale_y_continuous(limits = c(1, 10), breaks = seq(1, 10, 2), expand = c(0.01, 0.1)) +
  scale_x_continuous(expand = c(0.01, 0.7), breaks = seq(0, 30, 10), limits = c(0, 30)) +
  labs(title = "Example EMA stress ratings", x = "Runs", y = "EMA stress rating") +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x = element_text(colour = "black", size = 14, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 14, face = "bold"),
    axis.title.x = element_text(colour = "black", size = 17, face = "bold"),
    axis.title.y = element_text(colour = "black", size = 17, face = "bold"),
    plot.title = element_text(face = "bold", size = 17, hjust = 0.5),
    plot.caption.position = "plot",
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  )

ggsave("Figure_S2a.png", plot = figS2a, height = 4.5, width = 7.5, units = "in", dpi = 600, bg = "white")

## -- Figure S2b: raincloud plot of mean/SD EMA stress ----------------
raincloud_long <- data |>
  select(ID, mean_stress_moment, sd_stress_moment) |>
  pivot_longer(-ID, names_to = "statistic", values_to = "value") |>
  mutate(statistic = recode(statistic, mean_stress_moment = "Mean", sd_stress_moment = "SD"))

cb_palette <- c("Mean" = "#6D1A36", "SD" = "#38618C")

figS2b <- ggplot(raincloud_long, aes(x = statistic, y = value, fill = statistic)) +
  stat_halfeye(adjust = 0.5, width = 0.8, justification = -0.2, .width = 0, point_colour = NA, alpha = 0.6) +
  geom_boxplot(aes(color = statistic), width = 0.18, outlier.shape = NA, alpha = 0.3, linewidth = 1.2) +
  geom_jitter(aes(color = statistic), width = 0.08, alpha = 0.3, size = 1.2) +
  scale_fill_manual(values = cb_palette) +
  scale_colour_manual(values = cb_palette) +
  scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, 2), expand = c(0.0, 0.01)) +
  labs(x = NULL, y = "EMA stress rating", title = "Distribution of EMA stress ratings\n across participants") +
  theme(
    text = element_text(face = "bold", size = 20),
    axis.text = element_text(face = "bold", size = 18),
    axis.text.x = element_text(size = 17),
    axis.title.y = element_text(size = 19),
    plot.title = element_text(face = "bold", size = 17, hjust = 0.5),
    plot.title.position = "plot",
    legend.position = "none",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure_S2b.png", plot = figS2b, height = 4, width = 4, units = "in", dpi = 600, bg = "white")

## -- Figure S2c: mean/SD EMA stress by OC group ----------------------
dEMA_group <- dEMA |>
  mutate(ID = as.character(ID)) |>
  filter(!is.na(stress_moment)) |>
  mutate(OC_group = factor(OC_group, levels = c(1, 2, 3), labels = c("Starter", "Stopper", "Long-term")))

id_group_map <- dEMA_group |> distinct(ID, OC_group)

raincloud_group_long <- data |>
  select(ID, mean_stress_moment, sd_stress_moment) |>
  mutate(ID = as.character(ID)) |>
  left_join(id_group_map, by = "ID") |>
  filter(!is.na(OC_group)) |>
  pivot_longer(cols = c(mean_stress_moment, sd_stress_moment), names_to = "statistic", values_to = "value") |>
  mutate(statistic = recode(statistic, mean_stress_moment = "Mean", sd_stress_moment = "SD"))

group_palette <- c("Starter" = "#E15A97", "Stopper" = "#07A0C3", "Long-term" = "#0A2463")

figS2c_mean_box <- ggplot(filter(raincloud_group_long, statistic == "Mean"),
                          aes(x = OC_group, y = value, fill = OC_group)) +
  stat_halfeye(adjust = 0.5, width = 0.8, justification = -0.2, .width = 0, point_colour = NA, alpha = 0.6) +
  geom_boxplot(aes(color = OC_group), width = 0.18, outlier.shape = NA, alpha = 0.3, linewidth = 0.8) +
  geom_jitter(aes(color = OC_group), width = 0.08, alpha = 0.3, size = 1.2) +
  scale_fill_manual(values = group_palette) +
  scale_colour_manual(values = group_palette) +
  scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, 2), expand = c(0, 0.01)) +
  labs(x = NULL, y = "EMA stress rating", title = "Mean") +
  theme(text = element_text(face = "bold", size = 20),
        axis.text = element_text(face = "bold", size = 18),
        axis.text.x = element_text(size = 15, angle = 20, hjust = 1),
        axis.title.y = element_text(size = 19),
        plot.title = element_text(size = 18, hjust = 0.5),
        legend.position = "none")

figS2c_sd_box <- figS2c_mean_box %+%
  filter(raincloud_group_long, statistic == "SD") +
  labs(title = "SD") +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank())

figS2c_mean_box <- figS2c_mean_box +
  geom_signif(
    xmin = c(1, 2.03, 1), xmax = c(1.93, 3, 3),
    annotations = c("n.s.", "n.s.", "n.s."),
    y_position = c(7, 7, 7.6), tip_length = 0.02, textsize = 4, fontface = "bold"
  )

figS2c_sd_box <- figS2c_sd_box +
  geom_signif(
    xmin = c(1, 2.03, 1), xmax = c(1.93, 3, 3),
    annotations = c("n.s.", "n.s.", "n.s."),
    y_position = c(4, 4, 4.6), tip_length = 0.02, textsize = 4, fontface = "bold"
  )

figS2c <- figS2c_mean_box + figS2c_sd_box
figS2c

ggsave("FigureS2c.png", plot = figS2c, height = 4, width = 5, units = "in", dpi = 600, bg = "white")

# ======================================================================
# EMA stress variability and bilateral caudate response (Figure S3)
# ======================================================================
## -- Figure S3: bilateral caudate response vs. EMA stress variability ----
dROI <- dROI %>%
  mutate(caudate_bilateral = rowMeans(across(c(Caudate.r, Caudate.l)), na.rm = FALSE))

# correlation between EMA stress variability and bilateral caudate response
cor.test(dROI$sd_stress_moment, dROI$caudate_bilateral, method = "pearson")

figS3 <- ggplot(dROI, aes(x = sd_stress_moment, y = caudate_bilateral)) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.4, shape = 16) +
  geom_smooth(method = "lm", se = TRUE, colour = highlight_colour, alpha = 0.25) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(
    x = "EMA stress variability (SD)", y = "Bilateral caudate [Stress > Control]",
    title = "EMA stress variability and \nbilateral caudate response"
  ) +
  theme(
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "bold", size = 18),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "none",
    plot.margin = margin(15, 20, 10, 15)
  )

ggsave("Figure S3.png", plot = figS3, height = 5, width = 4.5, units = "in", dpi = 600, bg = "white")

