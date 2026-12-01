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
library(gtsummary)

theme_set(theme_cowplot(font_size = 12))

# Shared colour used across several scatterplots
highlight_colour <- "#0072B2"

# ======================================================================
# 1. Load data (change path to /Data)
# ======================================================================

data   <- read_excel("stress_EMA_S1.xlsx")            # main session-level data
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


# merge mean activation / deactivation (consensus-mask fMRI summaries) into `data`
data <- data %>%
  left_join(dfMRI, by = "ID")

## -- 2.2 EMA data (`dEMA`) ---------------------------------------------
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

# add OC_group and Corol to dEMA for later analyses
dEMA <- dEMA %>%
  left_join(data %>% select(ID, cortisol, OC_group), by = "ID")

# grand-mean center cortisol for later analyses
dEMA$cCortisol <- dEMA$cortisol - mean(dEMA$cortisol, na.rm = TRUE)

## -- 2.3 ROI data (`dROI`) ----------------------------------------------
dROI <- dROI %>%
  mutate(ID = substr(as.character(ID), 2, 4)) %>%
  left_join(data %>% dplyr::select(ID, cAge, cBMI, cOC_use, sd_stress_moment), by = "ID")

## -- 2.4 Yeo-network data (BOLD and functional connectivity) -----------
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
# 3. Sample description
# ======================================================================
# mean and SD for Age, BMI, cognitive performance for the whole sample
data %>%
  summarise(
    n = n(),
    Age_mean = mean(age_s1, na.rm = TRUE),
    Age_sd = sd(age_s1, na.rm = TRUE),
    Age_min = min(age_s1, na.rm = TRUE),  # Minimum age
    Age_max = max(age_s1, na.rm = TRUE),  # Maximum age
    TMT_A_mean = mean(TMT_A, na.rm = TRUE),
    TMT_A_sd = sd(TMT_A, na.rm = TRUE),
    TMT_B_mean = mean(TMT_B, na.rm = TRUE),
    TMT_B_sd = sd(TMT_B, na.rm = TRUE),
    WST_mean = mean(WST, na.rm = TRUE),
    WST_sd = sd(WST, na.rm = TRUE),
    BMI_mean = mean(BMI, na.rm = TRUE),
    BMI_sd = sd(BMI, na.rm = TRUE),
    BMI_min = min(BMI, na.rm = TRUE),  # Minimum BMI
    BMI_max = max(BMI, na.rm = TRUE)   # Maximum BMI
  )
# how many in which group (0 = non OC use, 1 = OC use)
data %>%
  group_by(OC_use) %>%
  summarise(n = n())

# mean time & SD for timepoint of MRI measurement (at what time we did the sessions)
data %>%
  mutate(time_sec = hour(date_mri)*3600 +
           minute(date_mri)*60 +
           second(date_mri)) %>%
  summarise(
    mean_time = hms::as_hms(round(mean(time_sec, na.rm = TRUE))),
    sd_minutes = round(sd(time_sec, na.rm = TRUE)/60, 1)
  )

## -- EMA Compliance --------------------------------
compliance <- dEMA %>%
  group_by(ID) %>%
  summarise(
    n_completed = n(),
    compliance_prop = n_completed / 30,
    compliance_pct = compliance_prop * 100
  )

compliance %>%
  summarise(
    n_participants = n(),
    mean_completed = mean(n_completed),
    sd_completed = sd(n_completed),
    median_completed = median(n_completed),
    min_completed = min(n_completed),
    max_completed = max(n_completed),
    mean_compliance = mean(compliance_pct),
    sd_compliance = sd(compliance_pct),
    median_compliance = median(compliance_pct),
    IQR_compliance = IQR(compliance_pct),
    min_compliance = min(compliance_pct),
    max_compliance = max(compliance_pct)
  )


# ======================================================================
# 4.1 Manipulation check: subjective stress across timepoints (Figure 2a)
# ======================================================================
# Create a long format of the subjective stress data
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

# Calculate mean, SD, and SE of subjective stress ratings for each timepoint
grouped_subj <- data_long_subj %>%
  group_by(Time) %>%
  dplyr::summarize(
    mean_StressRating = mean(StressRating, na.rm = TRUE),
    sd_StressRating   = sd(StressRating, na.rm = TRUE),
    se_StressRating   = sd(StressRating, na.rm = TRUE) / sqrt(n())
  )

# LME: do subjective stress ratings differ across timepoints?
LME1 <- lmer(StressRating ~ Time + cAge + cBMI + cOC_use + (1 | ID), data = data_long_subj)
anova(LME1)
summary(LME1)

emmeans_subj <- emmeans(LME1, pairwise ~ Time)
emmeans_subj$contrasts

# Figure 2a - Plot subjective stress ratings across timepoints
fig2a_subj <- ggplot(grouped_subj, aes(x = Time)) +
  geom_line(data = data_long_subj, aes(x = Time, y = StressRating, group = ID), colour = "grey60", linewidth = 0.35, alpha = 0.25
  ) +
 # geom_point(data = data_long_subj, aes(x = Time, y = StressRating), colour = "grey60", size = 0.7, alpha = 0.25
#  ) +
  annotate("rect", xmin = "0", xmax = "25", ymin = -Inf, ymax = Inf, fill = "grey90", alpha = 0.6) +
  geom_line(aes(y = mean_StressRating, group = 1), linewidth = 0.9, color = "black") +
  geom_errorbar(
    aes(y = mean_StressRating,
        ymin = mean_StressRating - 1.96 * se_StressRating,
        ymax = mean_StressRating + 1.96 * se_StressRating),
    width = 0.14, color = "black", linewidth = 0.7
  ) +
  geom_point(aes(y = mean_StressRating), size = 1.5, color = "black", shape = 16) +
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
    axis.title.x = element_text(size = 14),
    strip.text.x = element_text(margin = margin(0.15, 0, 0.15, 0, "cm")),
    plot.title = element_text(size = 13.0, hjust = 0.5),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    legend.position = "",
  )
# ======================================================================
# 4.2 Task-induced stress ratings: correlations
# ======================================================================

# SD across the six subjective stress ratings per participant
stress_cols <- paste0("stress_t", 1:6)
data$taskStress_SD <- apply(data[, stress_cols], 1, sd, na.rm = TRUE)

# correlation with the acute stress increase (post minus pre MIST)
cor.test(data$taskStress_SD, data$taskStress)

# mean across the six subjective stress ratings per participant
stress_cols <- paste0("stress_t", 1:6)
data$taskStress_mean <- rowMeans(data[, stress_cols], na.rm = TRUE)

# correlations with the task-induced stress increase
cor.test(data$taskStress_mean, data$taskStress)

# ======================================================================
# 4.3 Manipulation check: heart rate across conditions (Figure 2b)
# ======================================================================
# Heart rate variables
hr_vars <- c(
  "C1_HR", "S1_HR", "C2_HR", "S2_HR", "C3_HR", "S3_HR",
  "C4_HR", "S4_HR", "C5_HR", "S5_HR", "C6_HR", "S6_HR"
)

# participants excluded for excessive missing HR data
hr_long <- data %>%
  filter(rowSums(is.na(pick(all_of(hr_vars)))) <= 6) %>%   
  pivot_longer(
    cols = all_of(hr_vars),
    names_to = c("condition", "block"),
    names_pattern = "^([CS])([1-6])_HR$",
    values_to = "HR"
  ) %>%
  mutate(
    block     = as.integer(block),
    condition = factor(condition, levels = c("C", "S")),
    order     = 2 * (block - 1) + if_else(condition == "S", 2L, 1L)
  )

hr_summary <- hr_long %>%
  group_by(order, condition) %>%
  summarise(
    mean_HR = mean(HR, na.rm = TRUE),
    SE      = sd(HR, na.rm = TRUE) / sqrt(sum(!is.na(HR))),
    .groups = "drop"
  )

# Figure 2b - Plot HR across the task
fig2b_hr <- ggplot(hr_summary, aes(x = order, y = mean_HR)) +
  geom_vline(xintercept = c(4.5, 8.5, 12.5), linetype = "dashed", color = "grey60") +
  # individual participant data points
  geom_point(
    data = hr_long, aes(x = order, y = HR, shape = condition),
    inherit.aes = FALSE, colour = "grey60", size = 1, alpha = 0.35,
    position = position_jitter(width = 0.15, height = 0, seed = 1),
    show.legend = FALSE, na.rm = TRUE
  ) +
  annotate("text", x = c(2.5, 6.5, 10.5), y = Inf,
           label = c("Run 1", "Run 2", "Run 3"), vjust = 1.5, size = 4, fontface = "bold") +
  # group means
  geom_line() +
  geom_point(aes(shape = condition), size = 2.5) +
  geom_errorbar(aes(ymin = mean_HR - SE, ymax = mean_HR + SE), width = 0.15) +
  scale_shape_manual(
    name   = "Condition",
    values = c("C" = 16, "S" = 17),
    labels = c("C" = "Control", "S" = "Stress")
  ) +
  scale_x_continuous(breaks = 1:12) +
  coord_cartesian(ylim = c(80, 95)) +  
  labs(
    title = "Heart rate was higher during\nstress than control blocks",
    x = "Block", y = "Average heart rate [bpm]"
  ) +
  theme(
    text         = element_text(face = "bold", size = 14),
    axis.text    = element_text(face = "bold", size = 14),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    legend.text  = element_text(size = 12),
    legend.title = element_text(size = 12),
    axis.line    = element_line(colour = "black"),
    axis.ticks   = element_line(colour = "black"),
    plot.title   = element_text(size = 13.0, hjust = 0.5)
  )

figure2ab <- plot_grid(fig2a_subj, fig2b_hr, labels = c("a", "b"), label_size = 12,
                       ncol = 2, rel_widths = c(1.11, 1.15), align = "h")

ggsave("Figure 2ab.png", plot = figure2ab, height = 4.5, width = 8.5, units = "in", dpi = 300, bg = "white")

# ---- Model: HR ~ Condition x Block -----------------------------------------

hr_long_blocks <- data %>%
  # Exclude participants with more than 6 missing HR values (of 12)
  mutate(n_missing_hr = rowSums(is.na(pick(all_of(hr_vars))))) %>%
  filter(n_missing_hr <= 6) %>%
  pivot_longer(
    cols = all_of(hr_vars),
    names_to = c("Condition", "Block"),
    names_pattern = "^([CS])([1-6])_HR$",
    values_to = "HR"
  ) %>%
  filter(!is.na(HR)) %>%
  mutate(
    # Block as numeric predictor, centered (mean of 1:6 = 3.5)
    cBlock = as.numeric(Block) - 3.5,
    # Condition effect-coded: control = -0.5, stress = +0.5
    cCondition = if_else(Condition == "S", 0.5, -0.5)
  )

LME2 <- lmer(HR ~ cCondition * cBlock + cOC_use + cAge + cBMI + (1 + cBlock + cCondition | ID),
               data = hr_long_blocks)
anova(LME2)
summary(LME2)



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

# individual data points adjusted for Figure 4b
b <- fixef(LME3)

adj_points <- dEMA %>%
  drop_na(stress_moment, taskStress, cMoodState,
          cBMI, cAge, cOC_use) %>%
  mutate(
    adjusted_stress = stress_moment -
      b["cMoodState"] * cMoodState -
      b["cBMI"] * cBMI -
      b["cAge"] * cAge -
      b["cOC_use"] * cOC_use
  ) %>%
  group_by(ID) %>%
  summarise(
    taskStress = first(taskStress),
    adj_ema_stress = mean(adjusted_stress),
    .groups = "drop"
  )

# Figure 4b: task-induced stress vs. EMA stress
fig4b <- ggplot(taskstress_pred, aes(x = x, y = predicted)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "#E5E5E5") +
  geom_line(colour = highlight_colour, linewidth = 1.15) +
  geom_jitter(
    data = adj_points,
    aes(x = taskStress, y = adj_ema_stress),
    inherit.aes = FALSE,
    width = 0.12, height = 0,
    size = 1.8, alpha = 0.5, colour = "grey40"
  ) +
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
# Heart Rate with individual data points (Figure S1)
# ======================================================================
# same sample as the LME (<= 6 missing blocks); NA rows removed so lines connect
hr_long_plot <- hr_long %>%
  filter(!is.na(HR))

# plot HR with individual lines per participant (N=55)
figS1 <- ggplot(hr_summary, aes(x = order, y = mean_HR)) +
  geom_vline(xintercept = c(4.5, 8.5, 12.5), linetype = "dashed", color = "grey60") +
  # individual participant lines (same participants as in the LME)
  geom_line(
    data = hr_long_plot, aes(x = order, y = HR, group = ID),
    inherit.aes = FALSE, colour = "grey60", linewidth = 0.35, alpha = 0.25
  ) +
  annotate("text", x = c(2.5, 6.5, 10.5), y = Inf,
           label = c("Run 1", "Run 2", "Run 3"), vjust = 1.5, size = 4, fontface = "bold") +
  # group means
  geom_line() +
  geom_point(aes(shape = condition), size = 2.5) +
  geom_errorbar(aes(ymin = mean_HR - SE, ymax = mean_HR + SE), width = 0.15) +
  scale_shape_manual(
    name   = "Condition",
    values = c("C" = 16, "S" = 17),
    labels = c("C" = "Control", "S" = "Stress")
  ) +
  scale_x_continuous(breaks = 1:12) +
  labs(
    title = "Heart rate was higher during\nstress than control blocks",
    x = "Block", y = "Average heart rate [bpm]"
  ) +
  theme(
    text         = element_text(face = "bold", size = 14),
    axis.text    = element_text(face = "bold", size = 14),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    legend.text  = element_text(size = 12),
    legend.title = element_text(size = 12),
    axis.line    = element_line(colour = "black"),
    axis.ticks   = element_line(colour = "black"),
    plot.title   = element_text(size = 13.0, hjust = 0.5)
  )

ggsave("Figure_S1.png", plot = figS1, height = 4.7, width = 6.5, units = "in", dpi = 300, bg = "white")

# ======================================================================
# Cortisol associations (Figure S2)
# ======================================================================

# Higher fasting cortisol is associated with higher mean HR during the task
cor.test(data$cortisol, data$HR_MIST_mean)

cor.test(data$cortisol, data$HR_MIST_mean) # significant
cor.test(data$cortisol, data$HR_resting_state) # not significant
cor.test(data$cortisol, data$taskStress) # not significant
cor.test(data$cortisol, data$sd_stress_moment) # not significant
cor.test(data$cortisol, data$mean_stress_moment) # not significant


figS2 <- ggplot(data, aes(x = HR_MIST_mean, y = cortisol)) +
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

ggsave("Figure_S2.png", plot = figS2, height = 4.7, width = 4.5, units = "in", dpi = 300, bg = "white")

# ======================================================================
# EMA stress ratings: descriptives and example trajectories (Figure S3)
# ======================================================================

## -- Figure S3a: example participants (low / medium / high SD) -----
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

figS3a <- ggplot(plot_data_examples, aes(x = run, y = stress_moment)) +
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

ggsave("Figure_S3a.png", plot = figS3a, height = 4.5, width = 7.5, units = "in", dpi = 300, bg = "white")


## -- Correlation between mean and SD EMA stress  ----------------
cor.test(data$mean_stress_moment,
         data$sd_stress_moment,
         method = "pearson")
## -- mean and sd EMA stress across participants  ----------------
data |>
  select(ID, mean_stress_moment, sd_stress_moment) |>
  summarise(
    mean_mean = mean(mean_stress_moment, na.rm = TRUE),
    sd_mean = sd(mean_stress_moment, na.rm = TRUE),
    mean_sd = mean(sd_stress_moment, na.rm = TRUE),
    sd_sd = sd(sd_stress_moment, na.rm = TRUE)
  )

## -- Figure S3b: raincloud plot of mean/SD EMA stress ----------------
raincloud_long <- data |>
  select(ID, mean_stress_moment, sd_stress_moment) |>
  pivot_longer(-ID, names_to = "statistic", values_to = "value") |>
  mutate(statistic = recode(statistic, mean_stress_moment = "Mean", sd_stress_moment = "SD"))

cb_palette <- c("Mean" = "#6D1A36", "SD" = "#38618C")

figS3b <- ggplot(raincloud_long, aes(x = statistic, y = value, fill = statistic)) +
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

ggsave("Figure_S3b.png", plot = figS3b, height = 4, width = 4, units = "in", dpi = 300, bg = "white")

## -- Figure S3c: mean/SD EMA stress by OC group ----------------------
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

figS3c_mean_box <- ggplot(filter(raincloud_group_long, statistic == "Mean"),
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

figS3c_sd_box <- figS3c_mean_box %+%
  filter(raincloud_group_long, statistic == "SD") +
  labs(title = "SD") +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank())

figS3c_mean_box <- figS3c_mean_box +
  geom_signif(
    xmin = c(1, 2.03, 1), xmax = c(1.93, 3, 3),
    annotations = c("n.s.", "n.s.", "n.s."),
    y_position = c(7, 7, 7.6), tip_length = 0.02, textsize = 4, fontface = "bold"
  )

figS3c_sd_box <- figS3c_sd_box +
  geom_signif(
    xmin = c(1, 2.03, 1), xmax = c(1.93, 3, 3),
    annotations = c("n.s.", "n.s.", "n.s."),
    y_position = c(4, 4, 4.6), tip_length = 0.02, textsize = 4, fontface = "bold"
  )

figS3c <- figS3c_mean_box + figS3c_sd_box
figS3c

ggsave("FigureS3c.png", plot = figS3c, height = 4, width = 5, units = "in", dpi = 300, bg = "white")

# ======================================================================
# EMA stress variability and bilateral caudate response (Figure S4)
# ======================================================================
## -- Figure S4: bilateral caudate response vs. EMA stress variability ----
dROI <- dROI %>%
  mutate(caudate_bilateral = rowMeans(across(c(Caudate.r, Caudate.l)), na.rm = FALSE))

# correlation between EMA stress variability and bilateral caudate response
cor.test(dROI$sd_stress_moment, dROI$caudate_bilateral, method = "pearson")

figS4 <- ggplot(dROI, aes(x = sd_stress_moment, y = caudate_bilateral)) +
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
ggsave("Figure S4.png", plot = figS4, height = 5, width = 4.5, units = "in", dpi = 300, bg = "white")

# ======================================================================
# Supplementary table comparing the three OC groups (Table S5)
# ======================================================================
## -- Table S5: comparison OC groups ----
table_S5 <- data %>%
  mutate(OC_group = factor(OC_group)) %>%
  select(OC_group, age_s1, BMI, WST, TMT_A, TMT_B, BDI_sum,
         response_count) %>%
  tbl_summary(
    by = OC_group,
    statistic = all_continuous() ~ "{mean} ({sd})",
    digits = all_continuous() ~ 1,
    label = list(BDI_sum ~ "BDI-II sum score"),
    missing = "no"
  ) %>%
  add_p(
    test = all_continuous() ~ "oneway.test",
    pvalue_fun = label_style_pvalue(digits = 3)
  ) %>%
  add_overall() %>%
  bold_labels()

table_S5
