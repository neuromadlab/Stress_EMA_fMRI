# Stronger brain responses to acute stress reflect greater everyday stress variability

Code accompanying the manuscript:

> Kördel, M., Kühnel, A., Kimmig, A.-C. S., Beinbauer, S., Kogler, L., Sundström-Poromaa, I., Henes, M., & Kroemer, N. B. *Stronger brain responses to acute stress reflect greater everyday stress variability.*

This repository contains the analysis code used to combine the Montreal Imaging Stress Task (MIST) with three months of ecological momentary assessment (EMA) in 67 healthy women, relating acute stress-induced brain activation and vmPFC connectivity to average and variability of everyday stress.

## Repository contents

- `stress_EMA_S1_analysis.R` — all statistical analyses and figures produced in **R**: manipulation checks (heart rate, subjective stress), ROI/network-level BOLD and functional-connectivity analyses, the main models linking task-induced and everyday stress to brain responses, the OC-group sensitivity analysis, and all supplementary analyses (cortisol associations, EMA descriptives, bilateral caudate).

Brain contrast images for the whole-brain and functional-connectivity results are available on [NeuroVault](https://identifiers.org/neurovault.collection:24307).

## What the R script does

The script is organized into 10 numbered sections, each corresponding to a step of data preparation or a specific manuscript result.

| Section | Content | Key models | Figure(s) |
|---|---|---|---|
| 0 | Setup: load packages, set plot theme | — | — |
| 1 | Load session, cortisol, EMA, fMRI-summary, and Yeo-network data | — | — |
| 2 | Merge datasets and compute centered covariates (age, BMI, OC use, mood, task stress) | — | — |
| 3 | Manipulation check: heart rate across resting/control/stress conditions | `LME1` + post hoc | Figure 2a |
| 4 | Manipulation check: subjective stress across timepoints | `LME2` + post hoc | Figure 2b |
| 5 | Stress vs. control BOLD response by ROI and by Yeo network (one-sample t-tests, FDR-corrected) | `main_effects` | Figure 3b, 3c |
| 6 | Task-induced stress and autonomic (HR) response vs. everyday EMA stress | `LME3`, `LME4` | Figure 4a, 4b |
| 7 | EMA stress (mean/SD) vs. BOLD activation and deactivation, incl. per-network regressions | `LM5`–`LM8`, `EMA_results` | Figure 5b, 5c |
| 8 | EMA stress vs. stress-induced vmPFC functional connectivity, by Yeo network | `FC_main_effects`, `FC_EMA_results` | Figure 6c, 6d |
| 9 | Sensitivity analysis: EMA stress (mean, SD) by oral contraceptive (OC) group | `LM9`, `LM10` | — |
| 10 | Supplementary analyses: cortisol associations, EMA descriptives and example trajectories, bilateral caudate response | 5 `cor.test()`s, — | Figure S1, S2a–c, S3 |

All linear (`lm`) and mixed-effects (`lmer`) models, correlations, and plot aesthetics are unchanged from the original analysis; the script has only been reorganized, commented, and consistently renamed (`LME1`–`LME4`, `LM1`–`LM10`) for readability.

## Requirements

- R (≥ 4.2) and RStudio recommended
- Packages: `tidyverse`, `readxl`, `ggplot2`, `cowplot`, `ggridges`, `ggdist`, `ggeffects`, `lmerTest`, `emmeans`, `ggsignif`, `patchwork`


## Data availability

The script expects the following input files in the working directory:

- `stress_EMA_S1.xlsx` — session-level data (demographics, MIST heart rate and stress ratings, mean/SD of EMA stress)
- `cortisol_S0.xlsx` — fasting cortisol from the screening session
- `EMA_S1.xlsx` — raw EMA responses (momentary stress, mood items)
- `fMRI.xlsx` — participant-level mean activation/deactivation from the consensus masks
- `extracted_estimates_stress_control_HOEx.csv` — Harvard-Oxford extended atlas ROI estimates from the stress vs. control contrast (from SPM)
- `StressvsControl_Voxel_Yeo_HOe.csv`, `EMAsdpos_Voxel_Yeo_HOe.csv` — voxel-wise t-values assigned to Yeo networks (BOLD)
- `stress_control_subject_Yeo_means.csv` — participant-level mean BOLD contrast per Yeo network
- `FC_StressvsControl_Voxel_Yeo_HOe.csv`, `FC_EMAsdpos_Voxel_Yeo_HOe.csv` — voxel-wise t-values assigned to Yeo networks (functional connectivity)
- `FC_stress_control_subject_Yeo_means.csv` — participant-level mean functional-connectivity contrast per Yeo network


```r
source("stress_EMA_S1_analysis.R")
```

## Citation

If you use this code, please cite the manuscript above and, where relevant, the corresponding NeuroVault collection.
