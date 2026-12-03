# Stronger brain responses to acute stress reflect greater everyday stress variability

Code and data accompanying the manuscript:

> Kördel, M., Kühnel, A., Kimmig, A.-C. S., Beinbauer, S., Kogler, L., Sundström-Poromaa, I., Henes, M., & Kroemer, N. B. *Stronger brain responses to acute stress reflect greater everyday stress variability.* https://doi.org/10.64898/2026.08.26.747278

This repository contains the R analysis code used to combine the Montreal Imaging Stress Task (MIST) with three months of ecological momentary assessment (EMA) in 67 healthy women, relating acute stress-induced brain activation and vmPFC connectivity to average and variability of everyday stress.

## Repository contents

- `stress_EMA_S1_analysis.R` — all statistical analyses and figures produced in **R**: sample description, manipulation checks (subjective stress, heart rate), ROI/network-level BOLD and functional-connectivity analyses, the main models linking task-induced and everyday stress to brain responses, the OC-group sensitivity analysis, and all supplementary analyses (heart rate trajectories, cortisol associations, EMA descriptives, bilateral caudate, OC group characteristics).
- `Data/` — pseudonymized input data (see [Data availability](#data-availability)).

Whole-brain fMRI analyses (first- and second-level GLM, gPPI, leave-one-out consensus masks, cluster-level FWE correction) were performed in SPM12/MATLAB and are not part of the R script. Brain contrast images for the whole-brain and functional-connectivity results are available on [NeuroVault](https://identifiers.org/neurovault.collection:24307).

## What the R script does

The script is organized into numbered sections, each corresponding to a step of data preparation or a specific manuscript result.

| Section | Content | Key models | Figure(s) / Table(s) |
|---|---|---|---|
| 0 | Setup: load packages, set plot theme | — | — |
| 1 | Load session, EMA, fMRI-summary, ROI, and Yeo-network data | — | — |
| 2 | Merge datasets and compute centered/effect-coded covariates (age, BMI, OC use, mood state, task stress) | — | — |
| 3 | Sample description: age, BMI, cognitive performance, OC groups, time of MRI session, EMA compliance | — | — |
| 4 | Manipulation checks: subjective stress across timepoints (4.1), correlations of task-induced stress with mean/SD of the six ratings (4.2), heart rate across control and stress blocks (4.3) | `LME1` + post hoc, `LME2` | Figure 2a, 2b |
| 5 | Stress vs. control BOLD response by ROI and by Yeo network (one-sample t-tests, FDR-corrected) | `main_effects` | Figure 3b, 3c |
| 6 | Task-induced subjective and autonomic (HR) stress response vs. everyday EMA stress | `LME3`, `LME4` | Figure 4a, 4b |
| 7 | EMA stress (mean/SD) vs. mean activation and deactivation, incl. per-network regressions | `LM5`–`LM8`, `EMA_results` | Figure 5b, 5c |
| 8 | Stress-induced vmPFC functional connectivity by Yeo network and its association with EMA stress | `FC_main_effects`, `FC_EMA_results` | Figure 6c, 6d |
| 9 | Sensitivity analysis: EMA stress (mean, SD) by oral contraceptive (OC) group | `LM9`, `LM10` | — |
| 10 | Supplementary analyses: individual HR trajectories, cortisol associations, EMA descriptives and example trajectories, bilateral caudate response, OC group characteristics | `cor.test()`, `tbl_summary()` | Figure S1, S2, S3a–c, S4, Table S5 |

Figures are saved as `.png` files to the working directory.

## Requirements

- R (≥ 4.2); RStudio recommended
- Packages: `tidyverse` (≥ 2.0, includes `lubridate`), `readxl`, `cowplot`, `ggridges`, `ggdist`, `ggeffects`, `lmerTest`, `emmeans`, `ggsignif`, `patchwork`, `gtsummary` (≥ 2.0), `hms`

```r
install.packages(c("tidyverse", "readxl", "cowplot", "ggridges", "ggdist", "ggeffects",
                   "lmerTest", "emmeans", "ggsignif", "patchwork", "gtsummary", "hms"))
```

## Data availability

The `Data/` folder contains the following input files:

- `stress_EMA_S1.xlsx` — session-level data (demographics, cognitive tests, BDI-II, OC use and OC group, cortisol, MIST heart rate and subjective stress ratings, mean/SD of EMA stress)
- `EMA_S1.xlsx` — EMA responses (momentary stress, mood items)
- `fMRI.xlsx` — participant-level mean activation/deactivation from the consensus masks
- `extracted_estimates_stress_control_HOEx.csv` — Harvard-Oxford extended atlas ROI estimates from the stress vs. control contrast (from SPM)
- `StressvsControl_Voxel_Yeo_HOe.csv`, `EMAsdpos_Voxel_Yeo_HOe.csv` — voxel-wise t-values assigned to Yeo networks (BOLD)
- `stress_control_subject_Yeo_means.csv` — participant-level mean BOLD contrast per Yeo network
- `FC_StressvsControl_Voxel_Yeo_HOe.csv`, `FC_EMAsdpos_Voxel_Yeo_HOe.csv` — voxel-wise t-values assigned to Yeo networks (functional connectivity)
- `FC_stress_control_subject_Yeo_means.csv` — participant-level mean functional-connectivity contrast per Yeo network

To protect participants' privacy, participant IDs were randomly reassigned and calendar dates (MRI session dates, EMA timestamps) were removed. These changes do not affect any of the reported results.

## Usage

Set the working directory to the `Data/` folder (or adjust the file paths in section 1 of the script) and run:

```r
source("stress_EMA_S1_analysis.R")
```

## Citation

If you use this code or data, please cite the manuscript above and, where relevant, the corresponding NeuroVault collection.
