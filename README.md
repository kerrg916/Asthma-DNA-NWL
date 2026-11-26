# Asthma-DNA-NWL
# Variation in Access to and Non-Attendance at Virtual Consultations Among Children and Young People with Asthma: an Observational Study

This repository contains the R analysis scripts accompanying a manuscript, examining variation in access to virtual vs. face-to-face (`Remote` vs. `F2F`) consultations and appointment non-attendance (`DNA` vs. `Attended`) 

> **Important Note on Data & Reproducibility:** Patient-level clinical data cannot be shared publicly due to information-governance and data-access agreement restrictions. To allow editors, reviewers, and researchers to run and verify the analytical pipeline end-to-end, this repository includes a synthetic data generator (`make_mock_data()`) that creates simulated placeholder data with matching variable names, types, factor levels, spline ranges, and clustering structures. **Synthetic outputs do not reflect real patient records or true clinical/statistical estimates.**

---

## Repository Contents

* **`R/make_mock_data.R`** : Generates a reproducible synthetic dataset (`blk`) with appointment, patient, and specialty fields (`Age`, `GENDER`, `ethnicity`,  `IMDQuintile`, `Property`, `ltc_cat`, `AE_bin`, `FirstOrFU`, `TreatmentFunctionTitle`, `PATIENT_KEY`, `Mode`, and `DNA`).
* **`R/analyses.R`**: Fits binomial mixed-effects models via `glmmTMB` using natural cubic splines (`splines::ns(Age, knots = c(12, 16, 21))`) and random intercepts for `PATIENT_KEY` and `TreatmentFunctionTitle`, alongside model diagnostics (e.g., collinearity/residual checks and random-effect Q-Q plots). It also estimates propensity scores, computes IPTW weights truncated at the 99th percentile (`iptw99`), assesses covariate balance via standardized mean differences (`cobalt::bal.tab()` and `cobalt::love.plot()`), and fits weighted outcome models.

---

## Analytical Overview

1. **Outcome & Mixed-Effects Modeling (`glmmTMB`):**
   * Binomial mixed-effects models (`family = binomial()`) modelling appointment non-attendance (`DNA`) as a function of delivery mode (`Mode`: `Remote` vs. `F2F`), nonlinear `Age` (`splines::ns(Age, knots = c(12, 16, 21))`), clinical/demographic covariates (`GENDER`, `ethnicity`, `IMDQuintile`, `Property`, `ltc_cat`, `AE_bin`, `FirstOrFU`), and random intercepts for `PATIENT_KEY` and `TreatmentFunctionTitle`.
2. **Causal Inference via IPTW:**
   * Propensity scores for treatment assignment (`Mode`) are estimated across eligible covariates and specialties, converted into IPTW weights, and truncated at the 99th percentile (`iptw99`) to stabilize extreme weights.
   * Covariate balance before and after weighting is evaluated using standardized mean differences (`|SMD| < 0.1` target threshold) via `cobalt::bal.tab()` and `cobalt::love.plot()`.

---

## Requirements & Setup

### R Version & Key Packages
* **R** (tested on R 4.6.1)
* Key CRAN packages: `glmmTMB`, `TMB`, `splines`, `dplyr`, `cobalt`, `survey`, `ggeffects`, `performance`, `DHARMa`, `gtsummary`

```r
install.packages(c(
  "glmmTMB", "TMB", "dplyr", "cobalt",
  "survey", "ggeffects", "performance", "DHARMa", "gtsummary"
), repos = "[https://cloud.r-project.org](https://cloud.r-project.org)")
