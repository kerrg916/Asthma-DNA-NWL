make_mock_data <- function(n_rows = 4000, n_patients = 1200, seed = 2026) {
  set.seed(seed)
  
  patient_ids <- sprintf("PT%05d", seq_len(n_patients))
  specialties <- c(
    "General Medicine",
    "Cardiology",
    "Dermatology",
    "Orthopaedics",
    "Paediatrics",
    "Respiratory Medicine"
  )
  
  # Patient-level random intercept and baseline traits
  pt_df <- data.frame(
    PATIENT_KEY = patient_ids,
    u_pt = rnorm(n_patients, mean = 0, sd = 0.6),
    GENDER = sample(c("Female", "Male"), n_patients, replace = TRUE, prob = c(0.54, 0.46)),
    ethnicity = sample(
      c("White", "Asian", "Black", "Mixed", "Other"),
      n_patients,
      replace = TRUE,
      prob = c(0.60, 0.18, 0.12, 0.05, 0.05)
    ),
    IMDDecile = sample(1:10, n_patients, replace = TRUE),
    Property = sample(c("Flat/Apartment", "Terraced", "Semi-Detached"), n_patients, replace = TRUE, prob = c(0.55, 0.25, 0.20)),
    ltc_cat = sample(c("0", "1", "2+"), n_patients, replace = TRUE, prob = c(0.50, 0.30, 0.20)),
    stringsAsFactors = FALSE
  )
  
  # Specialty-level random intercept
  sp_df <- data.frame(
    TreatmentFunctionTitle = specialties,
    u_sp = rnorm(length(specialties), mean = 0, sd = 0.35),
    stringsAsFactors = FALSE
  )
  
  # Simulate appointments across patients and specialties
  df <- data.frame(
    PATIENT_KEY = sample(patient_ids, n_rows, replace = TRUE),
    TreatmentFunctionTitle = sample(specialties, n_rows, replace = TRUE),
    Age = round(runif(n_rows, min = 5, max = 35)),
    AE_bin = sample(c("0", "1"), n_rows, replace = TRUE, prob = c(0.82, 0.18)),
    FirstOrFU = sample(c("First", "Followup"), n_rows, replace = TRUE, prob = c(0.35, 0.65)),
    stringsAsFactors = FALSE
  )
  
  df <- merge(df, pt_df, by = "PATIENT_KEY", all.x = TRUE)
  df <- merge(df, sp_df, by = "TreatmentFunctionTitle", all.x = TRUE)
  
  df$IMDQuintile <- factor(ceiling(df$IMDDecile / 2), levels = 1:5)
  df$IMDDecile <- factor(df$IMDDecile, levels = 1:10)
  df$GENDER <- factor(df$GENDER)
  df$ethnicity <- factor(df$ethnicity)
  df$Property <- factor(df$Property)
  df$ltc_cat <- factor(df$ltc_cat)
  df$AE_bin <- factor(df$AE_bin)
  df$FirstOrFU <- factor(df$FirstOrFU, levels = c("First", "Followup"))
  
  # Simulate treatment assignment (Mode: Remote vs F2F)
  lp_mode <- -0.2 +
    0.03 * (df$Age - 18) +
    0.25 * (df$AE_bin == "1") +
    0.20 * (df$FirstOrFU == "Followup") -
    0.30 * (df$TreatmentFunctionTitle == "Orthopaedics") +
    0.35 * (df$TreatmentFunctionTitle == "Dermatology")
  p_remote <- plogis(lp_mode)
  df$Mode <- ifelse(rbinom(n_rows, 1, p_remote) == 1, "Remote", "F2F")
  
  # Simulate outcome (DNA vs Attended) with spline-like age effect + random intercepts
  age_effect <- 0.4 * sin((df$Age - 16) / 5) - 0.015 * (df$Age - 18)
  lp_dna <- -1.8 +
    age_effect -
    0.25 * (df$Mode == "Remote") +
    0.35 * (df$AE_bin == "1") +
    0.10 * (df$FirstOrFU == "Followup") +
    0.15 * (as.numeric(df$IMDQuintile) - 3) +
    df$u_pt +
    df$u_sp
  p_dna <- plogis(lp_dna)
  df$DNA <- ifelse(rbinom(n_rows, 1, p_dna) == 1, "DNA", "Attended")
  
  df$u_pt <- NULL
  df$u_sp <- NULL
  
  tibble::as_tibble(df)
}

# Usage:
blk <- make_mock_data()