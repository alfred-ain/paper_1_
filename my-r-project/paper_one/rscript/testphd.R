# load packages
library(readxl)
library(tidyverse)
library(testthat)
library(dplyr)
library(rlang)
library(magrittr)
library(purrr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lavaan)
library(psych)
library(semTools)
library(kableExtra)
library(DiagrammeR)
library(semPlot)
library(janitor)
library(officer)
library(flextable)
library(seminr)
library(ggplot2)
library(semPlot)     
library(qgraph)      
library(flextable)
library(officer)
library(broom)
library(pacman)

# load data
my_data <- readxl::read_excel("my-r-project/paper_one/data/3 SCI_on_AYSRH_field_survey.xlsx") %>% clean_names()

my_data |> group_by(gender) |> summarise(count = n()) |> mutate(percent = round(count / sum(count) * 100, 2)) |> ungroup()
out_dir <- "results"
if (!dir.exists(out_dir)) dir.create(out_dir)




position_summary <- my_data |>
  mutate(
    position = case_when(
      is.na(position) ~ "unknown",
      TRUE ~ position
    )
  ) |>
  group_by(position) |>
  summarise(count = n()) |>
  mutate(percent = round(count / sum(count) * 100, 2)) |>
  ungroup()



age_summary <- my_data |>
  mutate(
    age = case_when(
      is.na(age) ~ "unknown",
      TRUE ~ age
    )
  ) |>
  group_by(age) |>
  summarise(count = n()) |>
  mutate(percent = round(count / sum(count) * 100, 2)) |>
  ungroup()


edu_summary <- my_data |>
  mutate(
    education = case_when(
      is.na(education) ~ "unknown",
      TRUE ~ education
    )
  ) |>
  group_by(education) |>
  summarise(count = n()) |>
  mutate(percent = round(count / sum(count) * 100, 2)) |>
  ungroup()



exp_summary <- my_data |>
  mutate(
    experience = case_when(
      is.na(experience) ~ "unknown",
      TRUE ~ experience
    )
  ) |>
  group_by(experience) |>
  summarise(count = n()) |>
  mutate(percent = round(count / sum(count) * 100, 2)) |>
  ungroup()


pos_gen <- my_data %>%
  count(position, gender) %>%                     # tall summary: position, gender, n
  pivot_wider(names_from = gender, values_from = n, values_fill = 0)



# Define item lists
rf_items  <- c("rf1","rf2","rf3","rf4","rf5")
ip_items  <- c("ip1","ip2","ip3","ip4","ip5")
pn_items  <- c("pn1","pn2","pn3","pn4")
or_items  <- c("or1","or2","or3","or4")
sci_items <- c("sci1","sci2","sci3", "sci4")
avc_items <- c("avc1","avc2","avc3","avc4")

all_items <- c(rf_items, ip_items, pn_items, or_items, sci_items, avc_items)

# check names exist
missing_vars <- setdiff(all_items, names(my_data))
if(length(missing_vars) > 0) stop("These item names are missing in my_data: ", paste(missing_vars, collapse = ", "))

# --- Remove rows that are entirely missing on all items (prevents lavaan->lav_data_full() ignoring all cases)
na_all_items <- apply(my_data[all_items], 1, function(x) all(is.na(x)))
if (any(na_all_items)) {
  message(sum(na_all_items), " rows have all item responses missing and will be removed before CFA/PLS.")
  my_data <- my_data[!na_all_items, ]
}

# ensure numeric
my_data <- my_data %>% mutate(across(all_of(all_items), ~ as.numeric(.)))

# Data diagnostics 
# missingness & sd
diag_summary <- sapply(my_data[all_items], function(x) c(n_missing = sum(is.na(x)), sd = sd(x, na.rm = TRUE)))
print(diag_summary)

# correlation overview to spot near-perfect correlations
cor_mat <- cor(my_data[all_items], use = "pairwise.complete.obs")
high_cor_pairs <- which(abs(cor_mat) > 0.99 & abs(cor_mat) < 1, arr.ind = TRUE)
if(nrow(high_cor_pairs)>0) {
  message("Highly (near-1) correlated item pairs found:")
  apply(high_cor_pairs, 1, function(r) message(rownames(cor_mat)[r[1]], " - ", colnames(cor_mat)[r[2]], " : ", round(cor_mat[r[1], r[2]],3)))
} else {
  message("No near-perfect correlations detected")
}

# 1) CFA using lavaan (measurement model) 
measurement_model <- '
  rf  =~ rf1 + rf2 + rf3 + rf4 + rf5
  ip  =~ ip1 + ip2 + ip3 + ip4 + ip5
  pn  =~ pn1 + pn2 + pn3 + pn4
  or  =~ or1 + or2 + or3 + or4
  sci =~ sci1 + sci2 + sci3 + sci4
  avc =~ avc1 + avc2 + avc3 + avc4
'
# Fit CFA model with FIML for missing data
cfa_fit <- cfa(measurement_model, data = my_data, missing = "FIML")
summary(cfa_fit, fit.measures = TRUE, standardized = TRUE)
fitMeasures(cfa_fit, c("cfi", "tli", "rmsea", "srmr"))

# Check modification indices for potential improvements
mod_indices <- modificationIndices(cfa_fit)
head(mod_indices[order(-mod_indices$mi), ], 10)  # top 10 modification indices

# convergence check
cat("Converged? ", lavInspect(cfa_fit, "converged"), "\n")
summary(cfa_fit, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)

# standardized solution (loadings)
std_sol <- standardizedSolution(cfa_fit)
loadings_df <- std_sol %>% filter(op == "=~") %>%
  select(construct = lhs, item = rhs, std_loading = est.std)
print(loadings_df)

# --- only create/save loadings table if there are valid finite loadings
if (nrow(loadings_df) == 0 || all(is.na(loadings_df$std_loading))) {
  message("No valid standardized loadings available; skipping CFA loadings table and loadings plot.")
  loadings_available <- FALSE
} else {
  loadings_available <- TRUE
  loadings_df <- loadings_df %>% filter(!is.na(std_loading) & is.finite(std_loading))

  ft_loadings <- flextable(loadings_df %>% mutate(std_loading = round(std_loading,3))) %>%
    set_header_labels(construct = "Construct", item = "Item", std_loading = "Std loading") %>%
    autofit() %>%
    theme_booktabs()

  doc_loadings <- read_docx()
  doc_loadings <- body_add_par(doc_loadings, "Table: Standardized Loadings from CFA", style = "heading 2")
  doc_loadings <- body_add_flextable(doc_loadings, ft_loadings)
  out_file <- file.path(out_dir, "cfa_loadings.docx")
  print(doc_loadings, target = out_file)
  cat("Saved:", out_file, "\n")
}

# 2) Convergent validity / reliability: compute omega safely (suppress warnings that are not informative)
constructs <- unique(loadings_df$construct)
reliability_table <- lapply(constructs, function(cs) {
  rows <- loadings_df %>% filter(construct == cs)
  lambdas <- rows$std_loading
  k <- length(lambdas)
  ave <- mean(lambdas^2, na.rm = TRUE)
  sum_l <- sum(lambdas, na.rm = TRUE)
  err_var <- sum(1 - lambdas^2, na.rm = TRUE)
  cr <- (sum_l^2) / ((sum_l^2) + err_var)

  items <- rows$item
  alpha_val <- NA
  omega_val <- NA

  # alpha: try safely
  alpha_res <- tryCatch(
    suppressWarnings(psych::alpha(my_data[items])),
    error = function(e) { message("alpha error for ", cs, ": ", conditionMessage(e)); NULL }
  )
  if (!is.null(alpha_res) && !is.na(alpha_res$total$raw_alpha)) alpha_val <- alpha_res$total$raw_alpha

  # omega: suppress warnings and return NA on warning/error (omega_h not meaningful for 1 factor)
  omega_val <- tryCatch(
    {
      suppressWarnings({
        o <- psych::omega(my_data[items], nfactors = 1, plot = FALSE)
        if (is.list(o) && !is.null(o$omega.tot)) o$omega.tot else NA
      })
    },
    warning = function(w) { message("omega warning for ", cs, ": ", conditionMessage(w)); NA },
    error = function(e) { message("omega error for ", cs, ": ", conditionMessage(e)); NA }
  )

  tibble::tibble(
    construct = cs, k = k, AVE = round(ave,3), CR = round(cr,3),
    Cronbach_alpha = ifelse(is.na(alpha_val), NA, round(alpha_val,3)),
    Omega = ifelse(is.na(omega_val), NA, round(omega_val,3))
  )
}) |> dplyr::bind_rows()
print(reliability_table)

write_rds(reliability_table, "results/reliability_validity_metrics.rds")
write.csv(reliability_table, "results/reliability_validity_metrics.csv", row.names = FALSE)


# save reliability table to Word
ft_reliability <- flextable(reliability_table) %>%
  autofit() %>%
  theme_booktabs()
doc_reliability <- read_docx()
doc_reliability <- body_add_par(doc_reliability, "Table: Reliability and Validity Metrics", style = "heading 2")
doc_reliability <- body_add_flextable(doc_reliability, ft_reliability)
out_file <- file.path(out_dir, "reliability_validity_metrics.docx")
print(doc_reliability, target = out_file)
cat("Saved:", out_file, "\n")

# 3) Discriminant validity: Fornell-Larcker criterion
cor_matrix <- inspect(cfa_fit, "cor.lv")
diag_ave <- sqrt(reliability_table$AVE)
fornell_larcker <- matrix(NA, nrow=length(constructs), ncol=length(constructs))
rownames(fornell_larcker) <- constructs
colnames(fornell_larcker) <- constructs
for(i in 1:length(constructs)) {
  for(j in 1:length(constructs)) {
    if(i == j) {
      fornell_larcker[i,j] <- diag_ave[i]
    } else {
      fornell_larcker[i,j] <- cor_matrix[i,j]
    }
  }
}
fornell_larcker_df <- as.data.frame(fornell_larcker)
print(fornell_larcker_df)
# save Fornell-Larcker table to Word
ft_fl <- flextable(fornell_larcker_df) %>%
  autofit() %>%
  theme_booktabs()
doc_fl <- read_docx()
doc_fl <- body_add_par(doc_fl, "Table: Fornell-Larcker Discriminant Validity", style = "heading 2")
doc_fl <- body_add_flextable(doc_fl, ft_fl)
out_file <- file.path(out_dir, "fornell_larcker.docx")
print(doc_fl, target = out_file)
cat("Saved:", out_file, "\n")

# HTMT (using semTools) -- run only if cfa fit is a converged lavaan object
htmt_res <- NULL
if (inherits(cfa_fit, "lavaan") && isTRUE(lavInspect(cfa_fit, "converged"))) {
  htmt_res <- tryCatch(
    semTools::htmt(cfa_fit),
    error = function(e) {
      message("HTMT computation failed: ", conditionMessage(e))
      NULL
    }
  )
} else {
  message("Skipping HTMT: CFA not a converged lavaan object")
}

if (!is.null(htmt_res)) {
  # ensure it's a data.frame / matrix before saving
  htmt_df <- as.data.frame(htmt_res)
  # round numeric columns for nicer display
  htmt_df <- htmt_df %>% mutate(across(where(is.numeric), ~ round(., 3)))

  # save Word table (existing)
  ft_htmt <- flextable(htmt_df) %>%
    autofit() %>%
    theme_booktabs()
  doc_htmt <- read_docx()
  doc_htmt <- body_add_par(doc_htmt, "Table: HTMT Discriminant Validity", style = "heading 2")
  doc_htmt <- body_add_flextable(doc_htmt, ft_htmt)
  out_file <- file.path(out_dir, "htmt.docx")
  print(doc_htmt, target = out_file)
  cat("Saved:", out_file, "\n")

  # --- NEW: save HTMT as CSV and RDS for downstream use
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  readr::write_csv(htmt_df, file.path(out_dir, "htmt_matrix.csv"))
  readr::write_rds(htmt_df, file.path(out_dir, "htmt_matrix.rds"))
  cat("Saved: ", file.path(out_dir, "htmt_matrix.csv"), " and .rds\n")
}



# 4) Structural Model (SEM)

sem_model <- '
  # Measurement Model
  rf  =~ rf1 + rf2 + rf3 + rf4 + rf5
  ip  =~ ip1 + ip2 + ip3 + ip4 + ip5
  pn  =~ pn1 + pn2 + pn3 + pn4
  or  =~ or1 + or2 + or3 + or4
  sci =~ sci1 + sci2 + sci3 + sci4
  avc =~ avc1 + avc2 + avc3 + avc4

  # Structural Paths
  sci ~ a1*rf + a2*ip + a3*pn + a4*or
  avc ~ b1*sci + c1*rf + c2*ip + c3*pn + c4*or

  # Indirect Effects
  ind_rf := a1 * b1
  ind_ip := a2 * b1
  ind_pn := a3 * b1
  ind_or := a4 * b1

  # Total Effects
  total_rf := c1 + (a1 * b1)
  total_ip := c2 + (a2 * b1)
  total_pn := c3 + (a3 * b1)
  total_or := c4 + (a4 * b1)
'

# Run SEM

# Note: "nonadmissible solutions" warnings during bootstrap are NORMAL. It just means
# a few random samples were messy. The result is still valid.
fit_sem <- sem(sem_model, data = my_data, se = "boot", bootstrap = 500)

summary(fit_sem, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


write_rds(fit_sem, "results/sem_model_fit.rds")
write.csv(parameterEstimates(sem_hypothesis_results, standardized = TRUE), "results/sem_hypothesis_results.csv", row.names = FALSE)

# Save Results

results_table <- parameterEstimates(fit_sem, standardized = TRUE) %>% 
  filter(op == "~" | op == ":=") %>% 
  mutate(Type = ifelse(op == "~", "Direct Path", "Indirect/Total")) %>% 
  select(Type, DV=lhs, IV=rhs, Beta=std.all, p_value=pvalue, ci.lower, ci.upper) %>% 
  mutate(Significance = case_when(
    p_value < 0.001 ~ "***",
    p_value < 0.01 ~ "**",
    p_value < 0.05 ~ "*",
    TRUE ~ "ns"
  ))

{ 
  ## Replace the install/print() calls with safe extraction of fit indices and CSV output

  # helper: safe fitMeasures extraction (returns named numeric vector of NAs on error/non-convergence)
  get_measures <- function(fit_obj, measures) {
    if (!inherits(fit_obj, "lavaan") || !isTRUE(lavInspect(fit_obj, "converged"))) {
      # return named NAs if not a converged lavaan object
      vals <- rep(NA_real_, length(measures))
      names(vals) <- measures
      return(vals)
    }
    res <- tryCatch(
      fitMeasures(fit_obj, measures),
      error = function(e) {
        vals <- rep(NA_real_, length(measures))
        names(vals) <- measures
        vals
      }
    )
    # ensure numeric vector with names
    res_num <- as.numeric(res)
    names(res_num) <- names(res)
    res_num
  }

  metrics <- c("chisq", "df", "pvalue", "cfi", "tli",
               "rmsea", "rmsea.ci.lower", "rmsea.ci.upper",
               "srmr", "aic", "bic")

  sem_vals <- get_measures(fit_sem, metrics)
  cfa_vals <- get_measures(cfa_fit, metrics)

  sem_df <- tibble::tibble(
    model = "SEM",
    chisq = sem_vals["chisq"],
    df = sem_vals["df"],
    p_value = sem_vals["pvalue"],
    cfi = sem_vals["cfi"],
    tli = sem_vals["tli"],
    rmsea = sem_vals["rmsea"],
    rmsea_cil = sem_vals["rmsea.ci.lower"],
    rmsea_ciu = sem_vals["rmsea.ci.upper"],
    srmr = sem_vals["srmr"],
    aic = sem_vals["aic"],
    bic = sem_vals["bic"]
  )

  cfa_df <- tibble::tibble(
    model = "CFA",
    chisq = cfa_vals["chisq"],
    df = cfa_vals["df"],
    p_value = cfa_vals["pvalue"],
    cfi = cfa_vals["cfi"],
    tli = cfa_vals["tli"],
    rmsea = cfa_vals["rmsea"],
    rmsea_cil = cfa_vals["rmsea.ci.lower"],
    rmsea_ciu = cfa_vals["rmsea.ci.upper"],
    srmr = cfa_vals["srmr"],
    aic = cfa_vals["aic"],
    bic = cfa_vals["bic"]
  )

  fit_indices_df <- dplyr::bind_rows(cfa_df, sem_df) %>%
    dplyr::mutate(dplyr::across(where(is.numeric), ~ as.numeric(.)))

  # Ensure results dir exists and write outputs
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  readr::write_csv(fit_indices_df, file.path(out_dir, "model_fit_indices.csv"))
  readr::write_rds(fit_indices_df, file.path(out_dir, "model_fit_indices.rds"))

  # return the tibble (useful object) as final value
  fit_indices_df
}

# Visualization

png("results/final_structural_model.png", width = 2000, height = 1200, res = 300)
semPaths(fit_sem, whatLabels = "std", layout = "tree2", style = "lisrel",
         rotation = 2, sizeMan = 5, sizeLat = 8, edge.color = "black", nCharNodes = 0)
dev.off()
cat("Plot saved to 'results/final_structural_model.png'\n")

# plot loadings if available
if (loadings_available) {
  png("results/cfa_loadings_plot.png", width = 2000, height = 1200, res = 300)
  semPaths(cfa_fit, whatLabels = "std", layout = "tree2", style = "lisrel",
           rotation = 2, sizeMan = 5, sizeLat = 8, edge.color = "black", nCharNodes = 0)
  dev.off()
  cat("Plot saved to 'results/cfa_loadings_plot.png'\n")
} else {
  cat("CFA loadings plot not generated due to lack of valid loadings.\n")
}
# Correlation matrix plot
cor_mat_full <- inspect(cfa_fit, "cor.lv")
png("results/construct_correlation_matrix.png", width = 2000, height = 2000, res = 300)
qgraph(cor_mat_full, labels = rownames(cor_mat_full), layout = "spring", vsize = 6, esize = 2)
dev.off()
cat("Plot saved to 'results/construct_correlation_matrix.png'\n")

# cfa modification indices plot
png("results/cfa_modification_indices.png", width = 2000, height = 1200, res = 300)
mod_indices <- modificationIndices(cfa_fit) %>%
  arrange(-mi) %>%
  head(20)
barplot(mod_indices$mi, names.arg = paste(mod_indices$lhs, mod_indices$op, mod_indices$rhs, sep = " "), las=2,
        main = "Top 20 Modification Indices", col = "lightblue")
dev.off()
cat("Plot saved to 'results/cfa_modification_indices.png'\n")
