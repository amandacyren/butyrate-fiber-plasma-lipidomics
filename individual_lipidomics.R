
required_pkgs <- c("readxl", "dplyr", "purrr", "lme4", "lmerTest", "broom.mixed", "openxlsx", "car", "rlang")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if(length(new_pkgs)) install.packages(new_pkgs, dependencies = TRUE)
library(readxl)
library(dplyr)
library(purrr)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(openxlsx)
library(car)
library(rlang)

xlsx_path <- "...xlsx"

sheets <- excel_sheets(xlsx_path)
if(length(sheets) == 0) stop("Inga blad hittades i filen. Kontrollera sökvägen och filen.")

options(contrasts = c("contr.sum", "contr.poly"))

read_and_clean <- function(file, sheet) {
  na_strings <- c("######", "NA", "N/A", "-", "", "—")
  df <- readxl::read_excel(file, sheet = sheet, na = na_strings)
  if(ncol(df) < 7) stop(paste0("Blad '", sheet, "' har färre än 7 kolumner."))
  df <- df[, 1:7]
  colnames(df) <- c("ID","period","treatment","Baseline_log2","outcome_log2","BMI","Age")
  clean_num <- function(x) {
    if(is.numeric(x)) return(x)
    x <- as.character(x)
    x[is.na(x)] <- NA
    x <- trimws(x)
    x[x == ""] <- NA
    x <- gsub("\\s+", "", x)
    has_dot <- grepl("\\.", x)
    has_comma <- grepl(",", x)
    idx <- !is.na(x) & has_dot & has_comma
    x[idx] <- gsub("\\.", "", x[idx])
    x[idx] <- gsub(",", ".", x[idx], fixed = TRUE)
    idx2 <- !is.na(x) & !has_dot & has_comma
    x[idx2] <- gsub(",", ".", x[idx2], fixed = TRUE)
    x <- gsub("[^0-9\\.-]", "", x)
    suppressWarnings(as.numeric(x))
  }
  df <- df %>%
    mutate(
      ID = as.character(ID),
      Subject = as.factor(ID),
      period = as.factor(period),
      treatment = as.factor(treatment),
      Baseline_log2 = clean_num(Baseline_log2),
      outcome_log2 = clean_num(outcome_log2),
      BMI = clean_num(BMI),
      Age = clean_num(Age)
    )
  df
}

fit_lmm_for_sheet <- function(file, sheet) {
  df <- tryCatch(read_and_clean(file, sheet), error = function(e) return(list(error = TRUE, message = e$message)))
  if(is.list(df) && !is.null(df$error) && df$error) {
    return(list(summary = tibble(sheet = sheet, error = TRUE, message = df$message), anova = NULL))
  }
  df <- df %>% filter(!is.na(outcome_log2) & !is.na(Baseline_log2))
  df$treatment <- factor(df$treatment)
  if("B" %in% levels(df$treatment)) df$treatment <- relevel(df$treatment, ref = "B")
  if(nlevels(df$treatment) < 2 || n_distinct(df$ID) < 2) {
    return(list(summary = tibble(sheet = sheet, error = TRUE, message = "För få nivåer i treatment eller för få unika ID för att köra LMM."), anova = NULL))
  }
  fit <- tryCatch(
    lmer(outcome_log2 ~ treatment * period + Baseline_log2 + BMI + Age + (1 | Subject),
         data = df, REML = TRUE,
         control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))),
    error = function(e) return(list(error = TRUE, message = e$message))
  )
  if(is.list(fit) && !is.null(fit$error) && fit$error) {
    return(list(summary = tibble(sheet = sheet, error = TRUE, message = fit$message), anova = NULL))
  }
  tidy_fit <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE)
  treatment_rows <- tidy_fit %>% filter(grepl("^treatment", term))
  anova_type3 <- tryCatch(car::Anova(fit, type = "III"), error = function(e) NULL)
  anova_df <- NULL
  treatment_omnibus_p <- NA_real_
  if(!is.null(anova_type3)) {
    anova_df <- as.data.frame(anova_type3)
    anova_df$Term <- rownames(anova_df)
    rownames(anova_df) <- NULL
    idx <- grep("^treatment", anova_df$Term)
    if(length(idx) >= 1) {
      pcol_candidates <- c("Pr(>F)", "Pr..F..", "Pr..F.", "Pr..F")
      pcol <- intersect(pcol_candidates, colnames(anova_df))
      if(length(pcol) == 0) {
        numeric_cols <- sapply(anova_df, is.numeric)
        if(any(numeric_cols)) {
          num_df <- anova_df[, numeric_cols, drop = FALSE]
          pcol_idx <- which(sapply(num_df, function(col) all(is.na(col) | (col >= 0 & col <= 1))))
          if(length(pcol_idx) >= 1) pcol <- colnames(num_df)[pcol_idx[1]]
        }
      }
      if(length(pcol) >= 1) {
        treatment_omnibus_p <- suppressWarnings(as.numeric(anova_df[idx[1], pcol[1]]))
      }
    }
  }
  if(nrow(treatment_rows) == 0) {
    treatment_summary <- tibble(
      sheet = sheet,
      treatment_term = NA_character_,
      treatment_estimate = NA_real_,
      treatment_se = NA_real_,
      treatment_df = NA_real_,
      treatment_t = NA_real_,
      treatment_p = NA_real_,
      treatment_conf_low = NA_real_,
      treatment_conf_high = NA_real_,
      interaction_term = NA_character_,
      interaction_estimate = NA_real_,
      interaction_se = NA_real_,
      interaction_df = NA_real_,
      interaction_t = NA_real_,
      interaction_p = NA_real_,
      interaction_conf_low = NA_real_,
      interaction_conf_high = NA_real_,
      treatment_omnibus_p = NA_real_,
      n_obs = nrow(df),
      n_subjects = n_distinct(df$ID),
      error = FALSE,
      message = NA_character_
    )
  } else {
    main_row <- treatment_rows %>% filter(!grepl(":", term)) %>% slice_head(n = 1)
    int_row  <- treatment_rows %>% filter(grepl(":", term)) %>% slice_head(n = 1)
    if(nrow(main_row) == 0) main_row <- tibble(term = NA_character_, estimate = NA_real_, std.error = NA_real_, df = NA_real_, statistic = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
    if(nrow(int_row) == 0) int_row <- tibble(term = NA_character_, estimate = NA_real_, std.error = NA_real_, df = NA_real_, statistic = NA_real_, p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
    treatment_summary <- tibble(
      sheet = sheet,
      treatment_term = as.character(main_row$term),
      treatment_estimate = round(as.numeric(main_row$estimate), 6),
      treatment_se = round(as.numeric(main_row$std.error), 6),
      treatment_df = round(as.numeric(main_row$df), 2),
      treatment_t = round(as.numeric(main_row$statistic), 4),
      treatment_p = as.character(format.pval(as.numeric(main_row$p.value), digits = 4)),
      treatment_conf_low = round(as.numeric(main_row$conf.low), 6),
      treatment_conf_high = round(as.numeric(main_row$conf.high), 6),
      interaction_term = as.character(int_row$term),
      interaction_estimate = round(as.numeric(int_row$estimate), 6),
      interaction_se = round(as.numeric(int_row$std.error), 6),
      interaction_df = round(as.numeric(int_row$df), 2),
      interaction_t = round(as.numeric(int_row$statistic), 4),
      interaction_p = as.character(format.pval(as.numeric(int_row$p.value), digits = 4)),
      interaction_conf_low = round(as.numeric(int_row$conf.low), 6),
      interaction_conf_high = round(as.numeric(int_row$conf.high), 6),
      treatment_omnibus_p = treatment_omnibus_p,
      n_obs = nrow(df),
      n_subjects = n_distinct(df$ID),
      error = FALSE,
      message = NA_character_
    )
  }
  list(summary = treatment_summary, anova = anova_df)
}

summary_list <- vector("list", length(sheets))
anova_list <- vector("list", length(sheets))
for(i in seq_along(sheets)) {
  sh <- sheets[i]
  cat(sprintf("Bearbetar blad %d/%d: %s ...\n", i, length(sheets), sh))
  t0 <- Sys.time()
  res <- tryCatch(fit_lmm_for_sheet(xlsx_path, sh), error = function(e) list(summary = tibble(sheet = sh, error = TRUE, message = e$message), anova = NULL))
  t1 <- Sys.time()
  cat(sprintf("Klar: %s (tid: %.1f s)\n", sh, as.numeric(difftime(t1, t0, units = "secs"))))
  summary_list[[i]] <- res$summary
  anova_list[[i]] <- res$anova
}

results_df <- bind_rows(summary_list)
if(!"treatment_omnibus_p" %in% names(results_df)) results_df$treatment_omnibus_p <- NA_real_

extract_first_p <- function(p_str) {
  if(is.na(p_str)) return(NA_real_)
  first <- strsplit(as.character(p_str), ";")[[1]][1]
  first_num <- suppressWarnings(as.numeric(first))
  if(is.na(first_num)) first_num <- suppressWarnings(as.numeric(gsub(",", ".", first)))
  first_num
}
results_df <- results_df %>%
  mutate(
    treatment_p_num = purrr::map_dbl(treatment_p, extract_first_p),
    interaction_p_num = purrr::map_dbl(interaction_p, extract_first_p),
    treatment_omnibus_p_num = suppressWarnings(as.numeric(.data[["treatment_omnibus_p"]])),
    p_adj_fdr_coef = ifelse(!is.na(treatment_p_num), p.adjust(treatment_p_num, method = "BH"), NA_real_),
    p_adj_fdr_interaction = ifelse(!is.na(interaction_p_num), p.adjust(interaction_p_num, method = "BH"), NA_real_),
    p_adj_fdr_omnibus = ifelse(!is.na(treatment_omnibus_p_num), p.adjust(treatment_omnibus_p_num, method = "BH"), NA_real_)
  ) %>%
  arrange(p_adj_fdr_omnibus)

out_dir <- "V:/"
base_name <- "lmm_treatment_summary.xlsx"
out_xlsx <- file.path(out_dir, base_name)
if(file.exists(out_xlsx)) {
  k <- 2
  repeat {
    candidate <- file.path(out_dir, sub("\\.xlsx$", paste0("_", k, ".xlsx"), base_name))
    if(!file.exists(candidate)) { out_xlsx <- candidate; break }
    k <- k + 1
  }
}

wb <- createWorkbook()
addWorksheet(wb, "treatment_summary")
writeData(wb, "treatment_summary", results_df)

for(i in seq_along(sheets)) {
  sh <- sheets[i]
  an_df <- anova_list[[i]]
  if(!is.null(an_df)) {
    sheet_name <- paste0("ANOVA_", substr(gsub("[^A-Za-z0-9_]", "_", sh), 1, 25))
    orig_name <- sheet_name
    j <- 1
    while(sheet_name %in% names(wb)) {
      j <- j + 1
      sheet_name <- paste0(orig_name, "_", j)
    }
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, an_df, rowNames = FALSE)
  }
}

saveWorkbook(wb, out_xlsx, overwrite = TRUE)
cat("Körning klar.\n")
cat("Antal blad bearbetade:", length(sheets), "\n")
cat("Resultat sparade i:", out_xlsx, "\n")
print(head(results_df, 10))
