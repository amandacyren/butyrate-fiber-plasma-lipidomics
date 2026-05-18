library(tidyverse)
library(lme4)
library(emmeans)
library(openxlsx)
library(readxl)


data_path <- "...xlsx"

dat <- read_excel(data_path, sheet = "Combined") %>%
  mutate(
    ID        = factor(ID),
    Period    = factor(Period),
    Treatment = factor(Treatment)
  )


groups <- list(
  ceramider = c("Cer(d18:1/18:0)","Cer(d18:1/22:0)","Cer(d18:1/23:0)",
                "Cer(d18:1/24:0)","Cer(d18:1/24:1)","Cer(d18:1/25:0)","Cer(d42:1)"),
  
  fosfolipider = c("LPC(16:0)","LPC(18:0)","LPC(18:1)","LPC(18:2)",
                   "PC(32:1)","PC(34:2)","PC(36:2)"),
  
  FFA_mattade = c("Decanoic_acid","Dodecanoic_acid","myristic_acid",
                  "Octanoic_acid","palmitic_acid","stearic_acid"),
  
  FFA_enkelom = c("C16:1","oleic_acid"),
  
  FFA_flerom = c("Arachidonic_acid","C18:2(1)","C20:5",
                 "C22:6","Linolenic_acid"),
  
  Acylcarnitiner = c("9-decaenoylcarnitine(C10:1-Car)",
                     "acetylcarnitine",
                     "Butyrylcarnitine",
                     "Decanoyl-carnitine",
                     "Hexanoylcarnitine",
                     "hexadecenoylcarnitine(C16:1-Car)",
                     "L-Carnitine",
                     "Myristoyl-L-carnitine",
                     "octadecadienylcarnitine(C18:2-Car)",
                     "octadecenoylcarnitine(C18:1-Car)",
                     "Palmitoylcarnitine"),
  
  Mikrobiota_relaterade = c("2-Hydroxybutyric_acid",
                            "Indole-3-propionic_acid",
                            "Lactic_acid",
                            "p-Cresol_sulfate"),
  
  Gallsyror = c("CA","CDCA","DCA","GCA","GCDCA",
                "GDCA","GUDCA","LCA","TCA","TDCA","UDCA")
)


FFA_flerom_subgroups <- list(
  Omega3 = c("C20:5","C22:6","Linolenic_acid"),
  Omega6 = c("Arachidonic_acid","C18:2(1)")
)

fosfolipider_subgroups <- list(
  LPC = c("LPC(16:0)","LPC(18:0)","LPC(18:1)","LPC(18:2)"),
  PC  = c("PC(32:1)","PC(34:2)","PC(36:2)")
)


make_long_group <- function(dat, metab_names) {
  
  existing <- metab_names[
    metab_names %in%
      gsub("_baseline_log2", "",
           grep("_baseline_log2$", names(dat), value = TRUE))
  ]
  
  if (length(existing) == 0) return(NULL)
  
  base_cols <- paste0(existing, "_baseline_log2")
  out_cols  <- paste0(existing, "_outcome_log2")
  
  long <- dat %>%
    select(
      ID, Period, Treatment, BMI, Age,
      all_of(base_cols),
      all_of(out_cols)
    ) %>%
    pivot_longer(
      cols = c(all_of(base_cols), all_of(out_cols)),
      names_to = c("metabolite", ".value"),
      names_pattern = "(.*)_(baseline|outcome)_log2"
    ) %>%
    rename(
      baseline_log2 = baseline,
      outcome_log2  = outcome
    ) %>%
    mutate(
      metabolite = factor(metabolite)
    )
  
  return(long)
}


run_models <- function(long_dat, group_name) {
  
  ## Full modell för Treatment
  m_full <- lmer(
    outcome_log2 ~ baseline_log2 + Treatment*Period + BMI + Age +
      (1 | ID) +
      (0 + Treatment | ID) +
      (1 | metabolite),
    data = long_dat,
    REML = FALSE
  )
  
  ## Reducerad modell
  m_red <- lmer(
    outcome_log2 ~ baseline_log2 + Period + BMI + Age +
      (1 | ID) +
      (0 + Treatment | ID) +
      (1 | metabolite),
    data = long_dat,
    REML = FALSE
  )
  
  ## Modell utan interaktion
  m_no_int <- lmer(
    outcome_log2 ~ baseline_log2 + Treatment + Period + BMI + Age +
      (1 | ID) +
      (0 + Treatment | ID) +
      (1 | metabolite),
    data = long_dat,
    REML = FALSE
  )
  
  ## Singular fit check
  singular_full <- isSingular(m_full)
  
  ## LRT
  an <- anova(m_red, m_full)
  an_int <- anova(m_no_int, m_full)
  
  lrt_res <- data.frame(
    group                 = group_name,
    n_metabolites         = length(unique(long_dat$metabolite)),
    singular_fit          = singular_full,
    LRT_stat              = an$Chisq[2],
    df                    = an$Df[2],
    p_value               = an$`Pr(>Chisq)`[2],
    LRT_interaction_stat  = an_int$Chisq[2],
    interaction_df        = an_int$Df[2],
    p_value_interaction   = an_int$`Pr(>Chisq)`[2]
  )
  
  ## emmeans
  emm <- emmeans(m_full, ~ Treatment)
  
  contr <- contrast(
    emm,
    method = list("B - A" = c(-1, 1))
  )
  
  emm_res <- summary(contr, infer = TRUE) %>%
    as.data.frame()
  
  emm_res$group <- group_name
  
  return(list(
    lrt = lrt_res,
    emm = emm_res
  ))
}


lrt_summary <- list()
emmeans_raw <- list()

for (g in names(groups)) {
  
  cat("Bearbetar grupp:", g, "\n")
  
  ## Huvudgrupp
  long_g <- make_long_group(dat, groups[[g]])
  
  if (!is.null(long_g)) {
    
    res <- run_models(long_g, g)
    
    lrt_summary[[g]] <- res$lrt
    emmeans_raw[[g]] <- res$emm
    
  } else {
    
    cat("Inga matchande metaboliter för grupp:", g, "\n")
  }
  
  ## Subgrupper för FFA_flerom
  if (g == "FFA_flerom") {
    
    for (sg in names(FFA_flerom_subgroups)) {
      
      subgroup_name <- paste0(g, ":", sg)
      
      cat("Bearbetar subgrupp:", subgroup_name, "\n")
      
      long_sg <- make_long_group(dat, FFA_flerom_subgroups[[sg]])
      
      if (!is.null(long_sg)) {
        
        res <- run_models(long_sg, subgroup_name)
        
        lrt_summary[[subgroup_name]] <- res$lrt
        emmeans_raw[[subgroup_name]] <- res$emm
        
      } else {
        
        cat("Inga matchande metaboliter för:", subgroup_name, "\n")
      }
    }
  }
  
  ## Subgrupper för fosfolipider
  if (g == "fosfolipider") {
    
    for (sg in names(fosfolipider_subgroups)) {
      
      subgroup_name <- paste0(g, ":", sg)
      
      cat("Bearbetar subgrupp:", subgroup_name, "\n")
      
      long_sg <- make_long_group(dat, fosfolipider_subgroups[[sg]])
      
      if (!is.null(long_sg)) {
        
        res <- run_models(long_sg, subgroup_name)
        
        lrt_summary[[subgroup_name]] <- res$lrt
        emmeans_raw[[subgroup_name]] <- res$emm
        
      } else {
        
        cat("Inga matchande metaboliter för:", subgroup_name, "\n")
      }
    }
  }
}


lrt_out <- bind_rows(lrt_summary)

emm_out <- bind_rows(emmeans_raw)

## FDR-korrigering
emm_out$p.value.FDR <- p.adjust(
  emm_out$p.value,
  method = "fdr"
)


out_path <- "V:/Combined_FA_Final.xlsx"

wb <- createWorkbook()

addWorksheet(wb, "LRT_summary")
writeData(wb, "LRT_summary", lrt_out)

addWorksheet(wb, "Group_effect_CI")
writeData(wb, "Group_effect_CI", emm_out)

saveWorkbook(
  wb,
  out_path,
  overwrite = TRUE
)

cat("\nKlart!\n")
cat("Resultat sparade i:\n")
cat(out_path, "\n")