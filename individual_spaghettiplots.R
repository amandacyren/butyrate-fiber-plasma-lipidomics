

library(tidyverse)
library(readxl)


df <- read_excel(
  "...xlsx",
  sheet = "Combined"
)


baseline_cols <- names(df) %>%
  str_subset("_baseline_log2$")

metabolites <- baseline_cols %>%
  str_remove("_baseline_log2$")


output_dir <- "V:/Spaghetti_plots_Absolutfinal"

dir.create(output_dir, showWarnings = FALSE)


pretty_metabolite_name <- function(met) {
  
  # Specialfall
  if (met == "TRIG") {
    return("Triglycerides")
  }
  
  if (met == "Kolesterol") {
    return("Cholesterol")
  }
  
  # Ersätt underscore med mellanslag
  met <- gsub("_", " ", met)
  
  return(met)
}


for (met in metabolites) {
  
  
  baseline_col <- paste0(met, "_baseline_log2")
  outcome_col  <- paste0(met, "_outcome_log2")
  
  
  temp <- df %>%
    select(
      ID,
      Period,
      Treatment,
      all_of(baseline_col),
      all_of(outcome_col)
    ) %>%
    mutate(
      Delta = .data[[outcome_col]] - .data[[baseline_col]]
    ) %>%
    select(ID, Treatment, Delta)
  
  
  temp$Treatment <- factor(
    temp$Treatment,
    levels = c("A", "B"),
    labels = c("Placebo", "Intervention")
  )
  
  
  pretty_name <- pretty_metabolite_name(met)
  
  
  y_label <- bquote(Delta ~ .(pretty_name) ~ (log[2]))
  
  p <- ggplot(
    temp,
    aes(
      x = Treatment,
      y = Delta,
      group = ID
    )
  ) +
    
    geom_line(alpha = 0.5) +
    
    geom_point(size = 2) +
    
    theme_bw(base_size = 14) +
    
    labs(
      x = "",
      y = y_label
    ) +
    
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_blank()
    )
  
  safe_name <- gsub("[/(): ]", "_", pretty_name)
  
  filename <- file.path(
    output_dir,
    paste0(safe_name, "_spaghetti.png")
  )
  
  
  ggsave(
    filename,
    plot = p,
    width = 6,
    height = 5,
    dpi = 300
  )
}
