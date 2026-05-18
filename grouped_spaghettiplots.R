library(tidyverse)
library(readxl)

df <- read_excel(
  "...xlsx",
  sheet = "Combined"
)


groups <- list(
  
  ceramider = c(
    "Cer(d18:1/18:0)","Cer(d18:1/22:0)","Cer(d18:1/23:0)",
    "Cer(d18:1/24:0)","Cer(d18:1/24:1)","Cer(d18:1/25:0)",
    "Cer(d42:1)"
  ),
  
  fosfolipider = c(
    "LPC(16:0)","LPC(18:0)","LPC(18:1)","LPC(18:2)",
    "PC(32:1)","PC(34:2)","PC(36:2)"
  ),
  
  FFA_mattade = c(
    "Decanoic_acid","Dodecanoic_acid","myristic_acid",
    "Octanoic_acid","palmitic_acid","stearic_acid"
  ),
  
  FFA_enkelom = c(
    "C16:1","oleic_acid"
  ),
  
  FFA_flerom = c(
    "Arachidonic_acid","C18:2(1)","C20:5",
    "C22:6","Linolenic_acid"
  ),
  
  Acylcarnitiner = c(
    "9-decaenoylcarnitine(C10:1-Car)",
    "acetylcarnitine",
    "Butyrylcarnitine",
    "Decanoyl-carnitine",
    "Hexanoylcarnitine",
    "hexadecenoylcarnitine(C16:1-Car)",
    "L-Carnitine",
    "Myristoyl-L-carnitine",
    "octadecadienylcarnitine(C18:2-Car)",
    "octadecenoylcarnitine(C18:1-Car)",
    "Palmitoylcarnitine"
  ),
  
  Mikrobiota_relaterade = c(
    "2-Hydroxybutyric_acid",
    "Indole-3-propionic_acid",
    "Lactic_acid",
    "p-Cresol_sulfate"
  ),
  
  Gallsyror = c(
    "CA","CDCA","DCA","GCA","GCDCA",
    "GDCA","GUDCA","LCA","TCA","TDCA","UDCA"
  )
)


FFA_flerom_subgroups <- list(
  Omega3 = c("C20:5","C22:6","Linolenic_acid"),
  Omega6 = c("Arachidonic_acid","C18:2(1)")
)

fosfolipider_subgroups <- list(
  LPC = c("LPC(16:0)","LPC(18:0)","LPC(18:1)","LPC(18:2)"),
  PC  = c("PC(32:1)","PC(34:2)","PC(36:2)")
)

groups <- c(
  groups,
  FFA_flerom_subgroups,
  fosfolipider_subgroups
)


output_dir <- "V:/Group_spaghetti_plots"

dir.create(output_dir, showWarnings = FALSE)


pretty_group_name <- function(name) {
  
  name <- gsub("_", " ", name)
  
  if(name == "FFA mattade") {
    name <- "Saturated FFA"
  }
  
  if(name == "FFA enkelom") {
    name <- "Monounsaturated FFA"
  }
  
  if(name == "FFA flerom") {
    name <- "Polyunsaturated FFA"
  }
  
  if(name == "Acylcarnitiner") {
    name <- "Acylcarnitines"
  }
  
  if(name == "ceramider") {
    name <- "Ceramides"
  }
  
  if(name == "fosfolipider") {
    name <- "Phospholipids"
  }
  
  if(name == "Gallsyror") {
    name <- "Bile acids"
  }
  
  if(name == "Mikrobiota relaterade") {
    name <- "Microbiome related"
  }
  
  return(name)
}


for(group_name in names(groups)) {
  
  metabolites <- groups[[group_name]]
  
  
  temp <- df %>%
    select(ID, Treatment)
  
  
  baseline_sum <- rep(0, nrow(df))
  outcome_sum  <- rep(0, nrow(df))
  
  for(met in metabolites) {
    
    baseline_col <- paste0(met, "_baseline_log2")
    outcome_col  <- paste0(met, "_outcome_log2")
    
    baseline_sum <- baseline_sum + df[[baseline_col]]
    outcome_sum  <- outcome_sum + df[[outcome_col]]
  }
  
  
  temp <- temp %>%
    mutate(
      Baseline_sum = baseline_sum,
      Outcome_sum  = outcome_sum,
      Delta = Outcome_sum - Baseline_sum
    )
  
  
  temp$Treatment <- factor(
    temp$Treatment,
    levels = c("A", "B"),
    labels = c("Placebo", "Intervention")
  )
  
  
  pretty_name <- pretty_group_name(group_name)
  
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
    paste0(safe_name, "_group_spaghetti.png")
  )
  
  
  ggsave(
    filename,
    plot = p,
    width = 6,
    height = 5,
    dpi = 300
  )
}