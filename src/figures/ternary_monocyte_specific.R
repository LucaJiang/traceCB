source(file.path(Sys.getenv("TRACECB_REPO_ROOT", "."), "src/figures/paths.R"))
# plt f4 ternary with labeled genes

library(ggtern)
library(gridExtra)
library(cowplot)
library(dplyr)
library(colorspace)

target_trait <- "bcx_mon"
target_trait_name <- "BCX Monocyte Counts"
target_celltype <- "Monocytes"
label_gene <- "ENSG00000172543"
label_gene_name <- "CTSW"

result_parh <- figure_path("TRACECB_COLOC_DIR", "directory")
meta_data <-
  jsonlite::fromJSON(figure_path("TRACECB_FIGURE_METADATA"))
save_path <- figure_path("TRACECB_COLOC_FIGURE_DIR", "output")

all_files <-
  coloc_files(result_parh)

all_results <- data.frame()
for (file in all_files) {
  current_data <- read.csv(file)
  if (nrow(current_data) == 0) {
    next
  }
  #   "data/coloc/bcx_mon_QTD000115_NK_cells_coloc.csv"
  filename <- basename(file)
  match_result <- regexec(
    paste0(
      "^",
      target_trait,
      "_(eQTLGen|GTEx)_(QTD\\d+)_",
      target_celltype,
      "_coloc\\.csv$"
    ),
    filename
  )

  if (match_result[[1]][1] != -1) {
    # split the filename by _
    # bcx_mon_(eQTLGen|GTEx)_QTD000115_Monocytes_coloc.csv
    # Indices: 1    2    3        4         5         6
    filename_parts <- strsplit(filename, "_")[[1]]
    qtdid <- filename_parts[4] # Use index 4
    current_data$qtdid <- qtdid
    if (length(all_results) == 0) {
      all_results <- current_data
    } else {
      all_results <- rbind(all_results, current_data)
    }
  }
}
head(all_results)
#  [1] "chr"                    "gene"                   "start"                  "end"
#  [5] "nsnp_eqtl"              "nsnp_gwas"              "n_snp_coloc"            "p_single"
#  [9] "p_gmm_cross"            "p_gmm_cross_tissue"     "pp_h0_single"           "pp_h1_single"
# [13] "pp_h2_single"           "pp_h3_single"           "pp_h0_gmm_cross"        "pp_h1_gmm_cross"
# [17] "pp_h2_gmm_cross"        "pp_h3_gmm_cross"        "pp_h0_gmm_cross_tissue" "pp_h1_gmm_cross_tissue"
# [21] "pp_h2_gmm_cross_tissue" "pp_h3_gmm_cross_tissue" "qtdid"

all_results$h4_improve <-
  all_results$p_traceC - all_results$p_original
all_results$h4_tissue_improve <-
  all_results$p_traceCB - all_results$p_traceC

all_results$h3_improve <-
  all_results$pp_h3_traceC - all_results$pp_h3_original
all_results$h3_improve_tissue <-
  all_results$pp_h3_traceCB - all_results$pp_h3_traceC

# find h3 and h4 improve less than MIN_IMPROVE_THRESHOLD
MIN_IMPROVE_THRESHOLD <- 0.01
all_results <- all_results %>%
  filter(
    h3_improve > MIN_IMPROVE_THRESHOLD |
      h4_improve > MIN_IMPROVE_THRESHOLD
  )

all_results$qtdname <- meta_data$id2name[all_results$qtdid]
all_results$qtdname <- as.factor(unlist(all_results$qtdname))

# Map gene IDs to gene names
gene_name_mapping <- setNames(label_gene_name, label_gene)

# Select genes to label
label_data <- all_results[all_results$gene == label_gene, ]
label_data$gene_name <- gene_name_mapping[label_data$gene]

# Add label mappings
label_name_shorten <- list(
  "Monocytes" = "Monocyte",
  "CD4+T_cells" = "CD4T",
  "CD8+T_cells" = "CD8T",
  "B_cells" = "B",
  "NK_cells" = "NK"
)

apply_tern_settings <- function(p, title, x_col, y_col) {
  # Add temporary columns for labeled points, including z coordinates
  temp_label_data <- label_data
  temp_label_data$plot_x <- temp_label_data[[x_col]]
  temp_label_data$plot_y <- temp_label_data[[y_col]]
  temp_label_data$plot_z <-
    1 - temp_label_data$plot_x - temp_label_data$plot_y

  result <- p + # can not avoid warning
    stat_density_tern(
      aes(alpha = after_stat(level)),
      bdl = 0.15,
      bdl.val = 0.15,
      h = c(2, 2),
      expand = c(2, 2),
      color = "#456aff",
    ) +
    geom_point(size = 0.8) +
    # Highlight labeled genes with open circles in a fixed color
    geom_point(
      data = temp_label_data[temp_label_data$gene_name == label_gene_name, ],
      aes(x = plot_x, y = plot_y, z = plot_z),
      color = "red",
      size = 2,
      shape = 21,
      stroke = 1,
      fill = NA,
      inherit.aes = FALSE
    ) +
    theme_light() +
    theme_nomask() +
    Tlab("", "Coloc") +
    Llab("", "Independent") +
    Rlab("", "Undetermined") +
    theme_showarrows() +
    labs(
      title = title,
      x = "",
      y = "",
      z = ""
    ) +
    theme(
      plot.title = element_text(size = 11),
      plot.margin = margin(-10, -10, -10, -10, unit = "pt"),
      tern.panel.background = element_rect(fill = NA, colour = NA)
    )

  return(result)
}


p1 <- ggtern(
  data = all_results,
  aes(
    x = pp_h3_original,
    y = p_original,
    z = 1 - pp_h3_original - p_original,
    color = qtdname
  )
) %>%
  apply_tern_settings("Original", "pp_h3_original", "p_original") +
  theme(legend.position = "none")
p2 <- ggtern(
  data = all_results,
  aes(
    x = pp_h3_traceC,
    y = p_traceC,
    z = 1 - pp_h3_traceC - p_traceC,
    color = qtdname
  )
) %>%
  apply_tern_settings("traceC", "pp_h3_traceC", "p_traceC") +
  theme(legend.position = "none")
p3 <- ggtern(
  data = all_results,
  aes(
    x = pp_h3_traceCB,
    y = p_traceCB,
    z = 1 - pp_h3_traceCB - p_traceCB,
    color = qtdname
  )
) %>%
  apply_tern_settings(
    "traceCB",
    "pp_h3_traceCB",
    "p_traceCB"
  ) +
  theme(legend.position = "none")

print(p1)
print(p2)
print(p3)

# plots_row <- grid.arrange(p1, p2, p3, ncol = 3)
plots_row <- plot_grid(
  p1,
  p2,
  p3,
  ncol = 3,
  align = "hv",
  rel_widths = c(1, 1, 1),
  axis = "tb",
  hjust = 0,
  vjust = 0
)

# Create the study legend
standalone_legend <-
  ggplot(all_results, aes(x = 1, y = 1, color = qtdname)) +
  geom_point() +
  guides(color = guide_legend(
    title = "Study",
    nrow = 1,
    byrow = TRUE,
    title.position = "left"
  )) +
  theme_void() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    legend.key.size = unit(0.6, "lines"),
    legend.spacing.x = unit(0.1, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  )

# Create the gene-marker legend
gene_legend_plot <- ggplot(
  data.frame(gene = label_gene_name, x = 1, y = 1),
  aes(x = x, y = y, color = gene)
) +
  geom_point(size = 3, shape = 21, stroke = 1.5, fill = NA) +
  scale_color_manual(
    values = setNames("red", label_gene_name),
    name = "Labeled Gene"
  ) +
  guides(color = guide_legend(
    title = "Gene",
    nrow = 1,
    byrow = TRUE,
    title.position = "left",
    override.aes = list(color = "red", size = 3, shape = 21, stroke = 1.5, fill = NA)
  )) +
  theme_void() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10, face = "italic"),
    legend.key.size = unit(0.6, "lines"),
    legend.spacing.x = unit(0.1, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  )
# Extract legends
study_legend <- figure_get_legend(standalone_legend)
gene_legend <- figure_get_legend(gene_legend_plot)

# Combine legends
combined_legend <- plot_grid(
  study_legend,
  gene_legend,
  ncol = 2,
  rel_widths = c(0.7, 0.3), # Set relative widths
  align = "h", # Align horizontally
  axis = "tb" # Align top and bottom
)

# Set the main title
title <- ggdraw() +
  draw_label(
    paste0(
      "Colocalization Results for ",
      target_trait_name,
      " in ",
      target_celltype,
      " Study"
    ),
    size = 14,
    x = 0.5,
    hjust = 0.5,
  )

final_plot <- plot_grid(
  title,
  # Top title
  combined_legend,
  # Combined legend
  plots_row,
  # Three plots
  ncol = 1,
  # Stack vertically
  greedy = TRUE,
  rel_heights = c(0.04, 0.06, 0.40) # Set relative heights
)
print(final_plot)
ggsave(
  filename = paste0(
    save_path,
    "/",
    target_celltype,
    "_",
    target_trait,
    "_coloc_ternary.pdf"
  ),
  plot = final_plot,
  width = 10,
  height = 4,
  dpi = 300,
  units = "in",
  device = "pdf"
)
