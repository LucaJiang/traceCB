source(file.path(Sys.getenv("TRACECB_REPO_ROOT", "."), "src/figures/paths.R"))
# plot Locuszoom use Grch 37/hg19

# ----- H3K27ac -----
library(rtracklayer)
library(ggplot2)
library(gggenes)
library(colorspace)
library(gridExtra)
library(GenomicFeatures)
library(locuszoomr)
library(EnsDb.Hsapiens.v75)
library(ggtext) # Add ggtext package to support rich text
data(SLE_gwas_sub) # data from locuszoomr package

save.path <- figure_path("TRACECB_FIGURE_DIR", "output")
# Import bigWig data
base.path <- figure_path("TRACECB_LOCUS_TRACK_DIR", "directory")
meta_data <- jsonlite::fromJSON(figure_path("TRACECB_FIGURE_METADATA"))
celltype_colors <- meta_data$celltype_colors
color_mapping <- c(
  "B" = darken(celltype_colors$B_cells, amount = 0.4),
  "Mon" = darken(celltype_colors$Monocytes, amount = 0.4),
  "NK" = darken(celltype_colors$NK_cells, amount = 0.4),
  "CD4T" = darken(celltype_colors$`CD4+T_cells`, amount = 0.4),
  "CD8T" = darken(celltype_colors$`CD8+T_cells`, amount = 0.4)
)


plot_locuszoom <- function(gene_names, gene_infos, chrs, start_positions, end_positions, track_maxrow = 6) {
  window_size <- 100000 # 100kb window size
  regions <-
    paste0(
      "chr",
      chrs,
      ":",
      start_positions - window_size,
      "-",
      end_positions + window_size
    )

  # load metadata.json

  # color_mapping <- c(
  #   "B" = celltype_colors$B_cells,
  #   "Mon" = celltype_colors$Monocytes,
  #   "NK" = celltype_colors$NK_cells,
  #   "CD4T" = celltype_colors$`CD4+T_cells`,
  #   "CD8T" = celltype_colors$`CD8+T_cells`
  # )

  # Create cell type label mapping(use expression)
  celltype_labels <- c(
    "B" = "B~cells",
    "Mon" = "Monocytes",
    "NK" = "NK~cells",
    "CD4T" = "CD4^'+'~T~cells",
    "CD8T" = "CD8^'+'~T~cells"
  )

  for (i in 1:length(regions)) {
    region <- GRanges(regions[i])
    gene_name <- gene_names[i]
    selected_gene <- Sys.getenv("TRACECB_LOCUS_GENE", "")
    if (nzchar(selected_gene) && gene_name != selected_gene) next
    gene_info <- gene_infos[i]
    ### --------------------------
    ### Part 1: Signal Peak Plot
    ### --------------------------
    # From ENCODE https://www.encodeproject.org/search/?type=File&searchTerm=H3K27ac+CD4+positive+T+cell&file_type=bigWig&biosample_ontology.cell_slims=CD4%2B+T+cell
    b <-
      import(file.path(base.path, "B_ENCFF701BIL.bigWig"), which = region)
    monocytes <-
      import(file.path(base.path, "MON_ENCFF840HBF.bigWig"), which = region)
    cd4 <-
      import(file.path(base.path, "CD4_ENCFF357NOB.bigWig"), which = region)
    cd8 <-
      import(file.path(base.path, "CD8_ENCFF455UVQ.bigWig"), which = region)
    nk <-
      import(file.path(base.path, "NK_ENCFF473CXT.bigWig"), which = region)

    # Create plotting data frame
    plot_data <- rbind(
      data.frame(
        position = start(b),
        signal = score(b),
        cell = "B"
      ),
      data.frame(
        position = start(monocytes),
        signal = score(monocytes),
        cell = "Mon"
      ),
      data.frame(
        position = start(nk),
        signal = score(nk),
        cell = "NK"
      ),
      data.frame(
        position = start(cd4),
        signal = score(cd4),
        cell = "CD4T"
      ),
      data.frame(
        position = start(cd8),
        signal = score(cd8),
        cell = "CD8T"
      )
    )
    plot_data$cell <-
      factor(plot_data$cell, levels = names(color_mapping))
    signal_plot <-
      ggplot(plot_data, aes(x = position / 1e6, y = signal)) +
      geom_line(aes(color = cell), linewidth = 0.6, alpha = 1) +
      scale_color_manual(values = color_mapping) +
      facet_grid(cell ~ .,
        scales = "fixed", switch = "y",
        labeller = as_labeller(celltype_labels, default = label_parsed)
      ) +
      xlab("") +
      ylab("H3K27ac Signal Intensity") +
      # theme_minimal() +
      # ggtitle(gene_name) +
      theme(
        strip.text.y.left = element_text(
          angle = 0,
          hjust = 0.5,
          margin = margin(r = 0, l = 0) # Reduce label right margin
        ),
        strip.background.y = element_blank(),
        # Reduce label left and right margins),
        legend.position = "none",
        # Remove legend, because facet already shows the label
        panel.spacing.y = unit(0.2, "lines"),
        # Reduce subplot spacing
        axis.text.y = element_blank(),
        # Remove y-axis tick text
        axis.ticks.y = element_blank(),
        # Remove y-axis tick lines
        # axis.text.x = element_blank(),
        # Remove x-axis tick text
        # axis.ticks.x = element_blank(),
        # Remove x-axis tick lines
        # strip.background = element_blank(),
        strip.switch.pad.grid = unit(0, "pt"),
        # Reduce spacing in switch mode
        panel.grid.minor = element_blank(),
        # Remove minor grid lines
        panel.grid.major = element_blank(),
        # Remove major grid lines
        panel.background = element_blank(),
        # Remove panel background
        plot.margin = margin(
          t = 2,
          r = 5,
          b = 0,
          l = 5,
          unit = "pt"
        )
      )
    # The two supplementary H3K27ac panels include the numerical signal axis.
    if (gene_name %in% c("KCNN4", "MDFIC")) {
      signal_breaks <- if (gene_name == "KCNN4") c(0, 150, 300) else c(0, 60, 120)
      signal_plot <- signal_plot +
        scale_y_continuous(name = NULL, position = "right", breaks = signal_breaks,
                          limits = c(0, max(signal_breaks, plot_data$signal)),
                          sec.axis = dup_axis(breaks = NULL,
                            name = expression("H3K27ac Signal: " * -log[10](P)))) +
        theme(axis.text.y = element_text(size = 9),
              axis.ticks.y = element_line(linewidth = 0.3),
              axis.title.y.left = element_text(size = 10),
              axis.title.y.right = element_blank())
    }
    print(signal_plot)
    ggsave(
      paste0(save.path, "/", gene_name, "_H3K27ac_signal.pdf"),
      plot = signal_plot,
      width = 10,
      height = 3.5, # Reduce height
      dpi = 300,
      device = "pdf"
    )
    # ---------------------
    ### Part 2: Gene Structure Plot
    ### ---------------------
    # Use locuszoomr package to plot gene structure
    loc <-
      locus(
        SLE_gwas_sub,
        gene = gene_name,
        flank = window_size,
        LD = "r2",
        ens_db = "EnsDb.Hsapiens.v75"
      )
    track <-
      gg_genetracks(
        loc,
        maxrows = track_maxrow,
        filter_gene_biotype = "protein_coding",
        cex.text = 1.2, highlight = gene_name, italics = TRUE
      ) +
      theme(
        axis.text.x = element_text(size = 14),
        axis.title.x = element_text(size = 14),
        plot.margin = margin(t = 0, r = 5, b = 2, l = 5, unit = "pt") # Reduce top margin
      )

    # Assemble the original signal and annotation panels in manuscript order.
    genomic_limits <- c(start_positions[i] - window_size,
                        end_positions[i] + window_size) / 1e6
    signal_plot <- signal_plot +
      coord_cartesian(xlim = genomic_limits)
    track <- track + coord_cartesian(xlim = genomic_limits)
    combined_plot <- cowplot::plot_grid(
      signal_plot, track, ncol = 1, rel_heights = c(4, 2),
      align = "v", axis = "lr"
    )
    ggsave(
      paste0(save.path, "/", gene_name, "_H3K27ac.pdf"),
      plot = combined_plot, width = 10, height = 6, device = "pdf"
    )

    # Save plot
    ggsave(
      paste0(save.path, "/", gene_name, "_genetrack.pdf"),
      plot = track,
      width = 12,
      height = 2, # Appropriately reduce total height
      dpi = 300,
      device = "pdf"
    )
  }
}

# genes to plot
gene_names <- c("CTSW")
gene_infos <- c(
  "ENSG00000172543, 11: 65,647,280-65,651,212"
)
chrs <- c(11) # chromosomes for the genes
start_positions <- c(65647280) # start positions for the genes
end_positions <- c(65651212) # end positions for the genes
plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 5)

# genes to plot
gene_names <- c("MDFIC")
gene_infos <- c(
  "ENSG00000135272, 7: 114,562,209-114,659,256"
)
chrs <- c(7) # chromosomes for the genes
start_positions <- c(114562209) # start positions for the genes
end_positions <- c(114659256) # end positions for the genes
plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 10)

# # gene to plot
# gene_names <- c("PAG1")
# gene_infos <- c(
#   "ENSG00000076641, 8: 81,880,045-82,024,303"
# )
# chrs <- c(8) # chromosomes for the genes
# start_positions <- c(81880045) # start positions for the genes
# end_positions <- c(82024303) # end positions for the genes
# plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 10)

# gene to plot
gene_names <- c("KCNN4")
gene_infos <- c(
  "ENSG00000104783, 19: 44,270,685-44,285,409"
)
chrs <- c(19) # chromosomes for the genes
start_positions <- c(44270685) # start positions for the genes
end_positions <- c(44285409) # end positions for the genes
plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 10)

# # gene to plot
# gene_names <- c("BCL6")
# gene_infos <- c(
#   "ENSG00000113916, 3: 187,439,165-187,463,515"
# )
# chrs <- c(3) # chromosomes for the genes
# start_positions <- c(187439165) # start positions for the genes
# end_positions <- c(187463515) # end positions for the genes
# plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 10)

# # gene to plot
# gene_names <- c("CD14")
# gene_infos <- c(
#   "ENSG00000170458, 5: 140,011,313-140,013,286"
# )
# chrs <- c(5) # chromosomes for the genes
# start_positions <- c(140011313) # start positions for the genes
# end_positions <- c(140013286) # end positions for the genes
# plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 10)

# # gene to plot
# gene_names <- c("ZYX")
# gene_infos <- c(
#   "ENSG00000159840, 7: 143,078,173-143,088,204"
# )
# chrs <- c(7) # chromosomes for the genes
# start_positions <- c(143078173) # start positions for the genes
# end_positions <- c(143088204) # end positions for the genes
# plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 10)

# # gene to plot
# gene_names <- c("CTDP1")
# gene_infos <- c(
#   "ENSG00000060069, 18: 77,439,801-77,514,510"
# )
# chrs <- c(18) # chromosomes for the genes
# start_positions <- c(77439801) # start positions for the genes
# end_positions <- c(77514510) # end positions for the genes
# plot_locuszoom(gene_names, gene_infos, chrs, start_positions, end_positions, 5)
