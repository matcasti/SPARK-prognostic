# ==============================================================================
# R/report/style.R -- one look for every figure (same conventions as the SPARK manuscript: sans text, light grid, colour-blind-safe palette, vector output).
# ==============================================================================
FEATURE_GROUP_LABELS <- c(G0 = "Clinical baseline", G1 = "Conventional HRV", G2 = "SPARK parameters", G3 = "SPARK latent states", G4 = "STATE descriptors")
FEATURE_GROUP_COLOURS <- c(G0 = "#555555", G1 = "#0072B2", G2 = "#D55E00", G3 = "#009E73", G4 = "#CC79A7")

# print sizes as in the main figures: 7-pt text, 6.5-pt tick labels, short bold headings
theme_icu <- function(base_size = 7) theme_minimal(base_size = base_size) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.25), axis.line = element_line(colour = "grey35", linewidth = 0.3),
        axis.ticks = element_line(colour = "grey35", linewidth = 0.25), axis.text = element_text(colour = "grey20", size = base_size - 0.5), strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "bottom", legend.key.size = grid::unit(3, "mm"), plot.title = element_text(face = "bold", size = base_size + 0.5), plot.subtitle = element_text(colour = "grey30", size = base_size - 0.5),
        plot.title.position = "plot", plot.margin = margin(3, 4, 3, 3))
