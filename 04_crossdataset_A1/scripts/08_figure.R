# A1 step 8: Supplementary Figure — odds ratios of the 18 primary over-representation tests
suppressMessages(library(ggplot2))
S <- commandArgs(trailingOnly = TRUE)[1]; O <- file.path(S, "out")
d <- read.csv(file.path(O, "A1_primary_18.csv"), stringsAsFactors = FALSE)

d$set <- factor(paste0(d$cell, "|", d$treatment, "|", d$direction),
  levels = rev(c("MastCell|Butyrate|down", "MastCell|Butyrate|up",
                 "Macrophage|Butyrate|down", "Macrophage|Butyrate|up",
                 "Macrophage|Propionate|down", "Macrophage|Propionate|up")),
  labels = rev(c("Mast cell, butyrate, down", "Mast cell, butyrate, up",
                 "Macrophage, butyrate, down", "Macrophage, butyrate, up",
                 "Macrophage, propionate, down", "Macrophage, propionate, up")))
d$panel <- factor(d$zhang_set, levels = c("E3", "E4", "E5"),
  labels = c("E3: threshold-associated transcripts", "E4: Fc\u03b3R-mediated phagocytosis module",
             "E5: TLR signaling module"))
fs <- d$FDR_BH < 0.05; ps <- d$perm_FDR_BH < 0.05
d$class <- factor(ifelse(fs & ps, "Fisher and permutation FDR < 0.05",
                  ifelse(fs, "Fisher FDR < 0.05 only",
                  ifelse(ps, "Permutation FDR < 0.05 only", "Neither"))),
  levels = c("Fisher and permutation FDR < 0.05", "Fisher FDR < 0.05 only",
             "Permutation FDR < 0.05 only", "Neither"))
d$lab <- sprintf("%d / %.1f", d$x, d$expected)

cols   <- c("Fisher and permutation FDR < 0.05" = "#257de0", "Fisher FDR < 0.05 only" = "#f47230",
            "Permutation FDR < 0.05 only" = "#00b894", "Neither" = "#9c9c9c")
shapes <- c("Fisher and permutation FDR < 0.05" = 21, "Fisher FDR < 0.05 only" = 24,
            "Permutation FDR < 0.05 only" = 23, "Neither" = 1)
xmax <- 4.6
p <- ggplot(d, aes(x = OR, y = set)) +
  geom_vline(xintercept = 1, colour = "#5a5a5a", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = pmax(OR_lo95, 0.2), xmax = pmin(OR_hi95, xmax)), height = 0, colour = "#5a5a5a", linewidth = 0.4) +
  geom_point(aes(fill = class, shape = class, colour = class), size = 2.8, stroke = 0.6) +
  geom_text(aes(x = xmax * 1.12, label = lab), hjust = 0, size = 2.6, colour = "#2b2b2b") +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4"),
                limits = c(0.2, xmax * 2.3), expand = c(0, 0)) +
  scale_fill_manual(values = cols, name = NULL, drop = FALSE) +
  scale_colour_manual(values = c(cols[1:3], Neither = "#7a7a7a"), name = NULL, drop = FALSE) +
  scale_shape_manual(values = shapes, name = NULL, drop = FALSE) +
  facet_wrap(~ panel, ncol = 1) +
  labs(x = "Odds ratio (95% CI, log scale)", y = NULL,
       caption = "Numbers at right: observed overlap / expected overlap") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#e6e6e6", linewidth = 0.3),
        strip.text = element_text(face = "bold", hjust = 0, size = 8.5),
        legend.position = "bottom", legend.text = element_text(size = 7.5),
        plot.caption = element_text(size = 7, colour = "#5a5a5a", hjust = 0),
        plot.background = element_rect(fill = "white", colour = NA)) +
  guides(fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2), colour = guide_legend(nrow = 2))
ggsave(file.path(O, "FigS_A1_enrichment.pdf"), p, width = 6.3, height = 6.2, device = cairo_pdf)
ggsave(file.path(O, "FigS_A1_enrichment.png"), p, width = 6.3, height = 6.2, dpi = 300, bg = "white", type = "cairo")
cat("saved\n"); print(table(d$class))
