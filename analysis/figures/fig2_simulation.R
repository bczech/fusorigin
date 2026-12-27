# Fig. 2: sensitivity on simulated rearrangements by junction type, tumour depth and DNA technology.
# Usage: Rscript fig2_simulation.R sim_eval.tsv figures
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
d <- read.delim(args[1], stringsAsFactors = FALSE)
types <- c(translocation = "translocation", inversion = "inversion", deletion = "deletion > 30 kb",
           deletion_small = "deletion 1.5-20 kb", duplication = "tandem duplication", insertion = "insertion 50-500 bp",
           chain = "chain via 1-5 kb segment")
d <- d[d$type %in% names(types), ]
s <- aggregate(at_truth ~ tech + depth + type, d, function(x) c(k = sum(x), n = length(x)))
s <- data.frame(s[, 1:3], k = s$at_truth[, "k"], n = s$at_truth[, "n"])
s$sens <- s$k / s$n
s$type <- factor(types[s$type], levels = types)
s$tech <- factor(ifelse(s$tech == "hifi", "HiFi", "ONT"), levels = c("HiFi", "ONT"))
ink <- "#3d3d3a"
p <- ggplot(s, aes(depth, sens, colour = tech)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.6) +
  facet_wrap(~type, nrow = 2) +
  scale_colour_manual(values = c(HiFi = "#2a78d6", ONT = "#e8762c"), name = NULL) +
  scale_x_continuous(breaks = c(5, 10, 20, 30)) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
  labs(x = "tumour DNA depth (x)", y = "junctions recovered") +
  theme_minimal(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        strip.text = element_text(colour = ink, hjust = 0), axis.text = element_text(colour = ink),
        legend.position = c(0.88, 0.2))
ggsave(file.path(args[2], "fig2_simulation.pdf"), p, width = 17, height = 8, units = "cm", device = cairo_pdf)
ggsave(file.path(args[2], "fig2_simulation.png"), p, width = 17, height = 8, units = "cm", dpi = 300, bg = "white")
ggsave(file.path(args[2], "fig2_simulation.tiff"), p, width = 17, height = 8, units = "cm", dpi = 600, compression = "lzw", bg = "white")
