# Fig. 1: schematic of fusorigin (search windows from the RNA read, junction types, outputs).
# Usage: Rscript fig1_overview.R figures
library(ggplot2)
library(patchwork)

out <- commandArgs(trailingOnly = TRUE)[1]
colA <- "#257de0"
colB <- "#f47230"
grey <- "#9e9e9e"
ink <- "#333333"

base <- theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0, margin = margin(b = 4)),
        plot.margin = margin(6, 6, 6, 6))

# a: RNA read and the two loci with oriented search windows
read <- rbind(data.frame(x = c(5, 6.5, 8), gene = "A"), data.frame(x = c(10.5, 12), gene = "B"))
win <- data.frame(xmin = c(7.9, 11.8), xmax = c(10.2, 15.3), gene = c("A", "B"))
pa <- ggplot() +
  annotate("text", x = 0.2, y = 2.2, label = "RNA read", hjust = 0, size = 3, colour = ink) +
  geom_segment(aes(x = 5, xend = 12, y = 2.2, yend = 2.2), colour = ink, linewidth = 0.3) +
  geom_rect(data = read, aes(xmin = x - 0.6, xmax = x + 0.6, ymin = 1.95, ymax = 2.45, fill = gene)) +
  geom_segment(aes(x = 9.25, xend = 9.25, y = 1.8, yend = 2.6), linetype = "dashed", colour = ink, linewidth = 0.3) +
  annotate("text", x = 9.25, y = 2.85, label = "RNA breakpoint", size = 2.8, colour = ink) +
  annotate("text", x = 0.2, y = 0, label = "tumour DNA", hjust = 0, size = 3, colour = ink) +
  geom_rect(data = win, aes(xmin = xmin, xmax = xmax, ymin = -0.5, ymax = 0.5, fill = gene), alpha = 0.15) +
  geom_segment(aes(x = 3, xend = 10.4, y = 0, yend = 0), colour = ink, linewidth = 0.4) +
  geom_segment(aes(x = 11.4, xend = 18.5, y = 0, yend = 0), colour = ink, linewidth = 0.4) +
  geom_rect(aes(xmin = 3.6, xmax = 9.2, ymin = -0.15, ymax = 0.15), fill = colA) +
  geom_rect(aes(xmin = 12.8, xmax = 17.8, ymin = -0.15, ymax = 0.15), fill = colB) +
  geom_segment(aes(x = c(8.4, 15.1), xend = c(8.4, 15.1), y = -0.3, yend = 0.3), linetype = "dashed", colour = ink, linewidth = 0.3) +
  geom_curve(aes(x = 9.6, y = 0.55, xend = 13.6, yend = 0.55), curvature = -0.35, colour = ink, linewidth = 0.35,
             arrow = arrow(length = unit(1.5, "mm"), type = "closed")) +
  annotate("text", x = 11.6, y = 1.35, label = "DNA junction reads", size = 2.6, colour = ink) +
  annotate("text", x = 6.4, y = -0.8, label = "gene A", size = 2.8, colour = colA, fontface = "italic") +
  annotate("text", x = 15.3, y = -0.8, label = "gene B", size = 2.8, colour = colB, fontface = "italic") +
  annotate("text", x = 9.05, y = -0.8, label = "window A", size = 2.6, colour = ink) +
  annotate("text", x = 13.55, y = -0.8, label = "window B", size = 2.6, colour = ink) +
  annotate("text", x = 0.2, y = -1.35, hjust = 0, size = 2.6, colour = ink,
           label = "Each window runs from the RNA breakpoint (dashed) over the part of the gene lost from the transcript, + 200 kb (max. 500 kb).") +
  scale_fill_manual(values = c(A = colA, B = colB), guide = "none") +
  coord_cartesian(xlim = c(0, 19), ylim = c(-1.5, 3)) +
  labs(title = "a  DNA search windows oriented by the RNA alignment") + base

# b: junction types (each a read drawn as segments)
seg <- function(y, parts) do.call(rbind, lapply(seq_along(parts), function(i) data.frame(y = y, xmin = as.numeric(parts[[i]][1]), xmax = as.numeric(parts[[i]][2]), part = parts[[i]][3])))
types <- rbind(
  seg(4, list(c(1, 4.9, "A"), c(5.1, 9, "B"))),
  seg(3, list(c(1, 4.2, "A"), c(5.8, 9, "B"))),
  seg(2, list(c(1, 4.6, "A"), c(4.6, 5.4, "ins"), c(5.4, 9, "B"))),
  seg(1, list(c(1, 3.8, "A"), c(3.8, 6.2, "other"), c(6.2, 9, "B"))))
labs_b <- data.frame(y = 4:1, lab = c("direct: two alignments of one read", "deletion: one alignment, gap \u2265 1 kb", "insertion: \u2265 50 bp between alignments", "chain through other segments"))
pb <- ggplot(types) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.18, ymax = y + 0.18, fill = part)) +
  geom_segment(data = data.frame(y = 3), aes(x = 4.2, xend = 5.8, y = y, yend = y), colour = ink, linewidth = 0.4) +
  geom_text(data = labs_b, aes(x = 9.6, y = y, label = lab), hjust = 0, size = 2.8, colour = ink) +
  scale_fill_manual(values = c(A = colA, B = colB, ins = "#6a4ce2", other = grey), guide = "none") +
  coord_cartesian(xlim = c(0.5, 19), ylim = c(0.5, 4.5)) +
  labs(title = "b  DNA junction types (\u2265 3 reads)") + base

# c: origin and haplotype
snp <- data.frame(x = c(2, 3.3, 4.4, 6, 7.2, 8.5), hap = c(1, 2, 1, 1, 2, 1))
pc <- ggplot() +
  geom_segment(aes(x = 1, xend = 9, y = 3, yend = 3), colour = ink, linewidth = 0.3) +
  geom_rect(aes(xmin = 1, xmax = 5, ymin = 2.85, ymax = 3.15), fill = colA) +
  geom_rect(aes(xmin = 5, xmax = 9, ymin = 2.85, ymax = 3.15), fill = colB) +
  geom_point(data = snp, aes(x = x, y = 3, shape = factor(hap)), size = 2, colour = ink, fill = "white", stroke = 0.5) +
  scale_shape_manual(values = c(`1` = 21, `2` = 16), guide = "none") +
  annotate("text", x = 9.6, y = 3, label = "phased SNPs on DNA junction and RNA reads \u2192 haplotype", hjust = 0, size = 2.8, colour = ink) +
  annotate("text", x = 1, y = 2, label = "matched normal DNA: 0 junction reads and \u2265 5 covering \u2192 somatic; \u2265 2 \u2192 germline; 1 \u2192 ambiguous", hjust = 0, size = 2.8, colour = ink) +
  annotate("text", x = 1, y = 1.3, label = "no normal: population SV (HGSVC3) or two copies of one segmental duplication \u2192 likely germline", hjust = 0, size = 2.8, colour = ink) +
  annotate("text", x = 1, y = 0.6, label = "no DNA junction: read-through candidate or RNA-only call", hjust = 0, size = 2.8, colour = ink) +
  coord_cartesian(xlim = c(0.5, 19), ylim = c(0.3, 3.4)) +
  labs(title = "c  Origin, haplotype and class") + base

p <- pa / pb / pc + plot_layout(heights = c(1.3, 1, 0.9))
ggsave(file.path(out, "fig1_overview.pdf"), p, width = 7, height = 6.4, device = cairo_pdf)
ggsave(file.path(out, "fig1_overview.tiff"), p, width = 7, height = 6.4, dpi = 600, compression = "lzw", bg = "white")
ggsave(file.path(out, "fig1_overview.png"), p, width = 7, height = 6.4, dpi = 200, bg = "white")
