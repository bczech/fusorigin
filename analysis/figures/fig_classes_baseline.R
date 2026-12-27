# Fig. 3 (event classes and DNA junction types per line) and Fig. 4 (fusorigin junctions found by SV callers).
# Inputs: <results>/normal/<line>.tsv (fusorigin run) and <results>/baseline2/<line>.tsv (baseline_compare.py).
# Usage: Rscript fig_classes_baseline.R <results dir> <figures dir>

library(ggplot2)
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
res <- args[1]
out <- args[2]

lines <- c("HCC1954", "HCC1395", "H1437", "HCC1937", "H2009", "Hs578T", "SKBR3")
line_labels <- c(lines[-7], "SK-BR-3")

class_levels <- c("somatic_sv", "germline_sv", "dna_supported", "no_dna_junction")
class_labels <- c("somatic SV", "germline SV", "DNA junction, no normal", "no DNA junction")
class_colors <- c("#257de0", "#f47230", "#f2a600", "#bdbdbd")
type_levels <- c("direct", "deletion", "insertion", "chain")
type_labels <- c("direct", "deletion", "insertion", "chain")
type_colors <- c("#008a17", "#ee7fac", "#6a4ce2", "#00b894")

theme_fig <- theme_minimal(base_size = 8) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        axis.line.x = element_line(colour = "#666666", linewidth = 0.3),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.size = unit(3, "mm"), plot.title = element_text(size = 9))

read_events <- function(line) {
  x <- read.delim(file.path(res, "normal", paste0(line, ".tsv")), na.strings = "NA", comment.char = "#")
  x <- x[!duplicated(x$event), ]
  x$line <- line
  x
}
ev <- do.call(rbind, lapply(lines, read_events))
ev$line <- factor(ev$line, levels = rev(lines), labels = rev(line_labels))
ev$class <- factor(ev$class, levels = class_levels, labels = class_labels)

stacked <- function(d, fill_var, colors, xlab, title) {
  counts <- as.data.frame(table(line = d$line, fill = d[[fill_var]]))
  counts <- counts[counts$Freq > 0, ]
  dark <- levels(d[[fill_var]])[colors %in% c("#257de0", "#008a17", "#6a4ce2")]
  counts$ink <- ifelse(counts$fill %in% dark, "white", "#191919")
  ggplot(counts, aes(x = Freq, y = line, fill = fill)) +
    geom_col(width = 0.62, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = ifelse(Freq >= 4, Freq, ""), colour = ink, group = fill),
              position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.4) +
    scale_colour_identity() +
    scale_fill_manual(values = setNames(colors, levels(d[[fill_var]])), breaks = levels(d[[fill_var]])) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
    guides(fill = guide_legend(nrow = 2)) +
    labs(x = xlab, y = NULL, title = title) +
    theme_fig
}

pa <- stacked(ev, "class", class_colors, "fusion events", "a  Origin of fusion events")
dj <- ev[ev$class != "no DNA junction", ]
dj$type <- factor(dj$dna_type, levels = type_levels, labels = type_labels)
pb <- stacked(dj, "type", type_colors, "events with a DNA junction", "b  DNA junction type") +
  theme(axis.text.y = element_blank())
fig2 <- pa + pb + plot_layout(widths = c(1.6, 1))
ggsave(file.path(out, "fig3_classes.pdf"), fig2, width = 18, height = 7.5, units = "cm")
ggsave(file.path(out, "fig3_classes.png"), fig2, width = 18, height = 7.5, units = "cm", dpi = 300, bg = "white")
ggsave(file.path(out, "fig3_classes.tiff"), fig2, width = 18, height = 7.5, units = "cm", dpi = 600, compression = "lzw", bg = "white")

read_cmp <- function(line) {
  x <- read.delim(file.path(res, "baseline2", paste0(line, ".tsv")), colClasses = "character")
  x[, c("line", "event", "class", "fusorigin_type", "severus", "sniffles")]
}
cmp <- do.call(rbind, lapply(lines, read_cmp))
cmp <- cmp[cmp$class != "no_dna_junction", ]
found <- function(x) x != "-" & !startsWith(x, "far")
sev <- found(cmp$severus)
snf <- found(cmp$sniffles)
cmp$found <- ifelse(sev & snf, "both", ifelse(sev, "Severus only", ifelse(snf, "Sniffles2 only", "neither")))
found_levels <- c("both", "Severus only", "Sniffles2 only", "neither")
n_type <- table(factor(cmp$fusorigin_type, levels = type_levels))
cmp$type <- factor(cmp$fusorigin_type, levels = type_levels, labels = paste0(type_labels, " (n=", n_type, ")"))
cmp$found <- factor(cmp$found, levels = found_levels)
counts <- as.data.frame(table(type = cmp$type, found = cmp$found))
counts <- counts[counts$Freq > 0, ]
counts$ink <- ifelse(counts$found %in% c("both", "Severus only"), "white", "#191919")
fig3 <- ggplot(counts, aes(x = Freq, y = type, fill = found)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(Freq >= 3, Freq, ""), colour = ink, group = found),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.4) +
  scale_colour_identity() +
  scale_fill_manual(values = c("both" = "#257de0", "Severus only" = "#6a4ce2", "Sniffles2 only" = "#f47230",
                               "neither" = "#bdbdbd"), breaks = found_levels) +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = "fusorigin DNA junctions", y = NULL) +
  theme_fig
ggsave(file.path(out, "fig4_callers.pdf"), fig3, width = 12, height = 5.5, units = "cm")
ggsave(file.path(out, "fig4_callers.png"), fig3, width = 12, height = 5.5, units = "cm", dpi = 300, bg = "white")
ggsave(file.path(out, "fig4_callers.tiff"), fig3, width = 12, height = 5.5, units = "cm", dpi = 600, compression = "lzw", bg = "white")
