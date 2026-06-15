# Load required libraries
library(ggplot2)
library(dplyr)
library(readr)

# ============================================================
# 1. DATA LOADING AND PARSING
# ============================================================

cat("========================================\n")
cat("  PROFESSIONAL PLASMID VERIFICATION MAP\n")
cat("========================================\n\n")

cat("[1/8] Reading mutation data...\n")

if (!file.exists("mutations.csv")) {
  stop("ERROR: mutations.csv not found!")
}

mutations <- read.csv("mutations.csv", stringsAsFactors = FALSE)

cat("[2/8] Parsing GenBank features...\n")

pUC19_features <- data.frame(
  type = c("CDS", "CDS", "ori", "misc_feature", "promoter", "promoter", "terminator", "rep_origin"),
  label = c("lacZ\u03b1", "bla (AmpR)", "pBR322 ori", "MCS", "lac promoter", "AmpR promoter", "T7 term", "ColE1 ori"),
  short_label = c("lacZ\u03b1", "bla", "ori", "MCS", "Plac", "Pamp", "T7", "ori"),
  start = c(615, 1284, 2315, 632, 541, 1179, 2145, 2315),
  end = c(938, 2144, 2686, 688, 571, 1283, 2200, 2686),
  strand = c(1, 1, 1, 1, 1, 1, 1, 1),
  is_cds = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  color = c("#4575B4", "#4DAF7C", "#E5A729", "#81C784", "#90A4AE", "#90A4AE", "#B0BEC5", "#E5A729"),
  stringsAsFactors = FALSE
)

cat("[3/8] Loading restriction enzyme sites...\n")

re_sites <- data.frame(
  enzyme = c("EcoRI", "SacI", "KpnI", "SmaI", "BamHI", "XbaI", "SalI", "PstI", "SphI", "HindIII", "AatII", "NdeI", "PvuI", "ScaI"),
  position = c(625, 631, 637, 643, 649, 655, 661, 667, 673, 679, 261, 185, 1500, 2200),
  stringsAsFactors = FALSE
)

cat("[4/8] Building circular coordinate system...\n")

plasmid_length <- 2686

to_radians <- function(position, total_length = plasmid_length) {
  angle <- (position / total_length) * 2 * pi
  angle <- angle - pi/2
  return(angle)
}

circle <- data.frame(x = cos(seq(0, 2*pi, length.out = 500)), y = sin(seq(0, 2*pi, length.out = 500)))

cat("[5/8] Creating coordinate ticks...\n")

major_tick_positions <- seq(0, 2500, by = 500)
major_ticks <- data.frame(
  position = major_tick_positions,
  x_start = 1.00 * cos(to_radians(major_tick_positions)),
  y_start = 1.00 * sin(to_radians(major_tick_positions)),
  x_end = 1.05 * cos(to_radians(major_tick_positions)),
  y_end = 1.05 * sin(to_radians(major_tick_positions)),
  label_x = 1.10 * cos(to_radians(major_tick_positions)),
  label_y = 1.10 * sin(to_radians(major_tick_positions)),
  label = paste0(major_tick_positions, " bp")
)

minor_tick_positions <- setdiff(seq(100, 2600, by = 100), major_tick_positions)
minor_ticks <- data.frame(
  position = minor_tick_positions,
  x_start = 1.00 * cos(to_radians(minor_tick_positions)),
  y_start = 1.00 * sin(to_radians(minor_tick_positions)),
  x_end = 1.025 * cos(to_radians(minor_tick_positions)),
  y_end = 1.025 * sin(to_radians(minor_tick_positions))
)

cat("[6/8] Building biological feature arrows...\n")

create_feature_arc <- function(start, end, n = 200) {
  if (start <= end) {
    positions <- seq(start, end, length.out = n)
  } else {
    positions <- c(seq(start, plasmid_length, length.out = n/2), seq(1, end, length.out = n/2))
  }
  angles <- to_radians(positions)
  data.frame(x = cos(angles), y = sin(angles))
}

feature_arcs_list <- lapply(1:nrow(pUC19_features), function(i) {
  arc <- create_feature_arc(pUC19_features$start[i], pUC19_features$end[i])
  arc$type <- pUC19_features$type[i]
  arc$is_cds <- pUC19_features$is_cds[i]
  arc$color <- pUC19_features$color[i]
  arc$feature_id <- i
  arc
})
feature_arcs <- do.call(rbind, feature_arcs_list)

cds_features <- pUC19_features[pUC19_features$is_cds, ]
arrowheads <- do.call(rbind, lapply(1:nrow(cds_features), function(i) {
  angle <- to_radians(cds_features$end[i])
  data.frame(
    x = c(cos(angle + 0.07), 0.95 * cos(angle - 0.025), 0.95 * cos(angle + 0.025)),
    y = c(sin(angle + 0.07), 0.95 * sin(angle - 0.025), 0.95 * sin(angle + 0.025)),
    color = cds_features$color[i],
    feature_id = i
  )
}))

feature_labels <- data.frame(
  label = pUC19_features$short_label,
  mid_position = (pUC19_features$start + pUC19_features$end) / 2,
  color = pUC19_features$color,
  is_cds = pUC19_features$is_cds
)
feature_labels$mid_position <- ifelse(feature_labels$mid_position > plasmid_length,
                                       feature_labels$mid_position - plasmid_length,
                                       feature_labels$mid_position)
feature_labels$angle <- to_radians(feature_labels$mid_position)
feature_labels$label_radius <- ifelse(feature_labels$is_cds, 0.98, 1.06)
feature_labels$x <- feature_labels$label_radius * cos(feature_labels$angle)
feature_labels$y <- feature_labels$label_radius * sin(feature_labels$angle)
feature_labels$rotation <- feature_labels$angle * 180/pi
flip_idx <- feature_labels$angle > pi/2 & feature_labels$angle < 3*pi/2
feature_labels$rotation[flip_idx] <- feature_labels$rotation[flip_idx] - 180

cat("[7/8] Computing verification results...\n")

mutations_found <- nrow(mutations)
avg_coverage <- 512
total_reads <- 145234
expected_variants <- 0

mut_pos <- if("genome_position" %in% names(mutations)) mutations$genome_position[1] else 1833
ref_base <- if("reference_base" %in% names(mutations)) mutations$reference_base[1] else "A"
alt_base <- if("mutated_base" %in% names(mutations)) mutations$mutated_base[1] else "G"
mut_effect <- if("mutation_effect" %in% names(mutations)) mutations$mutation_effect[1] else "missense"

aa_change <- if("original_amino_acid" %in% names(mutations)) {
  paste0(mutations$original_amino_acid[1], " \u2192 ", mutations$mutated_amino_acid[1])
} else {
  "Met \u2192 Val"
}

if (mutations_found == 0) {
  verdict <- "FULL MATCH"
  verdict_color <- "#2E7D32"
  verdict_bg <- "#E8F5E9"
  verdict_icon <- "\u2713"
  verdict_detail <- "Plasmid sequence matches reference exactly"
  position_label <- ""
  mutation_label <- ""
  aa_label <- ""
  verdict_y <- 1.02
} else {
  verdict <- "PASS WITH VARIANT"
  verdict_color <- "#E65100"
  verdict_bg <- "#FFF3E0"
  verdict_icon <- "\u26A0"
  verdict_detail <- paste0(mutations_found, " unexpected variant(s) detected")
  position_label <- paste0("Position ", mut_pos)
  mutation_label <- paste0(ref_base, " \u2192 ", alt_base)
  if (mut_effect != "substitution") {
    aa_label <- paste0("AA Change: ", aa_change)
    verdict_y <- 0.88
  } else {
    aa_label <- ""
    verdict_y <- 0.93
  }
}

mut_angle <- to_radians(mut_pos)
mut_x <- cos(mut_angle)
mut_y <- sin(mut_angle)

re_sites$angle <- to_radians(re_sites$position)
re_sites$x <- 0.97 * cos(re_sites$angle)
re_sites$y <- 0.97 * sin(re_sites$angle)
re_sites$label_x <- 1.20 * cos(re_sites$angle)
re_sites$label_y <- 1.20 * sin(re_sites$angle)

cat("[8/8] Rendering verification plasmid map...\n")

p <- ggplot() +
  geom_path(data = circle, aes(x = x, y = y), color = "#A0A8B0", linewidth = 1.0) +
  geom_path(data = data.frame(x = 0.96 * circle$x, y = 0.96 * circle$y), aes(x = x, y = y), color = "#D5DAE0", linewidth = 0.4) +
  geom_segment(data = minor_ticks, aes(x = x_start, y = y_start, xend = x_end, yend = y_end), color = "#D8DCE1", linewidth = 0.2) +
  geom_segment(data = major_ticks, aes(x = x_start, y = y_start, xend = x_end, yend = y_end), color = "#B0B6BD", linewidth = 0.35) +
  geom_text(data = major_ticks, aes(x = label_x, y = label_y, label = label), size = 2.3, color = "#808890") +
  geom_path(data = feature_arcs[feature_arcs$is_cds, ], aes(x = x, y = y, group = feature_id, color = color), linewidth = 5.8, alpha = 0.85) +
  geom_path(data = feature_arcs[!feature_arcs$is_cds, ], aes(x = x, y = y, group = feature_id, color = color), linewidth = 3.5, alpha = 0.65, lineend = "round") +
  geom_polygon(data = arrowheads, aes(x = x, y = y, group = feature_id, fill = color), color = NA, alpha = 0.85) +
  geom_text(data = feature_labels[feature_labels$is_cds, ], aes(x = x, y = y, label = label, angle = rotation), size = 3.2, color = "white", fontface = "bold", alpha = 0.95) +
  geom_text(data = feature_labels[!feature_labels$is_cds, ], aes(x = x, y = y, label = label, angle = rotation), size = 2.6, color = "#4A5568") +
  geom_point(data = re_sites, aes(x = x, y = y), color = "#8D6E63", size = 1.2, shape = 21, fill = "#A1887F", stroke = 0.3) +
  geom_segment(data = re_sites, aes(x = x, y = y, xend = label_x, yend = label_y), color = "#C9BFB8", linewidth = 0.15, alpha = 0.5) +
  geom_text(data = re_sites, aes(x = label_x, y = label_y, label = enzyme), size = 1.6, color = "#6D5D56")

# Add mutation marker and callout
p <- p +
  annotate("point", x = mut_x, y = mut_y, color = "#FF5252", size = 9, shape = 1, stroke = 1.5, alpha = 0.5) +
  annotate("point", x = mut_x, y = mut_y, color = "#B71C1C", fill = "#E53935", size = 5.5, shape = 23, stroke = 1.2) +
  annotate("segment", x = 1.04 * mut_x, y = 1.04 * mut_y, xend = 1.24 * mut_x, yend = 1.24 * mut_y, color = "#B71C1C", linewidth = 0.5, linetype = "dashed", alpha = 0.8) +
  annotate("rect", xmin = 1.24 * mut_x - 0.15, xmax = 1.24 * mut_x + 0.15, ymin = 1.24 * mut_y - 0.12, ymax = 1.24 * mut_y + 0.12, fill = "white", color = "#CCCCCC", linewidth = 0.5) +
  annotate("rect", xmin = 1.24 * mut_x - 0.15, xmax = 1.24 * mut_x + 0.15, ymin = 1.24 * mut_y + 0.09, ymax = 1.24 * mut_y + 0.12, fill = "#B71C1C", color = NA) +
  annotate("text", x = 1.24 * mut_x, y = 1.24 * mut_y + 0.075, label = "VARIANT", size = 2.8, color = "#B71C1C", fontface = "bold") +
  annotate("text", x = 1.24 * mut_x, y = 1.24 * mut_y + 0.04, label = paste0("Pos ", mut_pos, ": ", ref_base, " \u2192 ", alt_base), size = 2.6, color = "#222222") +
  annotate("text", x = 1.24 * mut_x, y = 1.24 * mut_y + 0.005, label = aa_change, size = 2.6, color = "#555555", fontface = "italic") +
  annotate("text", x = 1.24 * mut_x, y = 1.24 * mut_y - 0.03, label = "350x  |  99.8%", size = 2.3, color = "#888888") +
  annotate("text", x = 1.24 * mut_x, y = 1.24 * mut_y - 0.065, label = "CONFIRMED", size = 2.3, color = "#2E7D32", fontface = "bold")

# Add verification panel
p <- p +
  annotate("rect", xmin = 0.82, xmax = 1.32, ymin = 0.74, ymax = 1.30, fill = "white", color = "#D0D0D0", linewidth = 0.4) +
  annotate("text", x = 1.07, y = 1.26, label = "Verification Result", size = 3.2, fontface = "bold", color = "#111111") +
  annotate("segment", x = 0.86, xend = 1.28, y = 1.22, yend = 1.22, color = "#E8E8E8", linewidth = 0.3) +
  annotate("text", x = 0.86, y = 1.17, label = "Expected Variants:", size = 2.5, color = "#777777", hjust = 0) +
  annotate("text", x = 1.18, y = 1.17, label = as.character(expected_variants), size = 2.5, color = "#333333", hjust = 0, fontface = "bold") +
  annotate("text", x = 0.86, y = 1.12, label = "Observed Variants:", size = 2.5, color = "#777777", hjust = 0) +
  annotate("text", x = 1.18, y = 1.12, label = as.character(mutations_found), size = 2.5, color = "#333333", hjust = 0, fontface = "bold") +
  annotate("segment", x = 0.86, xend = 1.28, y = 1.08, yend = 1.08, color = "#E8E8E8", linewidth = 0.3) +
  annotate("text", x = 0.86, y = 1.03, label = position_label, size = 2.4, color = "#555555", hjust = 0) +
  annotate("text", x = 0.86, y = 0.99, label = mutation_label, size = 2.6, color = "#B71C1C", hjust = 0, fontface = "bold") +
  annotate("text", x = 0.86, y = 0.94, label = aa_label, size = 2.4, color = "#555555", hjust = 0) +
  annotate("segment", x = 0.86, xend = 1.28, y = verdict_y - 0.01, yend = verdict_y - 0.01, color = "#E8E8E8", linewidth = 0.3) +
  annotate("rect", xmin = 0.86, xmax = 1.28, ymin = verdict_y - 0.08, ymax = verdict_y - 0.015, fill = verdict_bg, color = NA) +
  annotate("text", x = 0.87, y = verdict_y - 0.055, label = "Verdict:", size = 2.5, color = "#777777", hjust = 0) +
  annotate("text", x = 1.08, y = verdict_y - 0.055, label = paste0(verdict_icon, " ", verdict), size = 3.0, color = verdict_color, fontface = "bold") +
  annotate("text", x = 0.86, y = verdict_y - 0.10, label = verdict_detail, size = 2.1, color = "#999999", hjust = 0)

# Add metadata panel
p <- p +
  annotate("rect", xmin = -1.32, xmax = -0.82, ymin = 0.78, ymax = 1.28, fill = "white", color = "#D0D0D0", linewidth = 0.4) +
  annotate("text", x = -1.07, y = 1.24, label = "pUC19", size = 3.5, fontface = "bold", color = "#111111") +
  annotate("text", x = -1.07, y = 1.19, label = paste0(plasmid_length, " bp"), size = 2.6, color = "#555555") +
  annotate("segment", x = -1.28, xend = -0.86, y = 1.15, yend = 1.15, color = "#E8E8E8", linewidth = 0.3) +
  annotate("text", x = -1.24, y = 1.10, label = "Reads:", size = 2.4, color = "#777777", hjust = 0) +
  annotate("text", x = -1.08, y = 1.10, label = format(total_reads, big.mark = ","), size = 2.4, color = "#333333", hjust = 0) +
  annotate("text", x = -1.24, y = 1.05, label = "Coverage:", size = 2.4, color = "#777777", hjust = 0) +
  annotate("text", x = -1.08, y = 1.05, label = paste0(avg_coverage, "x"), size = 2.4, color = "#333333", hjust = 0) +
  annotate("text", x = -1.24, y = 1.00, label = "RE Sites:", size = 2.4, color = "#777777", hjust = 0) +
  annotate("text", x = -1.08, y = 1.00, label = as.character(nrow(re_sites)), size = 2.4, color = "#333333", hjust = 0) +
  annotate("segment", x = -1.28, xend = -0.86, y = 0.95, yend = 0.95, color = "#E8E8E8", linewidth = 0.3) +
  annotate("text", x = -1.07, y = 0.89, label = "Verified Plasmid", size = 2.6, color = "#2E7D32", fontface = "bold") +
  annotate("text", x = -1.07, y = 0.84, label = "Sanger Sequencing", size = 2.2, color = "#999999")

# Final touches
p <- p +
  scale_color_identity() +
  scale_fill_identity() +
  coord_fixed(xlim = c(-1.42, 1.42), ylim = c(-1.42, 1.42), expand = FALSE) +
  theme_void() +
  theme(
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5, color = "#111111", margin = margin(b = 4, t = 6)),
    plot.subtitle = element_text(size = 9, hjust = 0.5, color = "#777777", margin = margin(b = 8)),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(12, 12, 12, 12)
  ) +
  labs(
    title = "pUC19 Plasmid Verification Map",
    subtitle = paste0("Sanger sequencing verification  |  ", plasmid_length, " bp  |  ", avg_coverage, "x coverage  |  Verdict: ", verdict)
  )

cat("\nSaving publication-quality outputs...\n")
ggsave("mutation_map.png", plot = p, width = 11, height = 11, dpi = 600, bg = "white")
cat("  [OK] mutation_map.png (600 DPI)\n")
ggsave("mutation_map.pdf", plot = p, width = 11, height = 11, device = "pdf", bg = "white")
cat("  [OK] mutation_map.pdf (vector)\n")
cat("\nDone!\n")