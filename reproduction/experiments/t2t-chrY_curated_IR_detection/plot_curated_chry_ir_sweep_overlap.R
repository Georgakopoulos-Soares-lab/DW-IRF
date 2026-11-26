#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

root <- Sys.getenv("DWIRF_REPO_ROOT", unset = getwd())
out_dir <- file.path(root, "experiments/t2t-chrY_curated_IR_detection")
plot_dir <- file.path(out_dir, "plots_png")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

curated <- read.delim(
  file.path(out_dir, "curated_chry_ir_t2t_coordinates.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
calls <- read.delim(
  file.path(out_dir, "curated_chry_ir_overlapping_sweep_calls_80pct_arm_overlap_kept.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
summary <- read.delim(
  file.path(out_dir, "curated_chry_ir_overlap_summary.tsv"),
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

num_cols <- c(
  "left_start", "left_end", "right_start", "right_end", "left_len", "right_len",
  "mean_arm_len", "spacer_len", "span_start", "span_end", "plot_start", "plot_end"
)
for (col in intersect(num_cols, names(curated))) curated[[col]] <- as.numeric(curated[[col]])

call_num_cols <- c(
  "left_start", "left_end", "right_start", "right_end", "mean_arm_len", "min_arm_len",
  "spacer_len", "identity", "indel_pct", "score", "plot_page", "plot_rank",
  "curated_left_arm_pct_covered_by_this_ir", "curated_right_arm_pct_covered_by_this_ir"
)
for (col in intersect(call_num_cols, names(calls))) calls[[col]] <- as.numeric(calls[[col]])

format_bp <- function(x) {
  ifelse(
    x >= 1e6,
    sprintf("%.2f Mb", x / 1e6),
    ifelse(x >= 1e3, sprintf("%.1f kb", x / 1e3), sprintf("%d bp", as.integer(x)))
  )
}

plot_one_page <- function(ir_id, page_id) {
  cdat <- curated[curated$official_ir_id == ir_id, ][1, ]
  sdat <- summary[summary$official_ir_id == ir_id, ][1, ]
  page_calls <- calls[calls$official_ir_id == ir_id & calls$plot_page == page_id, ]
  page_calls <- page_calls[order(-page_calls$mean_arm_len, -page_calls$score), ]
  page_calls$page_y <- seq_len(nrow(page_calls)) + 1

  curated_arms <- data.frame(
    y = c(1, 1),
    source = c("curated", "curated"),
    arm = c("curated left arm", "curated right arm"),
    start = c(cdat$left_start, cdat$right_start),
    end = c(cdat$left_end, cdat$right_end),
    label = c("curated left", "curated right"),
    stringsAsFactors = FALSE
  )

  if (nrow(page_calls) > 0) {
    call_arms <- rbind(
      data.frame(
        y = page_calls$page_y,
        source = "DW-IRF full sweep",
        arm = "found left arm",
        start = page_calls$left_start,
        end = page_calls$left_end,
        label = page_calls$raw_call_id,
        mean_arm_len = page_calls$mean_arm_len,
        stringsAsFactors = FALSE
      ),
      data.frame(
        y = page_calls$page_y,
        source = "DW-IRF full sweep",
        arm = "found right arm",
        start = page_calls$right_start,
        end = page_calls$right_end,
        label = page_calls$raw_call_id,
        mean_arm_len = page_calls$mean_arm_len,
        stringsAsFactors = FALSE
      )
    )
  } else {
    call_arms <- data.frame(
      y = numeric(),
      source = character(),
      arm = character(),
      start = numeric(),
      end = numeric(),
      label = character(),
      mean_arm_len = numeric(),
      stringsAsFactors = FALSE
    )
  }

  arms <- rbind(
    data.frame(
      y = curated_arms$y,
      source = curated_arms$source,
      arm = curated_arms$arm,
      start = curated_arms$start,
      end = curated_arms$end,
      label = curated_arms$label,
      mean_arm_len = NA_real_,
      stringsAsFactors = FALSE
    ),
    call_arms
  )
  arms$start_mb <- arms$start / 1e6
  arms$end_mb <- arms$end / 1e6

  y_breaks <- c(1, page_calls$page_y)
  y_labels <- c(
    sprintf("%s curated", ir_id),
    if (nrow(page_calls) > 0) {
      sprintf(
        "%02d  %s  arm %s  cov %.2f%%/%.2f%%",
        seq_len(nrow(page_calls)),
        page_calls$raw_call_id,
        format_bp(page_calls$mean_arm_len),
        page_calls$curated_left_arm_pct_covered_by_this_ir,
        page_calls$curated_right_arm_pct_covered_by_this_ir
      )
    } else {
      character()
    }
  )

  page_count <- max(1, as.numeric(sdat$pages))
  p <- ggplot(
    arms,
    aes(x = start_mb, xend = end_mb, y = y, yend = y, color = arm, linewidth = source)
  ) +
    geom_segment(lineend = "round") +
    scale_x_continuous(
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_reverse(
      breaks = y_breaks,
      labels = y_labels,
      limits = c(max(c(2, y_breaks)) + 0.8, 0.3),
      expand = c(0, 0)
    ) +
    scale_color_manual(
      values = c(
        "curated left arm" = "#1B4F72",
        "curated right arm" = "#7F1D1D",
        "found left arm" = "#2C6FBB",
        "found right arm" = "#D95F02"
      )
    ) +
    scale_linewidth_manual(values = c("curated" = 2.0, "DW-IRF full sweep" = 0.9)) +
    coord_cartesian(xlim = c(cdat$plot_start / 1e6, cdat$plot_end / 1e6), clip = "on") +
    labs(
      title = sprintf("%s curated chrY IR region vs full-genome DW-IRF calls", ir_id),
      subtitle = sprintf(
        "Curated: %s, arms %s / %s, spacer %s. Calls: %d before filter, %d kept, %d removed. Union cov: %.2f%%/%.2f%%. Page %d of %d.",
        cdat$classification,
        format_bp(cdat$left_len),
        format_bp(cdat$right_len),
        format_bp(cdat$spacer_len),
        as.integer(sdat$overlapping_sweep_calls_before_80pct_filter),
        as.integer(sdat$sweep_calls_kept_after_80pct_filter),
        as.integer(sdat$sweep_calls_removed_by_80pct_filter),
        as.numeric(sdat$top_ir_union_coverage_left_arm_pct),
        as.numeric(sdat$top_ir_union_coverage_right_arm_pct),
        page_id,
        page_count
      ),
      x = "chrY coordinate (Mb)",
      y = NULL,
      color = NULL,
      linewidth = NULL
    ) +
    guides(linewidth = "none") +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9.5),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.text.y = element_text(size = 6.7, hjust = 1),
      legend.position = "bottom",
      plot.margin = margin(8, 18, 8, 8)
    )

  p
}

manifest <- data.frame(
  official_ir_id = character(),
  page = integer(),
  png = character(),
  stringsAsFactors = FALSE
)

pdf_path <- file.path(out_dir, "curated_chry_ir_sweep_overlap_zoom_maps.pdf")
pdf(pdf_path, width = 14.5, height = 8.5, onefile = TRUE)
for (ir_id in curated$official_ir_id) {
  pages <- max(1, summary$pages[summary$official_ir_id == ir_id])
  for (page_id in seq_len(pages)) {
    p <- plot_one_page(ir_id, page_id)
    print(p)
    png_path <- file.path(plot_dir, sprintf("%s_sweep_overlap_zoom_page_%02d.png", ir_id, page_id))
    ggsave(png_path, p, width = 14.5, height = 8.5, dpi = 220)
    manifest <- rbind(
      manifest,
      data.frame(
        official_ir_id = ir_id,
        page = page_id,
        png = png_path,
        stringsAsFactors = FALSE
      )
    )
  }
}
dev.off()

manifest$pdf <- pdf_path
write.table(
  manifest,
  file.path(out_dir, "plot_manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Wrote: ", pdf_path)
message("Wrote PNG pages under: ", plot_dir)
