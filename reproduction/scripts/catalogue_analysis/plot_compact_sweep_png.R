#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: plot_compact_sweep_png.R <compact_root> <outdir>", call. = FALSE)
}

root <- normalizePath(args[[1]], mustWork = TRUE)
outdir <- args[[2]]
plot_dir <- file.path(outdir, "plots_png")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

chroms <- c(
  "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9",
  "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17",
  "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM"
)

theme <- list(
  bg = "white",
  fg = "#1F2933",
  axis = "#243447",
  grid_major = "#D8DEE6",
  grid_minor = "#EEF2F5",
  dot = adjustcolor("#1D5F8A", alpha.f = 0.20),
  dot_outline = adjustcolor("#0F3D5E", alpha.f = 0.10),
  arm_fill = adjustcolor("#2A7F62", alpha.f = 0.82),
  spacer_fill = adjustcolor("#B66A1E", alpha.f = 0.82),
  bar_border = "white",
  title = "#111827"
)

read_ir_table <- function(path) {
  read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    colClasses = c(
      raw_call_id = "NULL",
      D = "NULL",
      W = "NULL",
      interval_size = "NULL",
      chrom = "character",
      left_start = "NULL",
      left_end = "NULL",
      right_start = "NULL",
      right_end = "NULL",
      arm_len_left = "NULL",
      arm_len_right = "NULL",
      min_arm_len = "NULL",
      mean_arm_len = "numeric",
      spacer_len = "numeric",
      identity = "NULL",
      indel_pct = "NULL",
      score = "NULL",
      orientation = "NULL",
      source_run = "NULL",
      source_line_id = "NULL",
      contained_filter_status = "NULL"
    )
  )
}

table_path_for <- function(chrom) {
  file.path(root, "dup_cache_only", chrom, "tables", "all_arm1000_contained_filtered_compact.tsv")
}

available <- chroms[file.exists(vapply(chroms, table_path_for, character(1)))]

global_arm_min <- Inf
global_arm_max <- 0
global_spacer_max <- 1
for (chrom in available) {
  dat <- read_ir_table(table_path_for(chrom))
  dat <- dat[is.finite(dat$mean_arm_len) & dat$mean_arm_len > 0 & is.finite(dat$spacer_len) & dat$spacer_len >= 0, ]
  if (nrow(dat) == 0) next
  global_arm_min <- min(global_arm_min, dat$mean_arm_len)
  global_arm_max <- max(global_arm_max, dat$mean_arm_len)
  global_spacer_max <- max(global_spacer_max, dat$spacer_len + 1)
}

if (!is.finite(global_arm_min)) {
  stop("No retained IR rows found.", call. = FALSE)
}

nice_log_floor <- function(x) {
  x <- max(1, x)
  base <- 10 ^ floor(log10(x))
  mult <- x / base
  nice_mult <- if (mult <= 1) 1 else if (mult <= 2) 2 else if (mult <= 5) 5 else 10
  nice_mult * base
}

nice_log_ceiling <- function(x) {
  x <- max(1, x)
  base <- 10 ^ floor(log10(x))
  mult <- x / base
  nice_mult <- if (mult <= 1) 1 else if (mult <= 2) 2 else if (mult <= 5) 5 else 10
  nice_mult * base
}

pow_floor <- function(x) 10 ^ floor(log10(max(1, x)))
pow_ceil <- nice_log_ceiling
arm_xlim <- c(pow_floor(global_arm_min), pow_ceil(global_arm_max))
spacer_xlim <- c(1, pow_ceil(global_spacer_max))
arm_breaks <- 10 ^ seq(log10(arm_xlim[1]), log10(arm_xlim[2]), length.out = 55)
spacer_breaks <- 10 ^ seq(log10(spacer_xlim[1]), log10(spacer_xlim[2]), length.out = 55)

fmt <- function(x) {
  ifelse(x >= 1e6, paste0(signif(x / 1e6, 3), "M"),
         ifelse(x >= 1e3, paste0(signif(x / 1e3, 3), "k"), as.character(signif(x, 3))))
}

open_png <- function(path) {
  png(path, width = 2400, height = 1800, res = 300, bg = theme$bg, type = "cairo")
  par(
    bg = theme$bg,
    fg = theme$fg,
    col.axis = theme$axis,
    col.lab = theme$axis,
    col.main = theme$title,
    family = "Helvetica",
    mar = c(5.2, 5.8, 4.4, 1.8),
    mgp = c(3.35, 0.86, 0),
    tcl = -0.24,
    las = 1,
    cex.main = 1.05,
    font.main = 2,
    cex.lab = 0.94,
    cex.axis = 0.82
  )
}

log_tick_values <- function(lims) {
  major <- 10 ^ seq(floor(log10(lims[1])), ceiling(log10(lims[2])))
  minor <- as.vector(outer(c(2, 3, 4, 5, 6, 7, 8, 9), major, `*`))
  list(
    major = major[major >= lims[1] & major <= lims[2]],
    minor = minor[minor >= lims[1] & minor <= lims[2]]
  )
}

tick_label <- function(x) {
  ifelse(x >= 1e6, paste0(formatC(x / 1e6, format = "fg", digits = 3), "M"),
         ifelse(x >= 1e3, paste0(formatC(x / 1e3, format = "fg", digits = 3), "k"),
                formatC(x, format = "fg", digits = 3)))
}

draw_log_grid <- function(xlim, ylim) {
  xt <- log_tick_values(xlim)
  yt <- log_tick_values(ylim)
  abline(v = xt$minor, col = theme$grid_minor, lwd = 0.45)
  abline(h = yt$minor, col = theme$grid_minor, lwd = 0.45)
  abline(v = xt$major, col = theme$grid_major, lwd = 0.75)
  abline(h = yt$major, col = theme$grid_major, lwd = 0.75)
}

draw_log_axes <- function(xlim, ylim, xlab, ylab) {
  xt <- log_tick_values(xlim)$major
  yt <- log_tick_values(ylim)$major
  axis(1, at = xt, labels = tick_label(xt), col = theme$axis, col.axis = theme$axis)
  axis(2, at = yt, labels = tick_label(yt), col = theme$axis, col.axis = theme$axis)
  box(col = theme$axis, lwd = 1.15)
  title(xlab = xlab, ylab = ylab, col.lab = theme$axis)
}

plot_dot <- function(dat, chrom, path) {
  open_png(path)
  plot(
    dat$spacer_len + 1,
    dat$mean_arm_len,
    log = "xy",
    xlim = spacer_xlim,
    ylim = arm_xlim,
    pch = 16,
    cex = 0.22,
    col = theme$dot,
    xlab = "",
    ylab = "",
    axes = FALSE,
    main = paste0(chrom, " retained IRs: spacer vs arm length")
  )
  draw_log_grid(spacer_xlim, arm_xlim)
  points(dat$spacer_len + 1, dat$mean_arm_len, pch = 16, cex = 0.22, col = theme$dot)
  draw_log_axes(spacer_xlim, arm_xlim, "Spacer length + 1 bp (log scale)", "Mean arm length, bp (log scale)")
  legend(
    "topright",
    legend = c(
      paste0("n = ", format(nrow(dat), big.mark = ",")),
      "final retained calls"
    ),
    bty = "n",
    text.col = theme$fg,
    cex = 0.86
  )
  dev.off()
}

plot_hist_log <- function(values, breaks, chrom, path, color, title, xlab) {
  h <- hist(values, breaks = breaks, plot = FALSE)
  keep <- h$counts > 0
  left <- h$breaks[-length(h$breaks)][keep]
  right <- h$breaks[-1][keep]
  counts <- h$counts[keep]
  if (length(counts) == 0) return(FALSE)
  open_png(path)
  ymax <- max(10, 10 ^ ceiling(log10(max(counts))))
  yfloor <- 0.75
  plot(
    h$mids[keep],
    counts,
    log = "xy",
    xlim = range(breaks),
    ylim = c(yfloor, ymax),
    type = "n",
    xlab = "",
    ylab = "",
    axes = FALSE,
    main = paste0(chrom, " ", title)
  )
  draw_log_grid(range(breaks), c(yfloor, ymax))
  rect(
    xleft = left,
    ybottom = rep(yfloor, length(counts)),
    xright = right,
    ytop = pmax(counts, 1),
    col = color,
    border = theme$bar_border,
    lwd = 0.55
  )
  draw_log_axes(range(breaks), c(yfloor, ymax), xlab, "Retained IR count per bin (log scale)")
  legend(
    "topright",
    legend = c(
      paste0("nonempty bins = ", sum(keep)),
      paste0("max bin count = ", format(max(counts), big.mark = ",")),
      "bins with count = 1 remain visible"
    ),
    bty = "n",
    text.col = theme$fg,
    cex = 0.82
  )
  dev.off()
  TRUE
}

plot_empty <- function(chrom, path, title, xlab, ylab, xlim, ylim) {
  open_png(path)
  plot(
    NA,
    NA,
    log = "xy",
    xlim = xlim,
    ylim = ylim,
    type = "n",
    xlab = "",
    ylab = "",
    axes = FALSE,
    main = paste0(chrom, " ", title)
  )
  draw_log_grid(xlim, ylim)
  draw_log_axes(xlim, ylim, xlab, ylab)
  text(
    x = 10 ^ mean(log10(xlim)),
    y = 10 ^ mean(log10(ylim)),
    labels = "No retained IRs",
    col = theme$fg,
    cex = 1.05
  )
  dev.off()
}

manifest <- data.frame(
  chrom = character(),
  plot_type = character(),
  path = character(),
  n_retained_calls = integer(),
  stringsAsFactors = FALSE
)

for (chrom in available) {
  message("plotting ", chrom)
  dat <- read_ir_table(table_path_for(chrom))
  dat <- dat[is.finite(dat$mean_arm_len) & dat$mean_arm_len > 0 & is.finite(dat$spacer_len) & dat$spacer_len >= 0, ]

  dot_path <- file.path(plot_dir, paste0(chrom, "_spacer_vs_arm_dotplot.png"))
  arm_path <- file.path(plot_dir, paste0(chrom, "_arm_length_histogram.png"))
  spacer_path <- file.path(plot_dir, paste0(chrom, "_spacer_length_histogram.png"))

  if (nrow(dat) == 0) {
    plot_empty(chrom, dot_path, "retained IRs: spacer vs arm length", "Spacer length + 1 bp (log scale)", "Mean arm length, bp (log scale)", spacer_xlim, arm_xlim)
    plot_empty(chrom, arm_path, "arm length histogram", "Mean arm length, bp (log scale)", "Retained IR count per bin (log scale)", arm_xlim, c(0.75, 10))
    plot_empty(chrom, spacer_path, "spacer length + 1 histogram", "Spacer length + 1 bp (log scale)", "Retained IR count per bin (log scale)", spacer_xlim, c(0.75, 10))
  } else {
    plot_dot(dat, chrom, dot_path)
    plot_hist_log(dat$mean_arm_len, arm_breaks, chrom, arm_path, theme$arm_fill, "arm length histogram", "Mean arm length, bp (log scale)")
    plot_hist_log(dat$spacer_len + 1, spacer_breaks, chrom, spacer_path, theme$spacer_fill, "spacer length + 1 histogram", "Spacer length + 1 bp (log scale)")
  }

  manifest <- rbind(
    manifest,
    data.frame(chrom = chrom, plot_type = "dot_spacer_vs_arm", path = dot_path, n_retained_calls = nrow(dat)),
    data.frame(chrom = chrom, plot_type = "hist_arm_length", path = arm_path, n_retained_calls = nrow(dat)),
    data.frame(chrom = chrom, plot_type = "hist_spacer_length", path = spacer_path, n_retained_calls = nrow(dat))
  )
}

write.table(
  manifest,
  file = file.path(outdir, "plot_manifest.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

message("wrote ", nrow(manifest), " plots to ", plot_dir)
