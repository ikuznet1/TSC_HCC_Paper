#!/usr/bin/env Rscript
# ==============================================================================
# Figure 7 (Panels A, C, D) — Cell-Surface GPNMB Flow Cytometry & Anti-GPNMB
# CAR-T Cell xCELLigence Cytotoxicity Assays
# ==============================================================================
# Panel 7A (optional; requires FlowJo workspaces & FCS files):
#   Set FLOW_DATA_DIR=/path/to/07_Figure7_GPNMB_flow_FCS_and_CART_killing/GPNMB
#   containing:
#     - 241223_GPNMB_HCCcellines/ (Dec 23, 2024; goat anti-GPNMB AF2550 1:50 +
#       anti-goat-PE 1:100; BD LSRFortessa):
#         {SNU182,SNU837,SNU398,PLC,SKHEP1,Li-7,HUH6,HUH7}.wsp
#       NOTE: `SNU837.wsp` is a filename typo in the original FlowJo acquisition
#       for TSC-intact HCC line SNU387 (Tubes 016-018) and is exported cleanly
#       as `Fig7A_GPNMB_SNU387.pdf`. (Dec 2024 `SNU878.wsp` is retained in
#       Zenodo Archive 07 as an optional antibody-matched positive control.)
#     - djb_250402_CR011-2_SNU878_SNU886/ (Apr 2, 2025; CR011-2 1:500 +
#       anti-rabbit-PE 1:100; BD LSRFortessa; legacy folder name
#       `djb_250402_CR011-2_THP1-SKMEL5-SNU878-866` is also supported):
#         {SNU878,SNU886}.wsp
#
# Panels 7C & 7D (run out-of-the-box from bundled data/):
#   - Panel 7C  (SNU182, raw lab code DA478; Oct 13, 2025; Donors 649 & 659):
#       data/SNU182_Killing_Donor_1.csv, data/SNU182_Killing_Donor_2.csv
#       -> figures/Fig7C_SNU182_killing.pdf (unshifted raw Cols A-M; ±95% CI)
#   - Panel 7D left (SNU878; Mar 11, 2025; Donors Sheldon & Amy):
#       data/GPNMB_Killing_Donor_1.csv, data/GPNMB_Killing_Donor_2.csv
#       -> figures/Fig7D_SNU878_killing.pdf (±95% CI; Donor 2 0.5:1 SD fixed)
#   - Panel 7D right (SNU886, raw lab code DA498; Oct 13, 2025; Donors 649 & 659):
#       data/SNU886_Killing_Donor_1.csv, data/SNU886_Killing_Donor_2.csv
#       -> figures/Fig7D_SNU886_killing.pdf (unshifted raw Cols A-M; ±95% CI)
#
# Key fixes vs. legacy scripts/workbooks:
#   - Added `library(flowCore)` so `flowCore::exprs()` runs cleanly.
#   - Removed extraneous SKMEL5 control; exported `SNU837.wsp` as `SNU387`.
#   - Fixed Donor 2 0.5:1 SE column typo (`d1$X05_1_STD` -> `d2$X05_1_STD`).
#   - Extracted raw unshifted xCELLigence impedance for SNU182 & SNU886 (no
#     manual +0.10/+0.15/+0.16/+0.17 Excel offset; eliminates t=20.5 h jump).
#   - Standardized all killing plots to ±95% CI (1.96 * SD / sqrt(n)) using
#     exact replicate well counts per condition, with publication labels.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(grid)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
}

FIG7_ROOT     <- Sys.getenv("FIG7_ROOT", normalizePath(file.path(get_script_dir(), "..")))
DATA_DIR      <- file.path(FIG7_ROOT, "data")
FIG_DIR       <- file.path(FIG7_ROOT, "figures")
FLOW_DATA_DIR <- Sys.getenv("FLOW_DATA_DIR", "")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# Color palette matching Figure 7 (Cancer Cell manuscript)
FLOW_COLORS <- c(
  "1" = "#F3756D",
  "2" = "#20B34A",
  "3" = "#6F94CD"
)

KILL_COLORS_2_1 <- c(
  "None"   = "#F3756D",
  "UTD"    = "#CC71AD",
  "0.25:1" = "#6F94CD",
  "0.5:1"  = "#1DBDC2",
  "1:1"    = "#20B34A",
  "2:1"    = "#B7A131"
)

KILL_COLORS_4_1 <- c(
  "None"  = "#F3756D",
  "UTD"   = "#CC71AD",
  "0.5:1" = "#6F94CD",
  "1:1"   = "#1DBDC2",
  "2:1"   = "#20B34A",
  "4:1"   = "#B7A131"
)

# ==============================================================================
# 1. Panel 7A — Cell-Surface GPNMB Flow Cytometry Density Histograms (Optional)
# ==============================================================================
if (nzchar(FLOW_DATA_DIR) && dir.exists(FLOW_DATA_DIR)) {
  suppressPackageStartupMessages({
    library(flowCore)
    library(CytoML)
    library(flowWorkspace)
  })

  # Support both clean staged archive folder name and legacy folder name
  apr25_dir <- if (dir.exists(file.path(FLOW_DATA_DIR, "djb_250402_CR011-2_SNU878_SNU886"))) {
    "djb_250402_CR011-2_SNU878_SNU886"
  } else {
    "djb_250402_CR011-2_THP1-SKMEL5-SNU878-866"
  }

  # All 10 HCC cell lines shown in Figure 7A (8 TSC-Intact + 2 TSC-Null)
  wsp_specs <- list(
    list(name = "SNU182", label = "SNU182", rel = "241223_GPNMB_HCCcellines/SNU182.wsp"),
    # NOTE: FlowJo workspace file `SNU837.wsp` is a filename typo for SNU387 (Tubes 016-018)
    list(name = "SNU387", label = "SNU387", rel = "241223_GPNMB_HCCcellines/SNU837.wsp"),
    list(name = "SNU398", label = "SNU398", rel = "241223_GPNMB_HCCcellines/SNU398.wsp"),
    list(name = "PLC",    label = "PLC",    rel = "241223_GPNMB_HCCcellines/PLC.wsp"),
    list(name = "SKHEP1", label = "SKHEP1", rel = "241223_GPNMB_HCCcellines/SKHEP1.wsp"),
    list(name = "Li-7",   label = "LI-7",   rel = "241223_GPNMB_HCCcellines/Li-7.wsp"),
    list(name = "HUH6",   label = "HUH6",   rel = "241223_GPNMB_HCCcellines/HUH6.wsp"),
    list(name = "HUH7",   label = "HUH7",   rel = "241223_GPNMB_HCCcellines/HUH7.wsp"),
    list(name = "SNU878", label = "SNU878", rel = file.path(apr25_dir, "SNU878.wsp")),
    list(name = "SNU886", label = "SNU886", rel = file.path(apr25_dir, "SNU886.wsp"))
  )

  for (sp in wsp_specs) {
    wsp_path <- file.path(FLOW_DATA_DIR, sp$rel)
    if (!file.exists(wsp_path)) {
      stop("Required FlowJo workspace not found: ", wsp_path)
    }
    ws <- open_flowjo_xml(wsp_path)
    gs <- flowjo_to_gatingset(ws, name = "All Samples")
    nodelist <- gs_get_pop_paths(gs, path = "auto")
    d1 <- as.numeric(flowCore::exprs(gh_pop_get_data(gs[[1]], nodelist[3]))[, "586_15 YG-A"])
    d2 <- as.numeric(flowCore::exprs(gh_pop_get_data(gs[[2]], nodelist[3]))[, "586_15 YG-A"])
    d3 <- as.numeric(flowCore::exprs(gh_pop_get_data(gs[[3]], nodelist[3]))[, "586_15 YG-A"])
    df <- data.frame(
      val   = c(d1, d2, d3),
      group = factor(c(rep("1", length(d1)), rep("2", length(d2)), rep("3", length(d3))),
                     levels = c("1", "2", "3"))
    )

    p_flow <- ggplot(df, aes(x = val, fill = group)) +
      geom_density(alpha = 0.5, colour = "black", linewidth = 0.35) +
      scale_fill_manual(
        values = FLOW_COLORS,
        labels = c("1" = "-Primary / -Secondary",
                   "2" = "-Primary / +Secondary",
                   "3" = "+Primary / +Secondary")
      ) +
      scale_x_continuous(limits = c(50, 200), breaks = c(50, 100, 150, 200)) +
      labs(title = sp$label, x = "Intensity", y = "Frequency", fill = NULL) +
      theme_classic(base_size = 7, base_family = "Helvetica") +
      theme(
        plot.title   = element_text(face = "bold", size = 7, hjust = 1, colour = "#231F20"),
        axis.line    = element_line(colour = "black", linewidth = 0.35),
        axis.ticks   = element_line(colour = "#333333", linewidth = 0.35),
        axis.text    = element_text(size = 7, colour = "#231F20"),
        axis.title   = element_text(size = 7, colour = "#231F20"),
        legend.text  = element_text(size = 6.5, colour = "#231F20"),
        legend.key.size = unit(3.2, "mm")
      )

    out_pdf <- file.path(FIG_DIR, paste0("Fig7A_GPNMB_", sp$name, ".pdf"))
    pdf(out_pdf, width = 3, height = 2, useDingbats = FALSE)
    print(p_flow)
    dev.off()
    cat("[saved]", out_pdf, "\n")
  }
} else {
  cat("[Fig7] FLOW_DATA_DIR not set; skipping FlowJo Panel 7A histograms (raw .fcs/.wsp deposited separately).\n")
}

# ==============================================================================
# 2. Panels 7C & 7D — Anti-GPNMB CAR-T xCELLigence Real-Time Killing Curves
# ==============================================================================
# Consistent ±95% CI ribbons (1.96 * SD / sqrt(n)) across all 3 cell lines.

load_killing_long <- function(csv_path, ratio_scheme = c("2_1", "4_1")) {
  ratio_scheme <- match.arg(ratio_scheme)
  d <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = TRUE)
  time_vec <- d$Time.Interval.Hour.

  if (ratio_scheme == "4_1") {
    # SNU878 (Mar 2025; Donors Sheldon & Amy): None (n=10), UTD/4:1/2:1/1:1/0.5:1 (n=5)
    spec <- list(
      list(label = "None",  m = d$CONTROL_MEAN, s = d$CONTROL_STD, n = 10),
      list(label = "UTD",   m = d$UTD_MEAN,     s = d$UTD_STD,     n = 5),
      list(label = "0.5:1", m = d$X05_1_MEAN,   s = d$X05_1_STD,   n = 5),
      list(label = "1:1",   m = d$X1_1_MEAN,    s = d$X1_1_STD,    n = 5),
      list(label = "2:1",   m = d$X2_1_MEAN,    s = d$X2_1_STD,    n = 5),
      list(label = "4:1",   m = d$X4_1_MEAN,    s = d$X4_1_STD,    n = 5)
    )
    lvls <- c("None", "UTD", "0.5:1", "1:1", "2:1", "4:1")
  } else {
    # SNU182 (DA478) & SNU886 (DA498) (Oct 2025; Donors 649 & 659): exact per-condition n
    spec <- list(
      list(label = "None",   m = d$CONTROL_MEAN, s = d$CONTROL_STD, n = d$CONTROL_N),
      list(label = "UTD",    m = d$UTD_MEAN,     s = d$UTD_STD,     n = d$UTD_N),
      list(label = "0.25:1", m = d$X025_1_MEAN,  s = d$X025_1_STD,  n = d$X025_1_N),
      list(label = "0.5:1",  m = d$X05_1_MEAN,   s = d$X05_1_STD,   n = d$X05_1_N),
      list(label = "1:1",    m = d$X1_1_MEAN,    s = d$X1_1_STD,    n = d$X1_1_N),
      list(label = "2:1",    m = d$X2_1_MEAN,    s = d$X2_1_STD,    n = d$X2_1_N)
    )
    lvls <- c("None", "UTD", "0.25:1", "0.5:1", "1:1", "2:1")
  }

  dfs <- lapply(spec, function(item) {
    ci95 <- 1.96 * item$s / sqrt(item$n)
    data.frame(
      time      = time_vec,
      condition = factor(item$label, levels = lvls),
      mean      = item$m,
      ci95      = ci95,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, dfs)
}

make_donor_plot <- function(df_long, colors_vec, y_limits, y_breaks,
                            x_limits = c(0, 167), show_x_labels = FALSE) {
  ggplot(df_long, aes(x = time, y = mean, colour = condition, group = condition)) +
    geom_ribbon(aes(ymin = mean - ci95, ymax = mean + ci95),
                fill = "#404040", alpha = 0.25, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.35) +
    scale_colour_manual(values = colors_vec) +
    scale_x_continuous(
      breaks = c(0, 50, 100, 150),
      expand = expansion(mult = c(0.01, 0.015))
    ) +
    scale_y_continuous(
      breaks = y_breaks,
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    coord_cartesian(xlim = x_limits, ylim = y_limits, clip = "on") +
    labs(
      x = if (show_x_labels) "Time (hours)" else NULL,
      y = "Normalized Cell Index",
      colour = NULL
    ) +
    guides(colour = guide_legend(
      ncol = 2,
      byrow = FALSE,
      override.aes = list(linewidth = 0.95)
    )) +
    theme_classic(base_size = 7, base_family = "Helvetica") +
    theme(
      axis.line         = element_line(colour = "black", linewidth = 0.33),
      axis.ticks        = element_line(colour = "#333333", linewidth = 0.33),
      axis.ticks.length = unit(0.85, "mm"),
      axis.text.y       = element_text(size = 7, colour = "#030404", margin = margin(r = 2)),
      axis.text.x       = if (show_x_labels) {
        element_text(size = 7, colour = "#030404", margin = margin(t = 2))
      } else {
        element_blank()
      },
      axis.title.y      = element_text(size = 7, colour = "#231F20", margin = margin(r = 3)),
      axis.title.x      = if (show_x_labels) {
        element_text(size = 7, colour = "#231F20", margin = margin(t = 2.5))
      } else {
        element_blank()
      },
      legend.position         = "inside",
      legend.position.inside  = c(0.015, 0.988),
      legend.justification    = c(0, 1),
      legend.background       = element_rect(fill = "#E6E7E8", colour = "#231F20", linewidth = 0.30),
      legend.key              = element_rect(fill = "#E6E7E8", colour = NA),
      legend.key.width        = unit(2.3, "mm"),
      legend.key.height       = unit(2.8, "mm"),
      legend.spacing.x        = unit(0.7, "mm"),
      legend.spacing.y        = unit(0.1, "mm"),
      legend.margin           = margin(t = 1.2, r = 2.4, b = 1.2, l = 1.6, unit = "pt"),
      legend.text             = element_text(size = 6.5, colour = "#030404",
                                             margin = margin(l = 1.2, r = 1.5, unit = "pt")),
      plot.margin             = margin(t = 3.5, r = 3.0, b = if (show_x_labels) 2.5 else 6.0, l = 2.0, unit = "pt")
    )
}

save_stacked_killing_panel <- function(cell_line, csv_d1, csv_d2, ratio_scheme,
                                       colors_vec, y_limits, y_breaks,
                                       x_limits, out_pdf) {
  d1 <- load_killing_long(csv_d1, ratio_scheme)
  d2 <- load_killing_long(csv_d2, ratio_scheme)

  p1 <- make_donor_plot(d1, colors_vec, y_limits, y_breaks, x_limits = x_limits, show_x_labels = FALSE)
  p2 <- make_donor_plot(d2, colors_vec, y_limits, y_breaks, x_limits = x_limits, show_x_labels = TRUE)

  # Match Figure 7 stacked Donor 1 / Donor 2 panel geometry (3.15 x 3.56 in = 226.8 x 256.3 pt)
  stacked <- p1 / p2 + plot_layout(heights = c(1, 1.13))

  pdf(out_pdf, width = 3.15, height = 3.56, useDingbats = FALSE)
  grid.newpage()

  # Left bracket hierarchy: Cell line (bold) + outer rule + Donor 1/2 + inner rules
  gp_line <- gpar(col = "#231F20", lwd = 0.75)
  gp_bold <- gpar(col = "#231F20", fontsize = 7, fontfamily = "Helvetica", fontface = "bold")
  gp_reg  <- gpar(col = "#231F20", fontsize = 7, fontfamily = "Helvetica", fontface = "plain")

  # Outer bracket & cell line label (aligned to Donor 1 top & Donor 2 x-axis)
  grid.text(cell_line, x = unit(6.0, "pt"), y = unit(0.550, "npc"), rot = 90, gp = gp_bold)
  grid.lines(x = unit(c(13.0, 13.0), "pt"), y = unit(c(0.132, 0.968), "npc"), gp = gp_line)

  # Donor 1 & Donor 2 labels + inner rules
  grid.text("Donor 1", x = unit(24.0, "pt"), y = unit(0.774, "npc"), rot = 90, gp = gp_reg)
  grid.lines(x = unit(c(31.5, 31.5), "pt"), y = unit(c(0.580, 0.968), "npc"), gp = gp_line)

  grid.text("Donor 2", x = unit(24.0, "pt"), y = unit(0.326, "npc"), rot = 90, gp = gp_reg)
  grid.lines(x = unit(c(31.5, 31.5), "pt"), y = unit(c(0.132, 0.520), "npc"), gp = gp_line)

  # Stacked ggplot curves in right viewport
  vp_plots <- viewport(
    x = unit(34.5, "pt"), y = unit(0, "npc"),
    width = unit(1, "npc") - unit(34.5, "pt"),
    height = unit(1, "npc"),
    just = c("left", "bottom")
  )
  pushViewport(vp_plots)
  print(stacked, newpage = FALSE)
  popViewport()

  dev.off()
  cat("[saved]", out_pdf, "\n")
}

# Panel 7C: SNU182 (DA478, TSC-intact/GPNMB-)
save_stacked_killing_panel(
  cell_line    = "SNU182",
  csv_d1       = file.path(DATA_DIR, "SNU182_Killing_Donor_1.csv"),
  csv_d2       = file.path(DATA_DIR, "SNU182_Killing_Donor_2.csv"),
  ratio_scheme = "2_1",
  colors_vec   = KILL_COLORS_2_1,
  y_limits     = c(-0.08, 4.05),
  y_breaks     = c(0, 1, 2, 3, 4),
  x_limits     = c(0, 167),
  out_pdf      = file.path(FIG_DIR, "Fig7C_SNU182_killing.pdf")
)

# Panel 7D left: SNU878 (TSC-null/GPNMB+; fixed Donor 2 0.5:1 SD)
save_stacked_killing_panel(
  cell_line    = "SNU878",
  csv_d1       = file.path(DATA_DIR, "GPNMB_Killing_Donor_1.csv"),
  csv_d2       = file.path(DATA_DIR, "GPNMB_Killing_Donor_2.csv"),
  ratio_scheme = "4_1",
  colors_vec   = KILL_COLORS_4_1,
  y_limits     = c(-0.75, 15.2),
  y_breaks     = c(0, 5, 10, 15),
  x_limits     = c(0, 158),
  out_pdf      = file.path(FIG_DIR, "Fig7D_SNU878_killing.pdf")
)

# Panel 7D right: SNU886 (DA498, TSC-null/GPNMB+; raw unshifted impedance)
save_stacked_killing_panel(
  cell_line    = "SNU886",
  csv_d1       = file.path(DATA_DIR, "SNU886_Killing_Donor_1.csv"),
  csv_d2       = file.path(DATA_DIR, "SNU886_Killing_Donor_2.csv"),
  ratio_scheme = "2_1",
  colors_vec   = KILL_COLORS_2_1,
  y_limits     = c(-0.75, 15.2),
  y_breaks     = c(0, 5, 10, 15),
  x_limits     = c(0, 167),
  out_pdf      = file.path(FIG_DIR, "Fig7D_SNU886_killing.pdf")
)

cat("[done] Figure 7 pipeline finished.\n")
