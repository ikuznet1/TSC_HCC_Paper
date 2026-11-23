#!/usr/bin/env Rscript
# ==============================================================================
# Figure 7 (Panels A & C) — Cell-Surface GPNMB Flow Cytometry & Anti-GPNMB
# CAR-T Cell xCELLigence Cytotoxicity Assays
# ==============================================================================
# Panel A (optional; requires FlowJo workspaces & FCS files):
#   Set FLOW_DATA_DIR=/path/to/GPNMB_flow_directory containing:
#     - djb_250402_CR011-2_THP1-SKMEL5-SNU878-866/{SNU886,SNU878,SKMEL5}.wsp
#     - 241223_GPNMB_HCCcellines/{HUH6,SNU398,SNU182,SNU837,HUH7,Li-7,PLC,SKHEP1}.wsp
#
# Panel C (runs out-of-the-box from bundled data/):
#   - data/GPNMB_Killing_Donor_1.csv
#   - data/GPNMB_Killing_Donor_2.csv
#
# Bug fixes vs. legacy GPNMB_Fig.r:
#   - Removed redundant `rep(d$Time, 5)` row recycling.
#   - Fixed Donor 2 `dil4` SE column typo (`d1$X05_1_STD` -> `d2$X05_1_STD`).
#   - Replaced hardcoded ~/Documents paths with script-relative paths.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(tidyr)
  library(patchwork)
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

# ==============================================================================
# 1. Panel A — Cell-Surface GPNMB Flow Cytometry Density Histograms (Optional)
# ==============================================================================
if (nzchar(FLOW_DATA_DIR) && dir.exists(FLOW_DATA_DIR)) {
  suppressPackageStartupMessages({
    library(CytoML)
    library(flowWorkspace)
  })
  wsp_specs <- list(
    list(name = "886",    rel = "djb_250402_CR011-2_THP1-SKMEL5-SNU878-866/SNU886.wsp"),
    list(name = "878",    rel = "djb_250402_CR011-2_THP1-SKMEL5-SNU878-866/SNU878.wsp"),
    list(name = "SKMEL5", rel = "djb_250402_CR011-2_THP1-SKMEL5-SNU878-866/SKMEL5.wsp"),
    list(name = "HUH6",   rel = "241223_GPNMB_HCCcellines/HUH6.wsp"),
    list(name = "SNU398", rel = "241223_GPNMB_HCCcellines/SNU398.wsp"),
    list(name = "SNU182", rel = "241223_GPNMB_HCCcellines/SNU182.wsp"),
    list(name = "SNU837", rel = "241223_GPNMB_HCCcellines/SNU837.wsp"),
    list(name = "HUH7",   rel = "241223_GPNMB_HCCcellines/HUH7.wsp"),
    list(name = "Li-7",   rel = "241223_GPNMB_HCCcellines/Li-7.wsp"),
    list(name = "PLC",    rel = "241223_GPNMB_HCCcellines/PLC.wsp"),
    list(name = "SKHEP1", rel = "241223_GPNMB_HCCcellines/SKHEP1.wsp")
  )
  for (sp in wsp_specs) {
    wsp_path <- file.path(FLOW_DATA_DIR, sp$rel)
    if (!file.exists(wsp_path)) {
      warning("FlowJo workspace not found: ", wsp_path)
      next
    }
    ws <- open_flowjo_xml(wsp_path)
    gs <- flowjo_to_gatingset(ws, name = "All Samples")
    nodelist <- gs_get_pop_paths(gs, path = "auto")
    d1 <- exprs(gh_pop_get_data(gs[1], nodelist[3])[, "586_15 YG-A"])
    d2 <- exprs(gh_pop_get_data(gs[2], nodelist[3])[, "586_15 YG-A"])
    d3 <- exprs(gh_pop_get_data(gs[3], nodelist[3])[, "586_15 YG-A"])
    df <- data.frame(
      val = c(as.numeric(d1), as.numeric(d2), as.numeric(d3)),
      group = factor(c(rep(1, length(d1)), rep(2, length(d2)), rep(3, length(d3))))
    )
    out_pdf <- file.path(FIG_DIR, paste0("Fig7A_GPNMB_", sp$name, ".pdf"))
    pdf(out_pdf, width = 3, height = 2)
    print(ggplot(df, aes(val, fill = group)) + geom_density(alpha = 0.5) + xlim(c(50, 200)) + theme_classic())
    dev.off()
    cat("[saved]", out_pdf, "\n")
  }
} else {
  cat("[Fig7] FLOW_DATA_DIR not set; skipping FlowJo Panel A histograms (raw .fcs/.wsp deposited separately).\n")
}

# ==============================================================================
# 2. Panel C — Anti-GPNMB CAR-T xCELLigence Real-Time Killing Curves
# ==============================================================================
plot_donor <- function(csv_path, title_txt) {
  d <- read.csv(csv_path, stringsAsFactors = FALSE)
  d$Time <- d$Time.Interval.Hour.

  df_mean <- data.frame(
    time  = d$Time,
    cntrl = d$CONTROL_MEAN,
    utd   = d$UTD_MEAN,
    dil1  = d$X4_1_MEAN,
    dil2  = d$X2_1_MEAN,
    dil3  = d$X1_1_MEAN,
    dil4  = d$X05_1_MEAN
  )
  df_ci <- data.frame(
    time  = d$Time,
    cntrl = 1.96 / sqrt(10) * d$CONTROL_STD,
    utd   = 1.96 / sqrt(5)  * d$UTD_STD,
    dil1  = 1.96 / sqrt(5)  * d$X4_1_STD,
    dil2  = 1.96 / sqrt(5)  * d$X2_1_STD,
    dil3  = 1.96 / sqrt(5)  * d$X1_1_STD,
    dil4  = 1.96 / sqrt(5)  * d$X05_1_STD
  )

  long_mean <- pivot_longer(df_mean, !time, names_to = "name", values_to = "value")
  long_ci   <- pivot_longer(df_ci,   !time, names_to = "name", values_to = "CI")
  long_mean$CI <- long_ci$CI

  ggplot(long_mean, aes(time, value, color = name, fill = name)) +
    geom_line() +
    geom_ribbon(aes(ymin = value - CI, ymax = value + CI), alpha = 0.25, colour = NA) +
    labs(title = title_txt, x = "Time (hours)", y = "Normalized Cell Index", color = "Condition", fill = "Condition") +
    theme_classic()
}

p1 <- plot_donor(file.path(DATA_DIR, "GPNMB_Killing_Donor_1.csv"), "Donor 1")
p2 <- plot_donor(file.path(DATA_DIR, "GPNMB_Killing_Donor_2.csv"), "Donor 2")

out_pdf <- file.path(FIG_DIR, "Fig7C_GPNMB_killing.pdf")
pdf(out_pdf, width = 8, height = 3)
print(p1 + p2)
dev.off()
cat("[saved]", out_pdf, "\n")
cat("[done] Figure 7 pipeline finished.\n")
