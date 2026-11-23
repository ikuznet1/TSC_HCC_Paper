# Shared typography for every Figure S1 panel.
#
# WHY THIS FILE EXISTS. Figure S1 must fit one page, and every panel must carry the same type size.
# Those two requirements together forbid the obvious approach of drawing panels at whatever size is
# convenient and letting the assembler scale them to fit: a panel placed at 0.7x has 70% the type
# size of one placed at 1.0x, and the difference is glaring once they sit side by side. So each panel
# is rendered at EXACTLY the box it will occupy on the page and placed at scale 1.0, and all of them
# import the sizes below rather than setting their own.
#
# Do not add per-panel size overrides. If a label does not fit, shorten the label or change the box -
# do not shrink the type for one panel.
# Non-title type raised 40% (5 -> 7 pt) because the labels were illegible at print size. Titles are
# left at 6 pt bold: they stay distinguishable by weight rather than size, and raising them too
# would push several panels past their boxes.
S1_BASE   <- 8.4    # pt, everything textual derives from this
S1_TITLE  <- 6      # panel titles, bold
S1_SMALL  <- 7      # axis text, strip text, legend text, in-plot annotation

s1_theme <- function(){
  ggplot2::theme_classic(base_size = S1_BASE) +
    ggplot2::theme(
      text            = ggplot2::element_text(size = S1_BASE),
      axis.text       = ggplot2::element_text(colour = "black", size = S1_SMALL),
      axis.title      = ggplot2::element_text(size = S1_SMALL),
      axis.line       = ggplot2::element_line(linewidth = .25),
      axis.ticks      = ggplot2::element_line(linewidth = .25),
      strip.background= ggplot2::element_blank(),
      strip.text      = ggplot2::element_text(size = S1_SMALL),
      plot.title      = ggplot2::element_text(size = S1_TITLE, face = "bold"),
      plot.subtitle   = ggplot2::element_text(size = S1_SMALL, colour = "grey30"),
      legend.title    = ggplot2::element_text(size = S1_SMALL),
      legend.text     = ggplot2::element_text(size = S1_SMALL),
      legend.key.size = ggplot2::unit(2.2, "mm"),
      legend.margin   = ggplot2::margin(-4, 0, 0, 0),
      plot.margin     = ggplot2::margin(2, 3, 2, 3)
    )
}
# in-plot text drawn by geom_text/annotate is sized in mm, not pt; this is S1_SMALL in geom units
S1_GEOM <- S1_SMALL / .pt

# Genotype naming, matching the manuscript. Defined here so no panel can drift: the figure had
# "Tsc1-KO"/"Tfe3-KO"/"DKO" while the text uses TSC LKO / TFE3 KO / dKO.
S1_GORD <- c("WT", "TSC", "TFE3", "dKO")
S1_GLAB <- c(WT = "WT", TSC = "TSC LKO", TFE3 = "TFE3 KO", dKO = "dKO")
S1_PAL  <- setNames(c("#4D4D4D", "#D7191C", "#2C7BB6", "#B07AA1"), S1_GLAB[S1_GORD])

# The single source of truth for panel geometry. The assembler reads the same table, so a panel and
# its slot on the page cannot drift apart.
# Heights are chosen so the two stacked panels on the left of each block sum to the height of the
# single tall panel on its right, and so the whole page lands under 10.5 in.
#   block 1   A + B  = C          block 3   G + H  = I
#   block 2   D + E  = F          block 4   J spans the full width
# The left column is narrower than the right. A profile plot is a single curve with flanks; at
# 3.42 x 1.30 it was ~2.6:1 and read as stretched across dead space. Taking width off the left column
# fixes that and hands it to the heatmaps, which carry four genotype facets and were the panels most
# starved of width. Heights are unchanged, so block edges still line up: A+B = C, D+E = F, G+H = I.
S1_BOX <- list(
  A = c(w = 3.21, h = 1.55), B = c(w = 1.485, h = 1.35), C = c(w = 1.485, h = 1.35),
  D = c(w = 2.64, h = 1.90), E = c(w = 2.64, h = 1.00), F = c(w = 2.05, h = 1.95),
  G = c(w = 2.05, h = 1.50), H = c(w = 3.70, h = 3.55), I = c(w = 3.70, h = 2.50),
  J = c(w = 2.37, h = 2.50)
)
s1_save <- function(p, file, panel){
  b <- S1_BOX[[panel]]
  ggplot2::ggsave(file.path(FIG, file), p, width = b[["w"]], height = b[["h"]],
                  units = "in", device = grDevices::cairo_pdf)
  cat(sprintf("  %s  %s  %.2f x %.2f in\n", panel, file, b[["w"]], b[["h"]]))
}
