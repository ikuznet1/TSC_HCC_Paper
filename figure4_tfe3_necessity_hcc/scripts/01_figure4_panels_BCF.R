#!/usr/bin/env Rscript
# ==============================================================================
# Figure 4 (Panels B, C, F) — Reproducible R Analysis (vv011 Cohort)
# ==============================================================================
# Reproduces:
#   - Panel B: Plasma ALT (1:200 dilution-corrected ng/mL) & AFP (ng/mL), n = 51
#   - Panel C: % Hepatocellular Tumor (Adenoma + Carcinoma) on blinded CPC19000
#              histopathology (n = 55 unique mice across 82 liver blocks)
#   - Panel F: Western blot quantification of pS6K and pS6K/S6K ratio (n = 5/grp)
#
# Verified bug fixes relative to legacy Dec 2025 Figure_4.R:
#   1. Mouse-ID regex fix: preserves distinct mice 747 (WT) and 747B (dKO) instead
#      of silently collapsing 747B into 747 (n = 55; dKO 2/14 = 14.3%).
#   2. Post-sac PCR genotyping fix (FIX_741_GENOTYPE = TRUE): reassigns mouse 741
#      from ambiguous pre-sac TFE3 KO to post-sac PCR-verified WT; both raw and
#      verified sensitivity tables are printed.
#   3. ALT 1:200 dilution correction: undiluted ng/mL = diluted_pg_mL * 200 / 1000.
#   4. Panel F axis label ("pS6K (a.u.)") and uniform tick spacing (0.0..2.0).
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(readxl)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
}

FIG4_ROOT <- Sys.getenv("FIG4_ROOT", normalizePath(file.path(get_script_dir(), "..")))
DATA_DIR  <- file.path(FIG4_ROOT, "data")
OUT_DIR   <- file.path(FIG4_ROOT, "figures", "r_panels")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FIX_741_GENOTYPE <- TRUE

theme_fig4 <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    axis.text = element_text(colour = "black", size = 7),
    axis.title = element_text(colour = "black", size = 7),
    axis.line = element_line(linewidth = 0.4, colour = "black"),
    axis.ticks = element_line(linewidth = 0.4, colour = "black"),
    axis.ticks.length = unit(2.0, "pt"),
    plot.margin = margin(3, 6, 3, 3, unit = "pt")
  )

save_pdf <- function(plot_obj, fname, w, h) {
  out_path <- file.path(OUT_DIR, fname)
  ggsave(out_path, plot_obj, width = w, height = h, units = "in", device = cairo_pdf)
  cat(sprintf("[saved] %s (%.2f x %.2f in)\n", out_path, w, h))
}

# ==============================================================================
# 1. Load & Verify vv011_Key.csv (n = 66 mice)
# ==============================================================================
key_raw <- read.csv(file.path(DATA_DIR, "vv011_Key.csv"), check.names = FALSE, stringsAsFactors = FALSE)
key <- tibble(
  mouse_id = str_trim(as.character(key_raw[["Mouse #"]])),
  genotype_raw = str_trim(as.character(key_raw[["END"]]))
) %>%
  filter(!is.na(mouse_id) & mouse_id != "" & genotype_raw %in% c("WT", "TFE3 KO", "TSC KO", "DKO"))

stopifnot("Expected exactly 66 mice in vv011_Key.csv" = nrow(key) == 66)
stopifnot("Duplicate mouse_id in vv011_Key.csv" = !any(duplicated(key$mouse_id)))
stopifnot("Expected both 747 (WT) and 747B (DKO) in key" = all(c("747", "747B") %in% key$mouse_id))

key <- key %>%
  mutate(genotype = if (FIX_741_GENOTYPE) ifelse(mouse_id == "741", "WT", genotype_raw) else genotype_raw)

cat(sprintf("[key] Verified %d unique vv011 mice (747=%s, 747B=%s, 741=%s [raw=%s])\n",
            nrow(key),
            key$genotype[key$mouse_id == "747"],
            key$genotype[key$mouse_id == "747B"],
            key$genotype[key$mouse_id == "741"],
            key$genotype_raw[key$mouse_id == "741"]))

# ==============================================================================
# 2. Panel C — CPC19000 Blinded Histopathology (n = 55 mice, 82 blocks)
# ==============================================================================
cpc_path <- file.path(DATA_DIR, "CPC19000_Arany-Li_ER_04-23-2024.csv")
stopifnot(file.exists(cpc_path))
cpc_raw <- read.csv(cpc_path, check.names = FALSE, stringsAsFactors = FALSE)

blocks <- cpc_raw[3:84, , drop = FALSE]
stopifnot("Expected 82 CPC19000 block rows" = nrow(blocks) == 82)

parse_mouse_id <- function(block_id, valid_keys) {
  b <- str_trim(as.character(block_id))
  if (b %in% valid_keys) return(b)
  stem <- sub("[A-Za-z]+$", "", b)
  if (stem %in% valid_keys) return(stem)
  stop(sprintf("Unmapped CPC19000 block_id: '%s'", b))
}

blocks_df <- tibble(
  block_id = str_trim(as.character(blocks[[1]])),
  mouse_id = vapply(blocks[[1]], parse_mouse_id, character(1), valid_keys = key$mouse_id),
  pct_adenoma = suppressWarnings(as.numeric(str_trim(as.character(blocks[[8]])))),
  adenoma_txt = str_trim(as.character(blocks[[9]])),
  pct_carcinoma = suppressWarnings(as.numeric(str_trim(as.character(blocks[[10]])))),
  carcinoma_txt = str_trim(as.character(blocks[[11]])),
  pct_misc = suppressWarnings(as.numeric(str_trim(as.character(blocks[[12]])))),
  misc_txt = str_trim(as.character(blocks[[13]]))
) %>%
  mutate(
    has_adenoma = (!is.na(pct_adenoma) & pct_adenoma > 0) |
                  (!str_detect(tolower(adenoma_txt), "^n/a$") & adenoma_txt != ""),
    has_carcinoma = (!is.na(pct_carcinoma) & pct_carcinoma > 0) |
                    (!str_detect(tolower(carcinoma_txt), "^n/a$") & carcinoma_txt != ""),
    has_hemangiosarcoma = str_detect(tolower(misc_txt), "hemangiosarcoma|malignant.*vasoformative")
  )

mouse_histo <- blocks_df %>%
  group_by(mouse_id) %>%
  summarise(
    n_blocks = n(),
    has_carcinoma = any(has_carcinoma),
    has_adenoma = any(has_adenoma),
    has_hemangiosarcoma = any(has_hemangiosarcoma),
    has_hcc_or_adenoma = any(has_carcinoma | has_adenoma),
    has_any_neoplasia = any(has_carcinoma | has_adenoma | has_hemangiosarcoma),
    .groups = "drop"
  ) %>%
  left_join(key, by = "mouse_id")

stopifnot("Expected exactly 55 unique mice in CPC19000" = nrow(mouse_histo) == 55)
stopifnot("Unmatched genotype in CPC19000" = !any(is.na(mouse_histo$genotype)))
stopifnot("747 (WT) & 747B (DKO) must both be present" = all(c("747", "747B") %in% mouse_histo$mouse_id))
stopifnot("Expected 2 hemangiosarcoma mice (752, 753)" = sum(mouse_histo$has_hemangiosarcoma) == 2)
stopifnot("Expected 8 TSC KO mice with adenoma/HCC" = sum(mouse_histo$has_hcc_or_adenoma[mouse_histo$genotype == "TSC KO"]) == 8)
stopifnot("Expected 2 DKO mice with adenoma/HCC" = sum(mouse_histo$has_hcc_or_adenoma[mouse_histo$genotype == "DKO"]) == 2)
stopifnot("Expected 0 WT mice with adenoma/HCC" = sum(mouse_histo$has_hcc_or_adenoma[mouse_histo$genotype == "WT"]) == 0)

run_fisher_summary <- function(df, geno_col, outcome_col, label) {
  cat(sprintf("\n--- %s (%s | %s, n=%d) ---\n", label, geno_col, outcome_col, nrow(df)))
  levs <- c("WT", "TFE3 KO", "TSC KO", "DKO")
  tab <- sapply(levs, function(g) {
    sub <- df[[outcome_col]][df[[geno_col]] == g]
    c(k = sum(sub), n = length(sub), pct = 100 * mean(sub))
  })
  print(round(t(tab), 2))
  for (pair in list(c("TSC KO", "WT"), c("TSC KO", "TFE3 KO"), c("TSC KO", "DKO"), c("DKO", "WT"))) {
    a <- tab[, pair[1]]; b <- tab[, pair[2]]
    m <- matrix(c(a["k"], a["n"] - a["k"], b["k"], b["n"] - b["k"]), nrow = 2, byrow = TRUE)
    ft <- fisher.test(m)
    cat(sprintf("  Fisher %s vs %s: p = %.5f\n", pair[1], pair[2], ft$p.value))
  }
}

run_fisher_summary(mouse_histo, "genotype",     "has_hcc_or_adenoma", "PRIMARY: Hepatocellular Tumor (Adenoma + HCC), 741->WT")
run_fisher_summary(mouse_histo, "genotype_raw", "has_hcc_or_adenoma", "SENSITIVITY: Hepatocellular Tumor (raw vv011_Key)")
run_fisher_summary(filter(mouse_histo, !has_hemangiosarcoma), "genotype", "has_hcc_or_adenoma",
                   "SENSITIVITY: Hepatocellular Tumor excl. hemangiosarcomas (752, 753)")
run_fisher_summary(mouse_histo, "genotype",     "has_carcinoma",      "SENSITIVITY: Carcinoma Only (strict HCC)")
run_fisher_summary(mouse_histo, "genotype",     "has_any_neoplasia",  "SENSITIVITY: Any Neoplasia (incl. 752/753)")

geno_order <- c("WT", "TSC KO", "TFE3 KO", "DKO")
geno_labels <- c("WT", expression(TSC^LKO), expression(TFE3^{-"/Y"}), "dKO")

panelC_df <- mouse_histo %>%
  group_by(genotype) %>%
  summarise(k = sum(has_hcc_or_adenoma), n = n(), pct = 100 * mean(has_hcc_or_adenoma), .groups = "drop") %>%
  mutate(genotype = factor(genotype, levels = geno_order))

pC <- ggplot(panelC_df, aes(x = pct, y = genotype)) +
  geom_col(width = 0.62, fill = "#B3B3B3", colour = "black", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%d/%d", k, n)), hjust = -0.18, size = 2.2, family = "Arial") +
  scale_y_discrete(labels = geno_labels) +
  scale_x_continuous(limits = c(0, 72), breaks = seq(0, 60, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "% Hepatocellular Tumor", y = NULL) +
  theme_fig4
save_pdf(pC, "Fig4C_hepatocellular_tumor.pdf", 2.35, 1.35)

# ==============================================================================
# 3. Panel B — Serum ALT (dilution-corrected ng/mL) & AFP (ng/mL)
# ==============================================================================
elisa_path <- file.path(DATA_DIR, "AFP_ELISA_wayne.xlsx")
stopifnot(file.exists(elisa_path))
elisa_raw <- read_excel(elisa_path, sheet = "Sheet1", range = "A1:H68")
colnames(elisa_raw) <- c("mouse_id", "elisa_geno", "afp_raw", "ast_raw", "alt_raw", "afp_ng_ml", "ast_pg_ml", "alt_pg_ml")

elisa <- elisa_raw %>%
  mutate(
    mouse_id = str_trim(as.character(mouse_id)),
    afp_ng_ml = suppressWarnings(as.numeric(afp_ng_ml)),
    alt_pg_ml = suppressWarnings(as.numeric(alt_pg_ml)),
    alt_undiluted_ng_ml = alt_pg_ml * 0.2
  ) %>%
  filter(!is.na(afp_ng_ml) | !is.na(alt_undiluted_ng_ml)) %>%
  inner_join(key, by = "mouse_id")

stopifnot("Expected 51 assayed mice in AFP_ELISA_wayne.xlsx" = nrow(elisa) == 51)
elisa$genotype <- factor(elisa$genotype, levels = geno_order)

cat("\n--- Panel B Mann-Whitney U Tests (n = 51, 741 -> WT) ---\n")
for (col in c("alt_undiluted_ng_ml", "afp_ng_ml")) {
  for (pair in list(c("TSC KO", "WT"), c("TSC KO", "TFE3 KO"), c("TSC KO", "DKO"), c("DKO", "WT"))) {
    va <- elisa[[col]][elisa$genotype == pair[1]]
    vb <- elisa[[col]][elisa$genotype == pair[2]]
    wt <- wilcox.test(va, vb, exact = FALSE)
    cat(sprintf("  %-20s %s (med=%.1f) vs %s (med=%.1f): p = %.5f\n",
                col, pair[1], median(va, na.rm = TRUE), pair[2], median(vb, na.rm = TRUE), wt$p.value))
  }
}

pB_ALT <- ggplot(elisa, aes(x = alt_undiluted_ng_ml, y = genotype)) +
  geom_boxplot(width = 0.56, fill = "#B3B3B3", colour = "black", linewidth = 0.4, outlier.shape = NA) +
  geom_point(size = 0.85, colour = "black", position = position_jitter(width = 0, height = 0.14, seed = 42)) +
  scale_y_discrete(labels = geno_labels) +
  scale_x_continuous(limits = c(0, 2000), breaks = seq(0, 2000, 500), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "ALT (ng/mL)", y = NULL) +
  theme_fig4
save_pdf(pB_ALT, "Fig4B_ALT.pdf", 2.35, 1.15)

pB_AFP <- ggplot(elisa, aes(x = afp_ng_ml, y = genotype)) +
  geom_boxplot(width = 0.56, fill = "#B3B3B3", colour = "black", linewidth = 0.4, outlier.shape = NA) +
  geom_point(size = 0.85, colour = "black", position = position_jitter(width = 0, height = 0.14, seed = 42)) +
  scale_y_discrete(labels = geno_labels) +
  scale_x_continuous(limits = c(0, 260), breaks = seq(0, 250, 50), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "AFP (ng/mL)", y = NULL) +
  theme_fig4
save_pdf(pB_AFP, "Fig4B_AFP.pdf", 2.35, 1.15)

# ==============================================================================
# 4. Panel F — Western Blot Quantification (Fig4F_quant.xlsx)
# ==============================================================================
wb_path <- file.path(DATA_DIR, "Fig4F_quant.xlsx")
stopifnot(file.exists(wb_path))
wb <- read_excel(wb_path, sheet = "Sheet1", range = "A1:F16")
colnames(wb) <- c("genotype", "pS6K_wb", "pS6K", "S6K_wb", "S6K", "ratio")
wb <- wb %>%
  mutate(genotype = factor(str_trim(genotype), levels = c("WT", "TSC KO", "dKO")))
stopifnot("Expected 15 WB lanes (5 per genotype)" = nrow(wb) == 15)

wb_sum <- wb %>%
  group_by(genotype) %>%
  summarise(
    pS6K_mean = mean(pS6K), pS6K_sem = sd(pS6K) / sqrt(n()),
    ratio_mean = mean(ratio), ratio_sem = sd(ratio) / sqrt(n()),
    .groups = "drop"
  )

cat("\n--- Panel F Mann-Whitney U Tests (n = 5/group) ---\n")
for (col in c("pS6K", "ratio")) {
  for (pair in list(c("WT", "TSC KO"), c("WT", "dKO"), c("TSC KO", "dKO"))) {
    va <- wb[[col]][wb$genotype == pair[1]]
    vb <- wb[[col]][wb$genotype == pair[2]]
    wt <- wilcox.test(va, vb, exact = FALSE)
    cat(sprintf("  %-6s %s vs %s: p = %.5f\n", col, pair[1], pair[2], wt$p.value))
  }
}

wb_labels <- c("WT", expression(TSC^LKO), "dKO")

pF1 <- ggplot() +
  geom_col(data = wb_sum, aes(x = pS6K_mean, y = genotype), width = 0.56,
           fill = "#B3B3B3", colour = "black", linewidth = 0.4) +
  geom_errorbarh(data = wb_sum, aes(y = genotype, xmin = pmax(0, pS6K_mean - pS6K_sem), xmax = pS6K_mean + pS6K_sem),
                 height = 0.22, linewidth = 0.4, colour = "black") +
  geom_point(data = wb, aes(x = pS6K, y = genotype), size = 1.0, colour = "black",
             position = position_jitter(width = 0, height = 0.10, seed = 42)) +
  scale_y_discrete(labels = wb_labels) +
  scale_x_continuous(limits = c(0, 260), breaks = seq(0, 250, 50), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "pS6K (a.u.)", y = NULL) +
  theme_fig4
save_pdf(pF1, "Fig4F_pS6K.pdf", 2.0, 1.15)

pF2 <- ggplot() +
  geom_col(data = wb_sum, aes(x = ratio_mean, y = genotype), width = 0.56,
           fill = "#B3B3B3", colour = "black", linewidth = 0.4) +
  geom_errorbarh(data = wb_sum, aes(y = genotype, xmin = pmax(0, ratio_mean - ratio_sem), xmax = ratio_mean + ratio_sem),
                 height = 0.22, linewidth = 0.4, colour = "black") +
  geom_point(data = wb, aes(x = ratio, y = genotype), size = 1.0, colour = "black",
             position = position_jitter(width = 0, height = 0.10, seed = 42)) +
  scale_y_discrete(labels = wb_labels) +
  scale_x_continuous(limits = c(0, 2.15), breaks = seq(0, 2.0, 0.5), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "pS6K/S6K", y = NULL) +
  theme_fig4
save_pdf(pF2, "Fig4F_pS6K_ratio.pdf", 2.0, 1.15)

cat("\n[done] Figure 4 R script completed with 0 errors.\n")
