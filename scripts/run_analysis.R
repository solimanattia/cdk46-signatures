# Do CDK4/6 inhibitor resistance signatures add information beyond proliferation?
# Cohort: GSE186901 (HR+/HER2- metastatic breast cancer, palbociclib + endocrine therapy)
# Run from the project folder:  Rscript scripts/run_analysis.R
# Needs R and the 'survival' package. Runtime: a few minutes.

library(survival)
dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
options(width = 150)
BLUE <- "#0072B2"
ORANGE <- "#D55E00"

# ---- 1. Load data ------------------------------------------------------------
geo_file <- "data/GSE186901_palbo_geo_tpm_mat.txt.gz"
if (!file.exists(geo_file)) {
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186901/suppl/",
                       basename(geo_file)), geo_file, mode = "wb")
}
tpm <- read.delim(geo_file, check.names = FALSE)
expr <- as.matrix(tpm[, -(1:2)])
rownames(expr) <- tpm$gene_name
colnames(expr) <- sub("_WTS$", "", colnames(expr))
clin <- read.csv("data/clinical_baseline.csv")   # from Table S1b of the original paper
annot <- read.csv("data/sample_annotation.csv")  # from Table S1c of the original paper
annot <- annot[match(colnames(expr), annot$sample), ]
stopifnot(ncol(expr) == 90, !anyNA(expr), !anyDuplicated(rownames(expr)),
          !anyNA(annot$sample), nrow(clin) == 64, sum(clin$event) == 47)

# ---- 2. Rescale: the deposited TPM columns do not sum to one million -----------
total <- colSums(expr)
expr_n <- t(t(expr) / total) * 1e6

# ---- 3. Quality control: olfactory receptor (OR) genes as a DNA-like signal ----
or_genes <- grepl("^OR[0-9]+[A-Z]+[0-9]+", rownames(expr_n))
or_score <- colMeans(expr_n[or_genes, ])
pass <- or_score <= 5   # cutoff fixed before looking at expression vs outcome
write.csv(data.frame(sample = colnames(expr), total_tpm = round(total),
                     genes_detected = colSums(expr_n > 1),
                     or_score = round(or_score, 2), pass = pass),
          "results/qc_samples.csv", row.names = FALSE)

pca_input <- log2(expr_n[rowSums(expr_n > 1) >= 18, ] + 1)
v <- apply(pca_input, 1, var)
pca <- prcomp(t(pca_input[order(v, decreasing = TRUE)[1:2000], ]))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
png("results/fig1_pca.png", width = 1800, height = 1300, res = 200)
plot(pca$x[, 1:2], cex = 1.1,
     col = ifelse(!pass, "black", ifelse(annot$liver, ORANGE, "grey55")),
     pch = ifelse(annot$ffpe, 17, 19),
     xlab = paste0("PC1 (", pct[1], "%)"), ylab = paste0("PC2 (", pct[2], "%)"))
legend("bottomright", c("Failed QC", "Liver biopsy", "Other site", "FFPE", "Not FFPE"),
       pch = c(15, 15, 15, 17, 19), col = c("black", ORANGE, "grey55", "grey30", "grey30"), bty = "n")
invisible(dev.off())

# ---- 4. Analysis set: baseline samples that pass QC ----------------------------
expr_c <- expr_n[, pass]
log_c <- log2(expr_c[rowSums(expr_c > 1) >= 17, ] + 1)
clin$sample <- paste0(clin$patient, "_Baseline")
d <- clin[pass[match(clin$sample, colnames(expr))], ]
d$ffpe <- annot$ffpe[match(d$sample, annot$sample)]
d$later_line <- d$line == 2
base <- log_c[, d$sample]
Z <- t(scale(t(base)))
Z <- Z[rowSums(is.na(Z)) == 0, ]

# ---- 5. Gene lists (frozen before testing) -------------------------------------
prolif_genes <- c("BIRC5", "CCNB1", "CDC20", "CEP55", "MKI67", "NDC80",
                  "NUF2", "PTTG1", "RRM2", "TYMS", "UBE2C")
rbsig <- scan(text = "CDC45 TPX2 CCNB2 CDCA5 CCNA2 MYBL2 UBE2C CDCA3 MCM10 FOXM1 BIRC5 CENPA
  AURKB KIF2C CDCA8 TICRR ORC1 PLK1 EXO1 RAD54L CEP55 CDC20 CENPI AURKA TROAP POLQ KIF4A CLSPN
  BUB1 BLM RAD51 NDC80 CENPO CDT1 DEPDC1B NCAPH BUB1B CENPE KIF4B PKMYT1 DLGAP5 MELK KIF20A PTTG1
  TRIP13 GTSE1 SPC25 CDC25A CENPM PTTG2 FAM83D CENPN ORC6 CHEK1 CDKN3 KIF11 MTFR2 KIF23 NUF2 PIF1
  ASPM DEPDC1 NEIL3 SGOL1 KIFC1 MCM7 MKI67 TTK KIF14 OIP5 NUSAP1 ASF1B FAM64A MND1 STIL RRM2 PRC1
  ANLN FANCI SKA1 SKA3 MCM4 ARHGAP11A KIF15 AUNIP CENPW PTTG3P", what = "", quiet = TRUE)
s2_up <- c("CCNE1", "CPT1A", "ERG", "LRP5", "TMPRSS2")
s2_down <- c("MAP3K1", "SLC38A2", "STC2", "TFDP2")
signatures <- list(
  "CCNE1" = list(up = "CCNE1", down = NULL),
  "PALOMA-3 (equal wt)" = list(up = s2_up, down = s2_down),   # original weights not available
  "RBsig" = list(up = rbsig, down = NULL),
  "RBsig without 9" = list(up = setdiff(rbsig, prolif_genes), down = NULL))

avg <- function(g) colMeans(Z[intersect(g, rownames(Z)), , drop = FALSE])
raw_score <- function(up, down) if (is.null(down)) avg(up) else avg(up) - avg(down)
z1 <- function(x) as.numeric(scale(x))

# ---- 6. Positive control: proliferation ----------------------------------------
d$prolif <- z1(avg(prolif_genes))
cox_row <- function(fit) {
  s <- summary(fit)
  c(HR = s$conf.int[1, 1], low = s$conf.int[1, 3], high = s$conf.int[1, 4],
    p = s$coefficients[1, 5])
}
fit_uni <- coxph(Surv(pfs, event) ~ prolif, data = d)
fit_adj <- coxph(Surv(pfs, event) ~ prolif + later_line + ffpe, data = d)
prolif_res <- rbind(alone = cox_row(fit_uni), adjusted_line_ffpe = cox_row(fit_adj))
write.csv(prolif_res, "results/proliferation_cox.csv")
capture.output(cox.zph(fit_adj), file = "results/proportional_hazards_test.txt")

d$group <- factor(ifelse(d$prolif > median(d$prolif), "High", "Low"), levels = c("Low", "High"))
png("results/fig2_km_proliferation.png", width = 1600, height = 1300, res = 200)
plot(survfit(Surv(pfs, event) ~ group, data = d), col = c(BLUE, ORANGE), lwd = 2.5,
     mark.time = TRUE, xlab = "Months on palbociclib + endocrine therapy",
     ylab = "Progression-free survival")
legend("topright", c("Low proliferation", "High proliferation"), col = c(BLUE, ORANGE),
       lwd = 2.5, bty = "n")
invisible(dev.off())

# ---- 7. Signatures, alone and adjusted for proliferation -------------------------
res <- t(sapply(signatures, function(g) {
  s <- z1(raw_score(g$up, g$down))
  alone <- cox_row(coxph(Surv(d$pfs, d$event) ~ s))
  adj <- cox_row(coxph(Surv(d$pfs, d$event) ~ s + d$prolif))
  names(adj) <- paste0(names(adj), "_adj")
  c(rho_prolif = cor(s, d$prolif, method = "spearman"), alone, adj)
}))
res <- cbind(res, FDR = p.adjust(res[, "p"], "BH"))
write.csv(res, "results/signature_cox.csv")

y <- 4:1
png("results/fig3_forest_signatures.png", width = 1800, height = 1100, res = 200)
par(mar = c(5, 11, 2, 1))
plot(NA, xlim = c(0.7, 14), ylim = c(0.5, 4.8), log = "x", yaxt = "n",
     xlab = "Hazard ratio per 1 SD (95% CI, log scale)", ylab = "")
abline(v = 1, lty = 2, col = "grey50")
segments(res[, "low"], y + 0.12, res[, "high"], y + 0.12, col = BLUE, lwd = 2.5)
points(res[, "HR"], y + 0.12, pch = 19, col = BLUE, cex = 1.3)
segments(res[, "low_adj"], y - 0.12, res[, "high_adj"], y - 0.12, col = ORANGE, lwd = 2.5)
points(res[, "HR_adj"], y - 0.12, pch = 17, col = ORANGE, cex = 1.3)
axis(2, at = y, las = 1, tick = FALSE, labels = rownames(res))
legend("topright", c("Alone", "Adjusted for proliferation"), pch = c(19, 17),
       col = c(BLUE, ORANGE), bty = "n")
invisible(dev.off())

# ---- 8. Comparison with 1,000 random gene sets, matched on size and expression ----
set.seed(42)
bin <- cut(rank(rowMeans(base[rownames(Z), ])), 10, labels = FALSE)
names(bin) <- rownames(Z)
free <- setdiff(names(bin), c(rbsig, s2_up, s2_down, prolif_genes))
pool <- split(free, bin[free])
draw <- function(g) {
  n <- table(bin[intersect(g, names(bin))])
  unlist(lapply(names(n), function(b) sample(pool[[b]], n[[b]])))
}
cox_z <- function(s) summary(coxph(Surv(d$pfs, d$event) ~ s))$coefficients[1, 4]
rand_test <- function(g) {
  obs <- cox_z(raw_score(g$up, g$down))
  r <- replicate(1000, {
    u <- draw(g$up)
    w <- if (is.null(g$down)) NULL else draw(g$down)
    cox_z(raw_score(u, w))
  })
  c(z = obs, pct_random_sig = 100 * mean(abs(r) > 1.96),
    p_vs_random = (1 + sum(abs(r) >= abs(obs))) / 1001)
}
rnd <- t(sapply(c(list(Proliferation = list(up = prolif_genes, down = NULL)), signatures), rand_test))
write.csv(rnd, "results/random_sets.csv")

# ---- 9. Sensitivity of the proliferation result to the QC rule --------------------
L <- log2(expr_n + 1)
clin$or <- log10(or_score[clin$sample] + 0.01)
sens <- function(use, adjust = FALSE) {
  x <- clin[use, ]
  x$s <- z1(colMeans(t(scale(t(L[prolif_genes, x$sample])))))
  f <- if (adjust) Surv(pfs, event) ~ s + or else Surv(pfs, event) ~ s
  c(n = nrow(x), events = sum(x$event), cox_row(coxph(f, data = x)))
}
ok <- pass[clin$sample]
sens_res <- rbind(primary = sens(ok), all_samples = sens(rep(TRUE, nrow(clin))),
                  drop_top3 = sens(clin$or < log10(20)), adjusted_for_or = sens(ok, TRUE))
write.csv(sens_res, "results/sensitivity.csv")

# ---- 10. Print, and check against the interactive analysis of 2026-12-26 ------------
capture.output(sessionInfo(), file = "results/session_info.txt")
print(round(prolif_res, 4)); print(round(res, 3)); print(round(rnd, 3)); print(round(sens_res, 4))
check <- c(
  patients   = nrow(d) == 59 && sum(d$event) == 44,
  prolif     = abs(prolif_res["alone", "HR"] - 1.74) < 0.01,
  signatures = all(abs(res[, "HR"] - c(1.732, 1.222, 1.857, 1.860)) < 0.002),
  adjusted   = all(abs(res[, "HR_adj"] - c(1.425, 1.168, 3.272, 2.759)) < 0.002),
  random_z   = all(abs(rnd[, "z"] - c(3.264, 3.158, 1.386, 3.576, 3.589)) < 0.002))
print(check)
if (all(check)) cat("\nALL CHECKS PASSED\n") else cat("\nSOME CHECKS FAILED\n")
