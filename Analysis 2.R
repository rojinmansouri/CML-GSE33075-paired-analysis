# GSE33075 paired analysis - Rojin Mansouri
library(GEOquery)

# Lightweight download (old ExpressionSet format, no platform annotation)
gse  <- getGEO("GSE33075", GSEMatrix = TRUE, getGPL = FALSE,
               returnType = "ExpressionSet")
eset <- gse[[1]]
expr <- Biobase::exprs(eset)
pd   <- Biobase::pData(eset)
rm(gse, eset); gc()

# Groups: letter = patient, last digit = time (1 diagnosis, 2 week 4)
pd$patient <- sub("^CML_[0-9]+_([A-Z])[0-9]$", "\\1", pd$title)
pd$time    <- sub("^CML_[0-9]+_[A-Z]([0-9])$", "\\1", pd$title)
pd$group   <- ifelse(grepl("^NOLEU", pd$title), "healthy",
              ifelse(pd$time == "1", "diagnosis", "week4"))

# Save small copies, so next time we do not need to download again
saveRDS(expr, "expr.rds")
saveRDS(pd,   "pd.rds")
# Paired analysis with limma (patient as block, week4 vs diagnosis)
library(limma)
keep <- pd$group != "healthy"
e <- expr[, keep]; p <- pd[keep, ]
p$group   <- factor(p$group, levels = c("diagnosis", "week4"))
p$patient <- factor(p$patient)
design <- model.matrix(~ patient + group, data = p)
fit <- eBayes(lmFit(e, design))
res <- topTable(fit, coef = "groupweek4", number = Inf, adjust.method = "BH")
write.csv(res, "paired_results.csv")
# QC plots
boxplot(expr, las = 2, cex.axis = 0.4, main = "GSE33075 expression")

v   <- apply(expr, 1, var)
top <- order(v, decreasing = TRUE)[1:5000]
pca <- prcomp(t(expr[top, ]), scale. = TRUE)
col <- c(diagnosis = "red", week4 = "blue", healthy = "darkgreen")[pd$group]
plot(pca$x[, 1], pca$x[, 2], col = col, pch = 19,
     xlab = "PC1", ylab = "PC2", main = "PCA")
legend("topright", legend = c("diagnosis", "week4", "healthy"),
       col = c("red", "blue", "darkgreen"), pch = 19)

# Volcano plot
plot(res$logFC, -log10(res$adj.P.Val), pch = 20, cex = 0.4,
     col = ifelse(res$adj.P.Val < 0.05 & abs(res$logFC) > 0.6, "red", "grey"),
     xlab = "log2 fold change (week4 vs diagnosis)", ylab = "-log10 FDR",
     main = "GSE33075 paired analysis")
abline(h = -log10(0.05), lty = 2)
abline(v = c(-0.6, 0.6), lty = 2)

# Summary numbers
sum(res$adj.P.Val < 0.05)                              # 7972
sum(res$adj.P.Val < 0.05 & abs(res$logFC) > 0.6)       # 4712
sum(res$adj.P.Val < 0.05 & res$logFC > 0)              # 3867 up
sum(res$adj.P.Val < 0.05 & res$logFC < 0)              # 4105 down
