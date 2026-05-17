library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

# ── 1. Read and filter NRF1 target genes ────────────────────────
target_genes <- readLines("nrf1_genes.txt")
target_genes <- target_genes[target_genes != "" & !is.na(target_genes)]
cat("Total genes loaded:", length(target_genes), "\n")

# ── 2. Convert gene symbols to Entrez IDs ─────────────────────
entrez_mapping <- bitr(target_genes,
                       fromType = "SYMBOL",
                       toType   = "ENTREZID",
                       OrgDb    = org.Hs.eg.db)
cat("Successfully mapped:", nrow(entrez_mapping), "genes\n")

# ── 3. Perform GO enrichment analysis (BP ontology) ─────────────
enrichment <- enrichGO(gene          = entrez_mapping$ENTREZID,
                       OrgDb         = org.Hs.eg.db,
                       ont           = "BP",
                       pAdjustMethod = "BH",
                       pvalueCutoff  = 0.05,
                       qvalueCutoff  = 0.05,
                       readable      = TRUE)

cat("Enriched GO terms found:", nrow(as.data.frame(enrichment)), "\n")

# ── 4. Export enrichment results to CSV ────────────────────────
write.csv(as.data.frame(enrichment), "go_results.csv", row.names = FALSE)
cat("Saved: go_results.csv\n")

# ── 5. Generate dot plot visualization ─────────────────────────
png("go_dotplot.png", width = 1400, height = 900, res = 130)
print(dotplot(enrichment,
              showCategory = 20,
              title = "GO Biological Process — NRF1 Target Genes"))
dev.off()
cat("Saved: go_dotplot.png\n")

# ── 6. Create bar plot of GO terms ─────────────────────────────
png("go_barplot.png", width = 1400, height = 900, res = 130)
print(barplot(enrichment,
              showCategory = 20,
              title = "GO Enrichment — NRF1 Target Genes"))
dev.off()
cat("Saved: go_barplot.png\n")

# ── 7. Plot gene-concept network ────────────────────────────────
png("go_cnetplot.png", width = 1600, height = 1200, res = 130)
print(cnetplot(enrichment, showCategory = 10))
dev.off()
cat("Saved: go_cnetplot.png\n")

cat("\n✓ All done!\n")