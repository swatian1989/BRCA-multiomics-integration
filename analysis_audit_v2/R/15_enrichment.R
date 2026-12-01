###############################################################################
# 15_enrichment.R - GO Biological Process over-representation (limma::goana)
# Tier 1 hypermethylated/down and hypomethylated/up genes against the universe
# of genes that had both RNA and promoter-methylation results.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(limma); library(org.Hs.eg.db); library(AnnotationDbi) })
d <- fread(file.path(TAB, "candidates_patient_matched_all_genes.csv"))
uni <- d[!is.na(lfc_paired) & !is.na(dbeta_paired), symbol]
eg <- suppressMessages(mapIds(org.Hs.eg.db, uni, "ENTREZID", "SYMBOL", multiVals = "first"))
eg <- eg[!is.na(eg)]
sets <- list(hyper_down = d[tier == "Tier 1: convergent" & pattern == "hypermethylated / down", symbol],
             hypo_up = d[tier == "Tier 1: convergent" & pattern == "hypomethylated / up", symbol])
sets <- lapply(sets, function(s) unname(eg[intersect(s, names(eg))]))
log_msg("universe:", length(eg), "| hyper_down:", length(sets$hyper_down), "| hypo_up:", length(sets$hypo_up))
go <- goana(sets, universe = unname(eg), species = "Hs")
go <- go[go$Ont == "BP" & go$N >= 10 & go$N <= 500, ]
out <- rbindlist(lapply(names(sets), function(s) {
  pcol <- paste0("P.", s); z <- data.table(GO = rownames(go), term = go$Term, size = go$N, overlap = go[[s]], p = go[[pcol]])
  z[, `:=`(set = s, fdr = p.adjust(p, "BH"))][order(p)]
}))
write_tab(out[fdr < 0.25], "enrichment_GO_BP_tier1.csv")
print(out[fdr < 0.05, .(set, term, size, overlap, p = signif(p, 3), fdr = signif(fdr, 3))][order(set, p)][, head(.SD, 10), by = set])
