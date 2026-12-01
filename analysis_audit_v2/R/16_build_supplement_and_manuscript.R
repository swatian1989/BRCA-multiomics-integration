###############################################################################
# 16_build_supplement_and_manuscript.R
#  * manuscript/Supplementary_Tables.xlsx  (README sheet + one sheet per table)
#  * manuscript/Supplementary_Figures.docx (figures/supplementary/*.png + legends)
#  * manuscript/Manuscript.docx            (manuscript/manuscript.md with embedded
#    figures and tables; Markdown subset -> Word via officer/flextable)
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(openxlsx); library(officer); library(flextable) })
MAN <- file.path(AUDIT, "manuscript"); dir.create(MAN, showWarnings = FALSE)
need <- file.path(MAN, c("supplementary_tables_index.csv", "supplementary_figures_index.csv", "manuscript_src.md"))
if (!all(file.exists(need)) || !file.exists(file.path(AUDIT, "docs", "reference_keys.csv"))) {
  message("Manuscript sources are kept locally and are not part of the public repository; ",
          "document build skipped. All analysis tables and figures were produced by the earlier steps.")
  quit(save = "no", status = 0)
}

## A. Supplementary tables ------------------------------------------------------------
st <- fread(file.path(MAN, "supplementary_tables_index.csv"))   # id, file, title, evidence_source
wb <- createWorkbook()
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(
  Item = c("Study", "Evidence sources", "Thresholds", "Generated"),
  Description = c("Covariate-adjusted integration of promoter DNA methylation and expression in patient-matched TCGA breast tumours with independent replication",
                  "TCGA = patient-matched discovery; RPPA = same TCGA cohort; EXT = independent cohorts (GSE15852, GSE42568, GSE69914, CPTAC-BRCA 2020, METABRIC); MODEL = CCLE breast cell lines",
                  "BH FDR < 0.05; |log2FC| >= 1 (RNA); |delta beta| >= 0.10 (promoter methylation)", format(Sys.time(), "%Y-%m-%d %H:%M"))))
writeData(wb, "README", st[, .(Sheet = id, Title = title, `Evidence source` = evidence_source, `Source file` = file)], startRow = 7)
hs <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1", border = "bottom")
for (i in seq_len(nrow(st))) {
  f <- file.path(TAB, st$file[i]); if (!file.exists(f)) { warning("missing ", f); next }
  x <- fread(f)
  addWorksheet(wb, st$id[i])
  writeData(wb, st$id[i], paste0(st$id[i], ". ", st$title[i], "  [", st$evidence_source[i], "]"), startRow = 1)
  writeData(wb, st$id[i], x, startRow = 3, headerStyle = hs)
  freezePane(wb, st$id[i], firstActiveRow = 4)
  setColWidths(wb, st$id[i], cols = seq_len(min(ncol(x), 40)), widths = "auto")
}
saveWorkbook(wb, file.path(MAN, "Supplementary_Tables.xlsx"), overwrite = TRUE)
log_msg("wrote Supplementary_Tables.xlsx with", nrow(st), "tables")

## helpers: PNG size, inline markdown, tables ------------------------------------------
png_dim <- function(f) { con <- file(f, "rb"); on.exit(close(con)); h <- readBin(con, "raw", 24)
  c(w = sum(as.integer(h[17:20]) * 256^(3:0)), h = sum(as.integer(h[21:24]) * 256^(3:0))) }
inline <- function(txt, size = 11) {
  toks <- regmatches(txt, gregexpr("\\*\\*[^*]+\\*\\*|\\*[^* ][^*]*\\*|`[^`]+`|[^*`]+|[*`]", txt))[[1]]
  runs <- lapply(toks, function(t) {
    if (grepl("^\\*\\*.+\\*\\*$", t)) ftext(gsub("^\\*\\*|\\*\\*$", "", t), fp_text(bold = TRUE, font.size = size, font.family = "Calibri"))
    else if (grepl("^\\*.+\\*$", t)) ftext(gsub("^\\*|\\*$", "", t), fp_text(italic = TRUE, font.size = size, font.family = "Calibri"))
    else if (grepl("^`.+`$", t)) ftext(gsub("^`|`$", "", t), fp_text(font.size = size - 1, font.family = "Consolas"))
    else ftext(gsub("\\[([^]]+)\\]\\(([^)]+)\\)", "\\1", t), fp_text(font.size = size, font.family = "Calibri"))
  })
  do.call(fpar, c(runs, list(fp_p = fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 4))))
}
md_table <- function(lines) {
  rows <- lapply(lines, function(l) trimws(strsplit(sub("^\\|", "", sub("\\|\\s*$", "", l)), "|", fixed = TRUE)[[1]]))
  rows <- rows[!vapply(rows, function(r) all(grepl("^:?-{2,}:?$", r)), logical(1))]
  hdr <- rows[[1]]; body <- do.call(rbind, lapply(rows[-1], function(r) { length(r) <- length(hdr); r }))
  df <- as.data.frame(body, stringsAsFactors = FALSE); names(df) <- make.unique(gsub("\\*\\*", "", hdr))
  df[] <- lapply(df, function(z) gsub("\\*\\*", "", gsub("`", "", z)))
  ft <- flextable(df); ft <- theme_booktabs(ft); ft <- fontsize(ft, size = 8, part = "all"); ft <- font(ft, fontname = "Calibri", part = "all")
  ft <- bold(ft, part = "header"); ft <- set_table_properties(ft, layout = "autofit", width = 1); ft
}
md_to_docx <- function(md, out, base) {
  L <- readLines(md, encoding = "UTF-8"); doc <- read_docx(); buf <- character(); i <- 1
  flush <- function() { if (length(buf)) { doc <<- body_add_fpar(doc, inline(paste(buf, collapse = " "))); buf <<- character() } }
  while (i <= length(L)) {
    l <- L[i]
    if (grepl("^\\s*<!--", l)) { while (!grepl("-->", L[i])) i <- i + 1; i <- i + 1; next }
    if (!nzchar(trimws(l)) || grepl("^---+\\s*$", l)) { flush(); i <- i + 1; next }
    if (grepl("^# ", l)) { flush(); doc <- body_add_fpar(doc, fpar(ftext(sub("^# ", "", l), fp_text(bold = TRUE, font.size = 16, font.family = "Calibri")), fp_p = fp_par(text.align = "center", padding.bottom = 12))) }
    else if (grepl("^## ", l)) { flush(); doc <- body_add_par(doc, sub("^## ", "", l), style = "heading 1") }
    else if (grepl("^### ", l)) { flush(); doc <- body_add_par(doc, sub("^### ", "", l), style = "heading 2") }
    else if (grepl("^#### ", l)) { flush(); doc <- body_add_par(doc, sub("^#### ", "", l), style = "heading 3") }
    else if (grepl("^!\\[", l)) { flush()
      src <- file.path(base, sub("^!\\[[^]]*\\]\\(([^)]+)\\).*", "\\1", l)); d <- png_dim(src); w <- 6.5
      doc <- body_add_img(doc, src = src, width = w, height = w * d[["h"]] / d[["w"]], style = "centered") }
    else if (grepl("^\\{\\{TABLE:", l)) { flush(); f <- sub("^\\{\\{TABLE:([^}]+)\\}\\}.*$", "\\1", l)
      x <- as.data.frame(fread(file.path(TAB, f), colClasses = "character"))
      ft <- flextable(x); ft <- theme_booktabs(ft); ft <- fontsize(ft, size = 7.5, part = "all"); ft <- font(ft, fontname = "Calibri", part = "all")
      ft <- bold(ft, part = "header"); ft <- set_table_properties(ft, layout = "autofit", width = 1)
      doc <- body_add_flextable(doc, ft); doc <- body_add_par(doc, "") }
    else if (grepl("^\\|", l)) { flush(); tl <- character(); while (i <= length(L) && grepl("^\\|", L[i])) { tl <- c(tl, L[i]); i <- i + 1 }
      doc <- body_add_flextable(doc, md_table(tl)); doc <- body_add_par(doc, ""); next }
    else if (grepl("^\\s*[-*] ", l)) { flush(); doc <- body_add_fpar(doc, inline(paste0("• ", sub("^\\s*[-*] ", "", l)))) }
    else if (grepl("^\\s*[0-9]+\\. ", l)) { flush(); doc <- body_add_fpar(doc, inline(trimws(l))) }
    else if (grepl("^> ", l)) { flush(); doc <- body_add_fpar(doc, inline(paste0("*", sub("^> ", "", l), "*"))) }
    else if (grepl("^\\\\newpage", l)) { flush(); doc <- body_add_break(doc) }
    else buf <- c(buf, trimws(l))
    i <- i + 1
  }
  flush(); print(doc, target = out); log_msg("wrote", out)
}

## B. Supplementary figures -------------------------------------------------------------
sf <- fread(file.path(MAN, "supplementary_figures_index.csv"))   # id, file, legend
doc <- read_docx()
doc <- body_add_fpar(doc, fpar(ftext("Supplementary Figures", fp_text(bold = TRUE, font.size = 16)), fp_p = fp_par(text.align = "center")))
for (i in seq_len(nrow(sf))) {
  f <- file.path(FIG, sf$file[i]); if (!file.exists(f)) { warning("missing ", f); next }
  d <- png_dim(f); doc <- body_add_img(doc, f, width = 6.3, height = 6.3 * d[["h"]] / d[["w"]], style = "centered")
  doc <- body_add_fpar(doc, inline(paste0("**", sf$id[i], ".** ", sf$legend[i]), size = 10))
  if (i < nrow(sf)) doc <- body_add_break(doc)
}
print(doc, target = file.path(MAN, "Supplementary_Figures.docx")); log_msg("wrote Supplementary_Figures.docx")

## C. Manuscript: number citations, append references, build .docx --------------------
## manuscript_src.md uses keys such as [@Bray2024; @Perou2000]; keys map to verified
## PubMed/Crossref records in docs/reference_keys.csv (PMID + DOI).
refs <- fread(file.path(AUDIT, "docs", "reference_keys.csv"), colClasses = "character", encoding = "UTF-8")
src <- readLines(file.path(MAN, "manuscript_src.md"), encoding = "UTF-8")
body <- enc2utf8(paste(src, collapse = "\n"))
groups <- regmatches(body, gregexpr("\\[@[^]]+\\]", body))[[1]]
keys <- unique(unlist(lapply(groups, function(g) gsub("^@", "", trimws(strsplit(gsub("^\\[|\\]$", "", g), ";")[[1]])))))
miss <- setdiff(keys, refs$key); if (length(miss)) stop("Citation keys without a verified reference: ", paste(miss, collapse = ", "))
num <- setNames(seq_along(keys), keys)
compress <- function(v) { v <- sort(unique(v)); out <- c(); i <- 1
  while (i <= length(v)) { j <- i; while (j < length(v) && v[j + 1] == v[j] + 1) j <- j + 1
    out <- c(out, if (j - i >= 2) paste0(v[i], "-", v[j]) else if (j > i) paste(v[i:j], collapse = ",") else v[i]); i <- j + 1 }
  paste(out, collapse = ",") }
for (g in unique(groups)) {
  k <- gsub("^@", "", trimws(strsplit(gsub("^\\[|\\]$", "", g), ";")[[1]]))
  body <- gsub(g, paste0("[", compress(num[k]), "]"), body, fixed = TRUE)
}
rl <- refs[match(keys, key)]
reflines <- sprintf("%d. %s%s%s", seq_along(keys), gsub("et al\\.\\.", "et al.", rl$reference),
                    ifelse(nzchar(rl$pmid), paste0(" PMID: ", rl$pmid, "."), ""), ifelse(nzchar(rl$doi), paste0(" doi:", rl$doi), ""))
body <- sub("<!-- REFERENCES -->", enc2utf8(paste(c("## References", "", reflines), collapse = "\n")), body, fixed = TRUE)
writeLines(body, file.path(MAN, "manuscript.md"), useBytes = TRUE)
log_msg("citations:", length(keys), "unique references numbered")
md_to_docx(file.path(MAN, "manuscript.md"), file.path(MAN, "Manuscript.docx"), base = MAN)
