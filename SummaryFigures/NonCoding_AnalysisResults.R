##########################################################
# Summarize and visualize noncoding masks analysis results
# Yidan Cui
# Initiate date: 2025/02/21
# Current date: 2026/12/07
##########################################################

## calibrate is used to label the top hits in the Manhattan plot (annotateP)
library(calibrate)

setwd("/PATH/TO/RESULTS")

## genes_info is an internal dataset of SurvSTAAR
genes_info = SurvSTAAR:::genes_info

geneNonCoding_all = NULL

file = list.files(path = paste0("./"), pattern = ".rda")
filename = paste0("./", file)
pb <- txtProgressBar(min = 1, max = length(filename), style = 3)


for (i in 1:length(filename)) {
  rap_load_as(filename[i], "geneNonCoding_temp")
  geneNonCoding_all = c(geneNonCoding_all, geneNonCoding_temp)
  setTxtProgressBar(pb, i)
}


## SurvSTAAR-O p-value, number of rare variants (num_variant) and cumulative MAC (cMAC) of each category
## (num_variant and cMAC are NA if the category is skipped)
category_summary = function(result) {
  out = list()
  for (k in names(result$SurvSTAAR_O_all)) {
    out[[k]] = result$SurvSTAAR_O_all[[k]]
    out[[paste0(k, "_num_variant")]] = if (is.null(result[[k]][["num_variant"]])) NA else result[[k]][["num_variant"]]
    out[[paste0(k, "_cMAC")]] = if (is.null(result[[k]][["cMAC"]])) NA else result[[k]][["cMAC"]]
  }
  as.data.frame(out, check.names = FALSE)
}

survstaar_noncoding = NULL
pb <- txtProgressBar(min = 1, max = length(geneNonCoding_all), style = 3)

for (j in 1:length(geneNonCoding_all)) {

  ## genes with an error have no results (they are listed in no_results below)
  if (inherits(geneNonCoding_all[[j]], "try-error")) next

  survstaar_noncoding_temp = cbind(geneNonCoding_all[[j]]$gene_info, category_summary(geneNonCoding_all[[j]]))

  survstaar_noncoding = rbind(survstaar_noncoding, survstaar_noncoding_temp)

  setTxtProgressBar(pb, j)
}

table(survstaar_noncoding$Chr)
table(genes_info$Chr)

no_results = setdiff(genes_info$Gene, survstaar_noncoding$Gene)
genes_info[which(genes_info$Gene %in% no_results),]

survstaar_noncoding = survstaar_noncoding[na.omit(match(genes_info$Gene, survstaar_noncoding$Gene)),]
genes_info$mid_pos = (genes_info$Start_POS + genes_info$End_POS) / 2
survstaar_noncoding$pos = genes_info$mid_pos[match(survstaar_noncoding$Gene, genes_info$Gene)]

save(survstaar_noncoding, file = "./survstaar_noncoding.rda")


## Manhattan plot
colnames(survstaar_noncoding)[match(c("upstream","downstream","UTR","promoter_CAGE","promoter_DHS","enhancer_CAGE","enhancer_DHS"), colnames(survstaar_noncoding))] =
  c("Upstream","Downstream","UTR","Promoter_CAGE","Promoter_DHS","Enhancer_CAGE","Enhancer_DHS")

png(filename = "./manhattan_noncoding.png", width = 13, height = 8, units = "in", res = 300)
SurvSTAAR_Manhattan(result_data = survstaar_noncoding,
                    name = "Gene", chr = "Chr", pos = "pos",
                    col = c("#D68800", "#12008B"), max_y = 20,
                    pval = c("Upstream","Downstream","UTR","Promoter_CAGE","Promoter_DHS","Enhancer_CAGE","Enhancer_DHS"),
                    pch = 0:6, annotateP = 3.57e-7, genoline = 3.57e-7, legned_title = "Functional Categories")

## no label
# SurvSTAAR_Manhattan(result_data = survstaar_noncoding,
#                     name = "Gene", chr = "Chr", pos = "pos",
#                     col = c("#D68800", "#12008B"), max_y = 20,
#                     pval = c("Upstream","Downstream","UTR","Promoter_CAGE","Promoter_DHS","Enhancer_CAGE","Enhancer_DHS"),
#                     pch = 0:6, genoline = 3.57e-7, legned_title = "Functional Categories")
dev.off()


## QQplot
pval_result = survstaar_noncoding[, c("Upstream","Downstream","UTR","Promoter_CAGE","Promoter_DHS","Enhancer_CAGE","Enhancer_DHS")]

png(filename = "qqplot_noncoding.png", width = 7, height = 7, units = "in", res = 300)
SurvSTAAR_QQplot(pval_result = pval_result, pch = 0:6, legned_title = FALSE,
                 legend_lable = c("Upstream","Downstream","UTR","Promoter_CAGE","Promoter_DHS","Enhancer_CAGE","Enhancer_DHS"))
dev.off()
