##########################################################
# Summarize and visualize ncRNA masks analysis results
# Yidan Cui
# Initiate date: 2025/02/28
# Current date: 2026/12/07
##########################################################

## calibrate is used to label the top hits in the Manhattan plot (annotateP)
library(calibrate)

setwd("/PATH/TO/RESULTS")

## ncRNA_info is an internal dataset of SurvSTAAR
ncRNA_info = SurvSTAAR:::ncRNA_info

ncRNA_all = NULL

file = list.files(path = paste0("./"), pattern = ".rda")
filename = paste0("./", file)
pb <- txtProgressBar(min = 1, max = length(filename), style = 3)


for (i in 1:length(filename)) {
  rap_load_as(filename[i], "ncRNA_temp")
  ncRNA_all = c(ncRNA_all, ncRNA_temp)
  setTxtProgressBar(pb, i)
}


survstaar_ncRNA = NULL
pb <- txtProgressBar(min = 1, max = length(ncRNA_all), style = 3)

for (j in 1:length(ncRNA_all)) {

  ## genes with an error have no results (they are listed in no_results below)
  if (inherits(ncRNA_all[[j]], "try-error")) next

  ## SurvSTAAR-O p-value, number of rare variants (num_variant) and cumulative MAC (cMAC)
  ## (num_variant and cMAC are NA if the ncRNA is skipped)
  result_j = ncRNA_all[[j]]
  survstaar_ncRNA_temp = data.frame(Chr = result_j$gene_info[["chr"]],
                                    ncRNA = result_j$gene_info[["gene_name"]],
                                    SurvSTAAR_O = result_j[["SurvSTAAR_O"]],
                                    num_variant = if (is.null(result_j[["num_variant"]])) NA else result_j[["num_variant"]],
                                    cMAC = if (is.null(result_j[["cMAC"]])) NA else result_j[["cMAC"]])

  survstaar_ncRNA = rbind(survstaar_ncRNA, survstaar_ncRNA_temp)

  setTxtProgressBar(pb, j)
}

table(survstaar_ncRNA$Chr)
table(ncRNA_info$Chr)

## some ncRNA names appear on more than one chromosome, so ncRNA are matched by chromosome and name
ncRNA_key = paste0(ncRNA_info$Chr, ":", ncRNA_info$ncRNA)
result_key = paste0(survstaar_ncRNA$Chr, ":", survstaar_ncRNA$ncRNA)

no_results = ncRNA_info[!(ncRNA_key %in% result_key), ]
no_results

survstaar_ncRNA = survstaar_ncRNA[na.omit(match(ncRNA_key, result_key)),]
ncRNA_info$mid_pos = (ncRNA_info$Start_POS + ncRNA_info$End_POS) / 2
survstaar_ncRNA$pos = ncRNA_info$mid_pos[match(paste0(survstaar_ncRNA$Chr, ":", survstaar_ncRNA$ncRNA), ncRNA_key)]

save(survstaar_ncRNA, file = "./survstaar_ncRNA.rda")


## Manhattan plot
## the legend shows the name of the p-value column, so the p-value column is named "ncRNA" for the plot only
survstaar_ncRNA_plot = data.frame(Chr = survstaar_ncRNA$Chr,
                                  ncRNA_name = survstaar_ncRNA$ncRNA,
                                  ncRNA = survstaar_ncRNA$SurvSTAAR_O,
                                  pos = survstaar_ncRNA$pos)

png(filename = "./manhattan_ncRNA.png", width = 13, height = 8, units = "in", res = 300)
SurvSTAAR_Manhattan(result_data = survstaar_ncRNA_plot,
                    name = "ncRNA_name", chr = "Chr", pos = "pos",
                    col = c("#D68800", "#12008B"), max_y = 20,
                    pval = c("ncRNA"), pch = 1,
                    annotateP = 2.5e-6, genoline = 2.5e-6, legned_title = "")

## no label
# SurvSTAAR_Manhattan(result_data = survstaar_ncRNA_plot,
#                     name = "ncRNA_name", chr = "Chr", pos = "pos",
#                     col = c("#D68800", "#12008B"), max_y = 20,
#                     pval = c("ncRNA"), pch = 1,
#                     genoline = 2.5e-6, legned_title = "")
dev.off()


## QQplot
pval_result = survstaar_ncRNA[, "SurvSTAAR_O", drop = FALSE]

png(filename = "qqplot_ncRNA.png", width = 7, height = 7, units = "in", res = 300)
SurvSTAAR_QQplot(pval_result = pval_result, pch = 1, legned_title = FALSE,
                 legend_lable = c("ncRNA"))
dev.off()
