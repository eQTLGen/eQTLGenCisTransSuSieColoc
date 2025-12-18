#!/usr/bin/env Rscript

library(data.table)
library(rtracklayer)
library(stringr)
library(dplyr)
library(argparse)

eqtl_table <- fread("combined_analysis.log", sep = "\t")
eqtl_table <- eqtl_table[, -6, with = FALSE]

message(str(eqtl_table$loc_start))
message(str(eqtl_table$loc_end))
message(str(eqtl_table$loc_chr))

# Annotate
eqtl_table_cis <- eqtl_table[type == "cis"]
eqtl_table_trans <- eqtl_table[type == "trans"]

eqtl_table_cis[, loc_start := as.integer(loc_start)]
eqtl_table_cis[, loc_end := as.integer(loc_end)]
eqtl_table_cis[, loc_chr := as.integer(loc_chr)]

eqtl_table_trans[, loc_start := as.integer(loc_start)]
eqtl_table_trans[, loc_end := as.integer(loc_end)]
eqtl_table_trans[, loc_chr := as.integer(loc_chr)]

setkey(eqtl_table_cis, loc_chr, loc_start, loc_end)
setkey(eqtl_table_trans, loc_chr, loc_start, loc_end)

overlaps <- foverlaps(eqtl_table_trans, eqtl_table_cis, nomatch = 0L)

overlaps <- overlaps[, c(2, 1, 4:7, 9:11), with = FALSE]

colnames(overlaps) <- c("cis_gene", "loc_chr", "cis_loc_start", "cis_loc_end", "cis_file",
                        "trans_gene", "trans_loc_start", "trans_loc_end", "trans_file")

fwrite(overlaps, "CisTransOverlaps.txt", sep = "\t")
