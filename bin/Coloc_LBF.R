#!/usr/bin/env Rscript

library(coloc)
library(arrow)
library(data.table)
library(stringr)
library(dplyr)
library(argparse)
library(duckdbfs)

setDTthreads(1)
parser <- ArgumentParser(description = "Run coloc analysis.")

# parser$add_argument("--gene_id",
#   type = "character",
#   help = "ENSEMBL Gene ID for which to run the analysis."
# )

parser$add_argument("--overlap_file",
  metavar = "file",
  type = "character",
  help = "File containing cis-trans region overlaps."
)

parser$add_argument("--gene_names",
  metavar = "file",
  type = "character",
  help = "File containing ENSG and HGNC SYMBOL mappings."
)

parser$add_argument("--coloc_threshold",
  type = "numeric",
  help = "What PP4 threshold to use to declare colocalisation."
)

parser$add_argument("--full_results",
  type = "logical",
  help = "Whether to output all coloc results, including those which show no colocalisation."
)



parser$add_argument("--reference",
  metavar = "file", type = "character",
  help = "eQTLGen SNP reference file in parquet format."
)

parser$add_argument("--ld_folder",
  metavar = "file",
  help = "Folder containing permuted LD files."
)

args <- parser$parse_args()


# Extract locus as data table
get_ld_matrix_wide <- function(permuted_dataset, variants) {
  start.time <- Sys.time()

  rho_mat <- permuted_dataset %>%
    filter(variant_index %in% variants) %>%
    collect() %>%
    as.data.table() %>%
    as.matrix(rownames = 1)

  start.time <- Sys.time()

  rho_mat <- rho_mat - rowMeans(rho_mat)
  # Standardize each variable
  rho_mat <- rho_mat / sqrt(rowSums(rho_mat^2))
  # Calculate correlations
  ld_matrix <- tcrossprod(rho_mat)

  end.time <- Sys.time()
  time.taken <- end.time - start.time

  print(time.taken)
  return(ld_matrix)
}

args$full_results[args$full_results == "true"] <- TRUE
args$full_results[args$full_results == "false"] <- FALSE

overlaps <- fread(args$overlap_file)

cis_genes <- list.files()[str_detect(list.files(), "cis")]
cis_genes <- str_remove(cis_genes, "__.*")

cis_gene_iterator <- 0

for (cis_gene_indik in cis_genes){

cis_gene_iterator <- cis_gene_iterator + 1

inp_coloc <- overlaps[cis_gene == cis_gene_indik]
cis_file <- unique(inp_coloc$cis_file)

cis <- fread(cis_file)

cis <- cis[order(variant_index)]

cis_mat <- as.matrix(cis[, str_detect(colnames(cis), "lbf_cs_"), with = FALSE])

cis_signals <- as.integer(str_remove(colnames(cis_mat)[colSums(cis_mat) != 0 & !is.na(colSums(cis_mat))], "lbf_cs_"))

genes <- unique(inp_coloc$trans_gene)

# SNP reference
ref <- duckdbfs::open_dataset(args$reference) %>%
  filter(variant_index %in% cis$variant_index) %>%
  select(variant_index, variant) %>%
  collect() %>%
  as.data.table()

ref <- ref[order(variant_index), ]

rownames(cis_mat) <- ref$variant

length_genes <- length(genes)
# Read in LD
ld_dataset <- duckdbfs::open_dataset(args$ld_folder) %>% filter(chr == as.integer(unique(cis$chromosome)))
message("LD loaded!")
ld_mat <- get_ld_matrix_wide(
  permuted_dataset = ld_dataset,
  variants = as.integer(ref$variant_index)
)
message("LD read!")
ld_mat <- ld_mat[order(rownames(ld_mat)), order(colnames(ld_mat))]
colnames(ld_mat) <- ref$variant
rownames(ld_mat) <- ref$variant

if(!all(colnames(ld_mat) == rownames(cis_mat))){message("Variants not aligned!"); exit()}

res <- data.table(
  cis = NA,
  trans = NA,
  nsnps = NA,
  hit1 = NA,
  hit2 = NA,
  PP.H0.abf = NA,
  PP.H1.abf = NA,
  PP.H2.abf = NA,
  PP.H3.abf = NA,
  PP.H4.abf = NA,
  idx1 = NA,
  idx2 = NA,
  coloc_cs_size = NA,
  cs_variants = NA,
  cs_PP = NA,
  R = NA
)

iterator <- 0
# colocalisation
for (gene in genes) {
  iterator <- iterator + 1
  trans_files <- unique(inp_coloc[trans_gene == gene]$trans_file)

  for (trans_file in trans_files) {

    trans <- fread(trans_file)

    trans <- trans[order(variant_index)]
    trans <- trans[variant_index %in% cis$variant_index]

    ref2 <- ref[variant_index %in% trans$variant_index, ]

    trans_mat <- as.matrix(trans[, str_detect(colnames(trans), "lbf_cs_"), with = FALSE])
    rownames(trans_mat) <- ref2$variant
    rm(ref2)

    trans_signals <- as.integer(str_remove(colnames(trans_mat)[colSums(trans_mat) != 0 & !is.na(colSums(trans_mat))], "lbf_cs_"))

    for (i in cis_signals) {
      for (j in trans_signals) {
        res_coloc <- coloc.bf_bf(
          cis_mat[, i],
          trans_mat[, j],
          p1 = 1e-04,
          p2 = 1e-04,
          overlap.min = 0.5,
          trim_by_posterior = TRUE
        )

        res_temp <- data.table(cis = unique(cis$phenotype), trans = unique(trans$phenotype), res_coloc$summary)
        res_temp$idx1 <- i
        res_temp$idx2 <- j

        if (gene == genes[1] & i == 1 & j == 1) {
          if (!is.null(res_temp$PP.H4.abf) &&
            !is.na(res_temp$PP.H4.abf) &&
            length(res_temp$PP.H4.abf) > 0 &&
            res_temp$PP.H4.abf > args$coloc_threshold) {
            o <- order(res_coloc$results$SNP.PP.H4, decreasing = TRUE)
            cs <- cumsum(res_coloc$results$SNP.PP.H4[o])
            w <- which(cs > 0.95)[1]
            res_temp$coloc_cs_size <- length(res_coloc$results[o, ][1:w, ]$snp)
            res_temp$cs_variants <- paste(res_coloc$results[o, ][1:w, ]$snp, collapse = "; ")

            res_temp$cs_PP <- paste(res_coloc$results[o, ][1:w, ]$`SNP.PP.H4.abf`, collapse = "; ")

            res_temp$R <- ld_mat[rownames(ld_mat) == res_temp$hit1, colnames(ld_mat) == res_temp$hit2]

          } else {
            res_temp$coloc_cs_size <- NA
            res_temp$cs_variants <- NA
            res_temp$cs_PP <- NA
            res_temp$R <- NA
          }
        } else {
          if (!is.null(res_temp$PP.H4.abf) &&
            !is.na(res_temp$PP.H4.abf) &&
            length(res_temp$PP.H4.abf) > 0 &&
            res_temp$PP.H4.abf > args$coloc_threshold) {
            o <- order(res_coloc$results$SNP.PP.H4, decreasing = TRUE)
            cs <- cumsum(res_coloc$results$SNP.PP.H4[o])
            w <- which(cs > 0.95)[1]
            res_temp$coloc_cs_size <- length(res_coloc$results[o, ][1:w, ]$snp)
            res_temp$cs_variants <- paste(res_coloc$results[o, ][1:w, ]$snp, collapse = ";")
            res_temp$cs_PP <- paste(res_coloc$results[o, ][1:w, ]$`SNP.PP.H4.abf`, collapse = ";")
            res_temp$R <- ld_mat[rownames(ld_mat) == res_temp$hit1, colnames(ld_mat) == res_temp$hit2]
          } else {
            res_temp$coloc_cs_size <- NA
            res_temp$cs_variants <- NA
            res_temp$cs_PP <- NA
            res_temp$R <- NA
          }

          if (ncol(res_temp) == 16) {
            res <- rbind(res, res_temp)
          }
        }
      }
    }
  }
  gc()
  message(paste0("Analysed: ", cis_gene_iterator, "/5 cis gene, ", iterator, "/", length_genes, " trans genes."))
}

res <- res[, c(1:5, 11:12, 6:10, 13:16), with = FALSE]
colnames(res) <- c(
  "cis_gene", "trans_gene", "nsnps", "hit1", "hit2",
  "signal1", "signal2", "PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4", "coloc_cs95_size", "cs95_variants", "cs95_PIP", "R2"
)

if (isFALSE(args$full_results)) {
  res <- res[PP_H4 > args$coloc_threshold]
}

# Add gene symbols and variant names
gene_names <- fread(args$gene_names)

res <- merge(res, gene_names, by.x = "cis_gene", by.y = "gene_id")
res <- merge(res, gene_names, by.x = "trans_gene", by.y = "gene_id")

res <- res[, c(2, 1, 17, 18, 3:16), with = FALSE]
colnames(res)[c(3, 4)] <- c("cis_hgnc", "trans_hgnc")

fwrite(res, paste0(cis_gene_indik, "_coloc_results.txt"), sep = "\t")
}

# Extract locus as data table
get_ld_matrix_wide <- function(permuted_dataset, variants) {
  start.time <- Sys.time()

  rho_mat <- permuted_dataset %>%
    filter(variant_index %in% variants) %>%
    collect() %>%
    as.data.table() %>%
    as.matrix(rownames = 1)

  start.time <- Sys.time()

  rho_mat <- rho_mat - rowMeans(rho_mat)
  # Standardize each variable
  rho_mat <- rho_mat / sqrt(rowSums(rho_mat^2))
  # Calculate correlations
  ld_matrix <- tcrossprod(rho_mat)

  end.time <- Sys.time()
  time.taken <- end.time - start.time

  print(time.taken)
  return(ld_matrix)
}

args$full_results[args$full_results == "true"] <- TRUE
args$full_results[args$full_results == "false"] <- FALSE

overlaps <- fread(args$overlap_file)

cis_genes <- list.files()[str_detect(list.files(), "cis")]
cis_genes <- str_remove(cis_genes, "__.*")

cis_gene_iterator <- 0

for (cis_gene_indik in cis_genes) {
  cis_gene_iterator <- cis_gene_iterator + 1

  inp_coloc <- overlaps[cis_gene == cis_gene_indik]
  cis_file <- unique(inp_coloc$cis_file)

  cis <- fread(cis_file)

  cis <- cis[order(variant_index)]

  cis_mat <- as.matrix(cis[, str_detect(colnames(cis), "lbf_cs_"), with = FALSE])

  cis_signals <- as.integer(str_remove(colnames(cis_mat)[colSums(cis_mat) != 0 & !is.na(colSums(cis_mat))], "lbf_cs_"))

  genes <- unique(inp_coloc$trans_gene)

  # SNP reference
  ref <- duckdbfs::open_dataset(args$reference) %>%
    filter(variant_index %in% cis$variant_index) %>%
    select(variant_index, variant) %>%
    collect() %>%
    as.data.table()

  ref <- ref[order(variant_index), ]

  rownames(cis_mat) <- ref$variant

  length_genes <- length(genes)
  # Read in LD
  ld_dataset <- duckdbfs::open_dataset(args$ld_folder) %>% filter(chr == as.integer(unique(cis$chromosome)))
  message("LD loaded!")
  ld_mat <- get_ld_matrix_wide(
    permuted_dataset = ld_dataset,
    variants = as.integer(ref$variant_index)
  )
  message("LD read!")
  ld_mat <- ld_mat[order(rownames(ld_mat)), order(colnames(ld_mat))]
  colnames(ld_mat) <- ref$variant
  rownames(ld_mat) <- ref$variant

  if (!all(colnames(ld_mat) == rownames(cis_mat))) {
    message("Variants not aligned!")
    exit()
  }

  res <- data.table(
    cis = NA,
    trans = NA,
    nsnps = NA,
    hit1 = NA,
    hit2 = NA,
    PP.H0.abf = NA,
    PP.H1.abf = NA,
    PP.H2.abf = NA,
    PP.H3.abf = NA,
    PP.H4.abf = NA,
    idx1 = NA,
    idx2 = NA,
    coloc_cs_size = NA,
    cs_variants = NA,
    cs_PP = NA,
    R = NA
  )

  iterator <- 0
  # colocalisation
  for (gene in genes) {
    iterator <- iterator + 1
    trans_files <- unique(inp_coloc[trans_gene == gene]$trans_file)

    for (trans_file in trans_files) {
      trans <- fread(trans_file)

      trans <- trans[order(variant_index)]
      trans <- trans[variant_index %in% cis$variant_index]

      ref2 <- ref[variant_index %in% trans$variant_index, ]

      trans_mat <- as.matrix(trans[, str_detect(colnames(trans), "lbf_cs_"), with = FALSE])
      rownames(trans_mat) <- ref2$variant
      rm(ref2)

      trans_signals <- as.integer(str_remove(colnames(trans_mat)[colSums(trans_mat) != 0 & !is.na(colSums(trans_mat))], "lbf_cs_"))

      for (i in cis_signals) {
        for (j in trans_signals) {
          print(paste(i, j))
          res_coloc <- coloc.bf_bf(
            cis_mat[, i],
            trans_mat[, j],
            p1 = 1e-04,
            p2 = 1e-04,
            overlap.min = 0.5,
            trim_by_posterior = TRUE
          )

          res_temp <- data.table(cis = unique(cis$phenotype), trans = unique(trans$phenotype), res_coloc$summary)
          res_temp$idx1 <- i
          res_temp$idx2 <- j

          if (gene == genes[1] & i == 1 & j == 1) {
            if (!is.null(res_temp$PP.H4.abf) &&
              !is.na(res_temp$PP.H4.abf) &&
              length(res_temp$PP.H4.abf) > 0 &&
              res_temp$PP.H4.abf > args$coloc_threshold) {
              o <- order(res_coloc$results$SNP.PP.H4, decreasing = TRUE)
              cs <- cumsum(res_coloc$results$SNP.PP.H4[o])
              w <- which(cs > 0.95)[1]
              res_temp$coloc_cs_size <- length(res_coloc$results[o, ][1:w, ]$snp)
              res_temp$cs_variants <- paste(res_coloc$results[o, ][1:w, ]$snp, collapse = "; ")

              res_temp$cs_PP <- paste(res_coloc$results[o, ][1:w, ]$`SNP.PP.H4.abf`, collapse = "; ")

              res_temp$R <- ld_mat[rownames(ld_mat) == res_temp$hit1, colnames(ld_mat) == res_temp$hit2]
            } else {
              res_temp$coloc_cs_size <- NA
              res_temp$cs_variants <- NA
              res_temp$cs_PP <- NA
              res_temp$R <- NA
            }
          } else {
            if (!is.null(res_temp$PP.H4.abf) &&
              !is.na(res_temp$PP.H4.abf) &&
              length(res_temp$PP.H4.abf) > 0 &&
              res_temp$PP.H4.abf > args$coloc_threshold) {
              o <- order(res_coloc$results$SNP.PP.H4, decreasing = TRUE)
              cs <- cumsum(res_coloc$results$SNP.PP.H4[o])
              w <- which(cs > 0.95)[1]
              res_temp$coloc_cs_size <- length(res_coloc$results[o, ][1:w, ]$snp)
              res_temp$cs_variants <- paste(res_coloc$results[o, ][1:w, ]$snp, collapse = ";")
              res_temp$cs_PP <- paste(res_coloc$results[o, ][1:w, ]$`SNP.PP.H4.abf`, collapse = ";")
              res_temp$R <- ld_mat[rownames(ld_mat) == res_temp$hit1, colnames(ld_mat) == res_temp$hit2]
            } else {
              res_temp$coloc_cs_size <- NA
              res_temp$cs_variants <- NA
              res_temp$cs_PP <- NA
              res_temp$R <- NA
            }
          }
          if (ncol(res_temp) == 16) {
            res <- rbind(res, res_temp)
          }
        }
      }
    }
    gc()
    message(paste0("Analysed: ", cis_gene_iterator, "/5 cis gene, ", iterator, "/", length_genes, " trans genes."))
  }

  res <- res[, c(1:5, 11:12, 6:10, 13:16), with = FALSE]
  colnames(res) <- c(
    "cis_gene", "trans_gene", "nsnps", "hit1", "hit2",
    "signal1", "signal2", "PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4", "coloc_cs95_size", "cs95_variants", "cs95_PIP", "R2"
  )

  if (isFALSE(args$full_results)) {
    res <- res[PP_H4 > args$coloc_threshold]
  }

  # Add gene symbols and variant names
  gene_names <- fread(args$gene_names)

  res <- merge(res, gene_names, by.x = "cis_gene", by.y = "gene_id")
  res <- merge(res, gene_names, by.x = "trans_gene", by.y = "gene_id")

  res <- res[, c(2, 1, 17, 18, 3:16), with = FALSE]
  colnames(res)[c(3, 4)] <- c("cis_hgnc", "trans_hgnc")

  fwrite(res, paste0(cis_gene_indik, "_coloc_results.txt"), sep = "\t")
}
