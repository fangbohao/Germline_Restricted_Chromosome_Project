#!/bin/bash

# Quantify gene and ERV expression in House Finch brain, heart, and testis.

THREADS=30
SAMPLE="Hofi_293_G"
REFERENCE="Housefinch_Achrs_plus_GRC.fa"
RNA_R1="${SAMPLE}_R1_val_1.fq.gz"
RNA_R2="${SAMPLE}_R2_val_2.fq.gz"
GFF_ALL="genes_repeats_LTRs.gff"

###############################################################################
# 1. Map RNA-seq reads
###############################################################################

# Brain and heart reads were mapped to A-chrs. Testis reads were mapped to
# the A-chr plus GRC assembly. Repeat the command for all nine samples.

hisat2-build -p ${THREADS} ${REFERENCE} genome_index
hisat2 --dta --no-discordant -p ${THREADS} -x genome_index \
  -1 ${RNA_R1} -2 ${RNA_R2} | \
  samtools sort -@ ${THREADS} -o ${SAMPLE}.bam
samtools index ${SAMPLE}.bam

###############################################################################
# 2. Count genes, other repeats, and intact LTRs
###############################################################################

featureCounts -p -B -C -T ${THREADS} \
  -t mRNA,repeats_other,LTR_intact -g gene_id \
  -a ${GFF_ALL} -o featureCounts_9samples.txt BAM/Hofi_*.bam

###############################################################################
# 3. Measure sequence divergence between GRC and A-chromosome ERVs
###############################################################################

bedtools getfasta -fi ${REFERENCE} -bed GRC_ERVs.bed > GRC_ERVs.fa
bedtools getfasta -fi ${REFERENCE} -bed Achrs_ERVs.bed > Achrs_ERVs.fa
makeblastdb -in Achrs_ERVs.fa -dbtype nucl -out Achrs_ERV_db

blastn -query GRC_ERVs.fa -db Achrs_ERV_db -max_target_seqs 1 \
  -num_threads ${THREADS} -outfmt 6 -out GRC_vs_Achrs_ERVs.tsv

###############################################################################
### R CODE: TPM, DESeq2, and germ-cell fraction normalization
###############################################################################

Rscript - <<'RSCRIPT'
library(data.table)
library(DESeq2)

calculateTPM <- function(count, length) {
  rpk <- count / (length / 1000)
  1e6 * rpk / sum(rpk)
}

# Sample table columns: file, ID, tissue
sample_info <- fread("Tag_RNA_tissue_IDs.txt")
counts <- fread("featureCounts_9samples.txt", skip = "Geneid")

sample_columns <- names(counts)[7:ncol(counts)]
setnames(counts, sample_columns, basename(sample_columns))

tab <- melt(counts,
            id.vars = c("Geneid", "Chr", "Start", "End", "Strand", "Length"),
            variable.name = "file", value.name = "count")
tab <- merge(tab, sample_info, by = "file")

tab[, target := tstrsplit(Geneid, "--", fixed = TRUE)[[1]]]
tab[, family := tstrsplit(Geneid, "--", fixed = TRUE)[[2]]]
tab[, compartment := ifelse(grepl("GRC", Chr), "GRC", "Achrs")]

# Retain features with >10 reads.
keep <- tab[, .(total = sum(count)), by = Geneid][total > 10, Geneid]
tab <- tab[Geneid %in% keep]
tab[, TPM := calculateTPM(count, Length), by = file]

fwrite(tab, "expression_counts_TPM.tsv", sep = "\t")

###############################################################################
# 1. DESeq2 comparison among gonad, brain, and heart
###############################################################################

target_name <- "LTR_intact"  ## Change to "gene" for the coding-gene control.
x <- tab[target == target_name & compartment == "Achrs"]

count_data <- dcast(x, Geneid ~ file, value.var = "count",
                    fun.aggregate = sum, fill = 0)
count_matrix <- as.matrix(count_data[, -1])
rownames(count_matrix) <- count_data$Geneid
storage.mode(count_matrix) <- "integer"

col_data <- unique(x[, .(file, ID, tissue)])
col_data <- col_data[match(colnames(count_matrix), file)]
col_data <- data.frame(col_data)
rownames(col_data) <- col_data$file
col_data$file <- NULL
col_data$ID <- factor(col_data$ID)
col_data$tissue <- factor(col_data$tissue, levels = c("brain", "heart", "gonad"))

dds <- DESeqDataSetFromMatrix(count_matrix, col_data, design = ~ ID + tissue)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

fwrite(as.data.table(as.data.frame(results(
         dds, contrast = c("tissue", "gonad", "brain"), alpha = 0.05)),
       keep.rownames = "Geneid"),
       "DESeq2_gonad_vs_brain.tsv", sep = "\t")
fwrite(as.data.table(as.data.frame(results(
         dds, contrast = c("tissue", "gonad", "heart"), alpha = 0.05)),
       keep.rownames = "Geneid"),
       "DESeq2_gonad_vs_heart.tsv", sep = "\t")

# TPM based on DESeq2-normalized counts.
norm <- as.data.table(counts(dds, normalized = TRUE), keep.rownames = "Geneid")
norm <- melt(norm, id.vars = "Geneid",
             variable.name = "file", value.name = "normalized_count")
norm[, file := as.character(file)]
norm <- merge(norm, unique(x[, .(Geneid, Length)]), by = "Geneid")
norm <- merge(norm, sample_info, by = "file")
norm[, TPM_normalized := calculateTPM(normalized_count, Length), by = file]

fwrite(norm[, .(mean_TPM = mean(TPM_normalized),
                median_TPM = median(TPM_normalized),
                se_TPM = sd(TPM_normalized) / sqrt(.N)), by = tissue],
       "normalized_TPM_by_tissue.tsv", sep = "\t")

###############################################################################
# 2. GRC versus A-chr expression within testis
###############################################################################

# Repeat this block with prop set to 1, 10, 20, and 30.
# GRC counts are multiplied by 100/prop before library-size normalization.

prop <- 10  ## here for example 10; repeat 1, 20 and 30
gonad <- copy(tab[target == target_name & tissue == "gonad"])
gonad[, adjusted_count := count]
gonad[compartment == "GRC", adjusted_count := round(count * 100 / prop)]

gonad_data <- dcast(gonad, Geneid ~ file, value.var = "adjusted_count",
                     fun.aggregate = sum, fill = 0)
gonad_matrix <- as.matrix(gonad_data[, -1])
rownames(gonad_matrix) <- gonad_data$Geneid
storage.mode(gonad_matrix) <- "integer"

gonad_dds <- DESeqDataSetFromMatrix(
  gonad_matrix, data.frame(row.names = colnames(gonad_matrix)), design = ~ 1
)
gonad_dds <- gonad_dds[rowSums(counts(gonad_dds)) > 3, ]
gonad_dds <- estimateSizeFactors(gonad_dds, type = "poscounts")

gonad_norm <- as.data.table(
  counts(gonad_dds, normalized = TRUE), keep.rownames = "Geneid"
)
gonad_norm <- melt(gonad_norm, id.vars = "Geneid",
                    variable.name = "file", value.name = "normalized_count")
gonad_norm <- merge(gonad_norm,
                    unique(gonad[, .(Geneid, Length, compartment)]), by = "Geneid")
gonad_norm[, TPM_normalized := calculateTPM(normalized_count, Length), by = file]

summary_gonad <- gonad_norm[, .(
  mean_TPM = mean(TPM_normalized),
  median_TPM = median(TPM_normalized),
  se_TPM = sd(TPM_normalized) / sqrt(.N)
), by = compartment]

summary_gonad[, germ_cell_percent := prop]

fwrite(summary_gonad,
       paste0("GRC_Achrs_expression_", prop, "percent_germ_cells.tsv"),
       sep = "\t")
RSCRIPT
