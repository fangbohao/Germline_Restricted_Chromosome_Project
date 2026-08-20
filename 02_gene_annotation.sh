#!/bin/bash

# Annotate coding genes using RNA-seq, protein homology, and ab initio prediction.

THREADS=30
SAMPLE="Housefinch_293_gonad"  # use 'Housefinch_293_gonad' for example 
GENOME="Housefinch_Achrs_plus_GRC.fa"
SOFTMASKED_GENOME="Housefinch_Achrs_plus_GRC.softmasked.fa"
RNA_R1="${SAMPLE}_R1.fastq.gz"
RNA_R2="${SAMPLE}_R2.fastq.gz"

###############################################################################
# 1. RNA-seq quality control, trimming, and mapping
###############################################################################

fastqc -t ${THREADS} ${RNA_R1} ${RNA_R2}
trim_galore --paired --quality 20 --length 25 ${RNA_R1} ${RNA_R2}

hisat2-build -p ${THREADS} ${GENOME} genome_index
hisat2 --dta --no-discordant -p ${THREADS} -x genome_index \
  -1 ${SAMPLE}_R1_val_1.fq.gz -2 ${SAMPLE}_R2_val_2.fq.gz | \
  samtools sort -@ ${THREADS} -o ${SAMPLE}.bam
samtools index ${SAMPLE}.bam

stringtie ${SAMPLE}.bam -p ${THREADS} -o ${SAMPLE}.gtf

# Repeat for all tissues and individuals, then merge the transcript models.
ls *.gtf > gtf_list.txt
stringtie --merge -p ${THREADS} -o merged_transcripts.gtf gtf_list.txt

###############################################################################
# 2. Predict open reading frames with TransDecoder
###############################################################################

gtf_genome_to_cdna_fasta.pl merged_transcripts.gtf ${GENOME} > merged_transcripts.fa
gtf_to_alignment_gff3.pl merged_transcripts.gtf > merged_transcripts.alignment.gff3

TransDecoder.LongOrfs -t merged_transcripts.fa
TransDecoder.Predict -t merged_transcripts.fa

cdna_alignment_orf_to_genome_orf.pl \
  merged_transcripts.fa.transdecoder.gff3 \
  merged_transcripts.alignment.gff3 merged_transcripts.fa \
  > merged_transcripts.transdecoder.gff3

###############################################################################
# 3. Protein-guided and ab initio prediction with GALBA
###############################################################################

cat housefinch_proteins.faa chicken_proteins.faa zebrafinch_proteins.faa \
  > reference_proteins.faa

mkdir -p GALBA_run
cd GALBA_run
galba.pl --genome=../${SOFTMASKED_GENOME} \
  --prot_seq=../reference_proteins.faa --threads ${THREADS} --gff3
cd ..

###############################################################################
# 4. Merge and filter the gene models with AGAT
###############################################################################

agat_sp_merge_annotations.pl \
  --gff GALBA_run/GALBA/galba.gff3 \
  --gff merged_transcripts.transdecoder.gff3 \
  --out merged_gene_models.gff3

agat_sp_fix_overlaping_genes.pl \
  --gff merged_gene_models.gff3 --out merged_gene_models_rmdup.gff3

agat_sp_keep_longest_isoform.pl \
  --gff merged_gene_models_rmdup.gff3 --out final_gene_models.gff3

gffread final_gene_models.gff3 -g ${GENOME} \
  -x final_gene_CDS.fa -y final_gene_proteins.faa

###############################################################################
# 5. Assign homologs with BLAST
###############################################################################

makeblastdb -in reference_proteins.faa -dbtype prot -out reference_protein_db
blastx -query final_gene_CDS.fa -db reference_protein_db \
  -evalue 1e-5 -max_target_seqs 5 -num_threads ${THREADS} \
  -outfmt 6 > final_gene_homology.tsv

###############################################################################
### R CODE: GO enrichment of GRC-linked genes
###############################################################################

Rscript - <<'RSCRIPT'
library(clusterProfiler)
library(org.Gg.eg.db)

grc_genes <- scan("GRC_gene_entrez_ids.txt", what = character())
background <- scan("all_gene_entrez_ids.txt", what = character())

go <- enrichGO(gene = unique(grc_genes), universe = unique(background),
               OrgDb = org.Gg.eg.db, keyType = "ENTREZID",
               ont = "ALL", pAdjustMethod = "BH")

write.table(as.data.frame(go), "GRC_GO_enrichment.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
RSCRIPT
