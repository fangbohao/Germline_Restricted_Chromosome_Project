#!/bin/bash

# Assemble GRCs by isolating germline-specific HiFi reads.

THREADS=30
PREFIX="Housefinch"
REF_COMBINED="testis_primary.fa"       # Germline assembly containing A-chrs and GRC sequence
A_CHR_ASSEMBLY="somatic_primary.fa"
SOMA_READS="heart_hifi_reads.fasta.gz"  # For House Finch, include the additional male somatic HiFi reads
GERM_READS="testis_hifi_reads.fasta.gz"

# initial assembly of the germline HiFi reads
hifiasm -o ${PREFIX}_testis -t ${THREADS} ${GERM_READS}
awk '/^S/{print ">"$2; print $3}' ${PREFIX}_testis.bp.p_ctg.gfa > ${REF_COMBINED}

###############################################################################
# 1. Map somatic reads to the germline assembly
###############################################################################

minimap2 -ax map-hifi -t ${THREADS} ${REF_COMBINED} ${SOMA_READS} | \
  samtools sort -@ ${THREADS} -o ${PREFIX}_soma_to_germline.bam
samtools index ${PREFIX}_soma_to_germline.bam

###############################################################################
# 2. Identify 100 bp windows with zero somatic coverage
###############################################################################

samtools faidx ${REF_COMBINED}
bedtools makewindows -g ${REF_COMBINED}.fai -w 100 > windows_100bp.bed

samtools depth -aa ${PREFIX}_soma_to_germline.bam > ${PREFIX}_soma_depth.txt
awk 'BEGIN{OFS="\t"}{print $1,$2-1,$2,$3}' ${PREFIX}_soma_depth.txt \
  > ${PREFIX}_soma_depth.bed

bedtools map -a windows_100bp.bed -b ${PREFIX}_soma_depth.bed \
  -c 4 -o mean -null 0 > ${PREFIX}_soma_depth_win100.txt

awk 'BEGIN{OFS="\t"}$4==0{print $1,$2,$3}' ${PREFIX}_soma_depth_win100.txt | \
  bedtools sort -i - | bedtools merge -i - > GRC_specific_regions.bed

###############################################################################
# 3. Extract germline reads mapping to GRC-specific regions
###############################################################################

minimap2 -ax map-hifi -t ${THREADS} ${REF_COMBINED} ${GERM_READS} | \
  samtools sort -@ ${THREADS} -o ${PREFIX}_germ_to_germline.bam
samtools index ${PREFIX}_germ_to_germline.bam

bedtools intersect -abam ${PREFIX}_germ_to_germline.bam \
  -b GRC_specific_regions.bed -bed | cut -f4 | sort -u \
  > GRC_read_names_zero_coverage.txt

###############################################################################
# 4. House Finch only: add reads supported by germline-specific SNPs
###############################################################################

# Repeat these WGS mapping and SNP-calling commands for three matched
# somatic and germline individuals. The BAM order is somatic, then germline.

minimap2 -ax sr -t ${THREADS} ${A_CHR_ASSEMBLY} soma_R1.fastq.gz soma_R2.fastq.gz | \
  samtools sort -o individual_1_soma.bam
minimap2 -ax sr -t ${THREADS} ${A_CHR_ASSEMBLY} germ_R1.fastq.gz germ_R2.fastq.gz | \
  samtools sort -o individual_1_germ.bam
samtools index individual_1_soma.bam
samtools index individual_1_germ.bam

bcftools mpileup -Ou -f ${A_CHR_ASSEMBLY} individual_1_soma.bam individual_1_germ.bam | \
  bcftools call -mv -Oz -o individual_1.vcf.gz

bcftools query -f '%CHROM\t%POS[\t%GT]\n' individual_1.vcf.gz | \
  awk 'BEGIN{OFS="\t"}$3=="0/0" && ($4=="0/1" || $4=="1/0" || $4=="1/1"){print $1,$2-1,$2}' \
  > individual_1_germline_SNPs.bed

# Retain SNP intervals found in all three individuals.
bedtools multiinter -i individual_1_germline_SNPs.bed \
  individual_2_germline_SNPs.bed individual_3_germline_SNPs.bed | \
  awk 'BEGIN{OFS="\t"}$4==3{print $1,$2,$3}' > shared_germline_SNPs.bed

minimap2 -ax map-hifi -t ${THREADS} ${A_CHR_ASSEMBLY} ${GERM_READS} | \
  samtools sort -o ${PREFIX}_germ_to_Achrs.bam
bedtools intersect -abam ${PREFIX}_germ_to_Achrs.bam \
  -b shared_germline_SNPs.bed -bed | cut -f4 | sort -u \
  > GRC_read_names_SNP_supported.txt

cat GRC_read_names_zero_coverage.txt GRC_read_names_SNP_supported.txt | \
  sort -u > GRC_read_names_final.txt

# cp GRC_read_names_zero_coverage.txt GRC_read_names_final.txt

###############################################################################
# 5. Extract and assemble the final GRC reads
###############################################################################

bioawk -c fastx 'BEGIN{while((getline < "GRC_read_names_final.txt")>0) keep[$0]=1} {if(keep[$name]) print ">"$name"\n"$seq}' ${GERM_READS} | \
  bgzip --threads ${THREADS} -c > ${PREFIX}_GRC_reads.fa.gz

hifiasm -o ${PREFIX}_GRC -t ${THREADS} ${PREFIX}_GRC_reads.fa.gz
awk '/^S/{print ">GRC_"$2; print $3}' ${PREFIX}_GRC.bp.p_ctg.gfa \
  > ${PREFIX}_GRC_primary.fa

###############################################################################
# 6. Validate the GRC assembly with somatic and germline read coverage
###############################################################################

cat ${A_CHR_ASSEMBLY} ${PREFIX}_GRC_primary.fa > ${PREFIX}_Achrs_plus_GRC.fa

minimap2 -ax map-hifi -t ${THREADS} ${PREFIX}_Achrs_plus_GRC.fa ${SOMA_READS} | \
  samtools sort -o ${PREFIX}_validation_soma.bam
minimap2 -ax map-hifi -t ${THREADS} ${PREFIX}_Achrs_plus_GRC.fa ${GERM_READS} | \
  samtools sort -o ${PREFIX}_validation_germ.bam

samtools coverage ${PREFIX}_validation_soma.bam > ${PREFIX}_soma_coverage.txt
samtools coverage ${PREFIX}_validation_germ.bam > ${PREFIX}_germ_coverage.txt
