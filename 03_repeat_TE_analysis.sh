#!/bin/bash

# Annotate repeats and transposable elements on A-chrs and GRCs.
# Run the same commands for House Finch (HF), Common Rosefinch (RF), and Blue Tit (BT).

THREADS=30
SAMPLE="Housefinch_GRC"
ASSEMBLY="Housefinch_GRC.fa"
BASE=$(basename ${ASSEMBLY})
DFAM_SIF="dfam-tetools.sif"

###############################################################################
# 1. De novo repeat discovery with RepeatModeler
###############################################################################

singularity exec --cleanenv ${DFAM_SIF} \
  BuildDatabase -name ${SAMPLE} ${ASSEMBLY} -engine ncbi

singularity exec --cleanenv ${DFAM_SIF} \
  RepeatModeler -LTRStruct -pa ${THREADS} -engine ncbi \
  -database ${SAMPLE} 2>&1 | tee ${SAMPLE}.RepeatModeler.log

###############################################################################
# 2. Intact LTR discovery with LTR_retriever
###############################################################################

gt suffixerator -db ${ASSEMBLY} -indexname ${SAMPLE} \
  -tis -suf -lcp -des -ssp -sds -dna

perl LTR_HARVEST_parallel -seq ${ASSEMBLY} -threads ${THREADS} \
  -index ${SAMPLE} -gff3 ${SAMPLE}.ltr.gff -seqids -out ${SAMPLE}.ltr.gff.fa

perl LTR_FINDER_parallel -seq ${ASSEMBLY} -threads ${THREADS} \
  -harvest_out -size 1000000 -time 300

cat ${BASE}.harvest.combine.scn ${BASE}.finder.combine.scn > ${SAMPLE}.rawLTR.scn
LTR_retriever -genome ${ASSEMBLY} -inharvest ${SAMPLE}.rawLTR.scn \
  -threads ${THREADS}

###############################################################################
# 3. Satellite repeat discovery with SRF
###############################################################################

mkdir -p kmc_tmp
kmc -fm -k151 -t${THREADS} -ci20 -cs100000 \
  ${ASSEMBLY} ${SAMPLE}.kmc kmc_tmp
kmc_dump ${SAMPLE}.kmc ${SAMPLE}.kmers.txt
srf -p ${SAMPLE} ${SAMPLE}.kmers.txt > ${SAMPLE}.srf.fa

trf-mod ${SAMPLE}.srf.fa > ${SAMPLE}.srf_trf.bed
awk '{name=$1; sub("#", "#satellite-", name); print ">"name"\n"$NF}' \
  ${SAMPLE}.srf_trf.bed > ${SAMPLE}.srf_repeatmasker_library.fa

###############################################################################
# 4. Combine all libraries and remove redundancy
###############################################################################

# Collect RepeatModeler, LTR_retriever, and SRF libraries from all six
# A-chr and GRC assemblies, then add avian Repbase and published TE libraries.

cat RepeatModeler_libraries/*.fa LTR_libraries/*.LTRlib.fa \
  SRF_libraries/*.fa avian_Repbase.fa published_passerine_TE_library.fa \
  > curated_repeats_all_sources.fa

cd-hit-est -i curated_repeats_all_sources.fa \
  -o curated_repeats_80rule.fasta \
  -c 0.8 -aS 0.8 -d 80 -g 1 -b 500 -T ${THREADS} -M 0

CURATED_LIBRARY="curated_repeats_80rule.fasta"

###############################################################################
# 5. Final RepeatMasker annotation
###############################################################################

singularity exec --cleanenv ${DFAM_SIF} \
  RepeatMasker -pa ${THREADS} -a -e ncbi -xsmall \
  -lib ${CURATED_LIBRARY} -dir ${SAMPLE}_RepeatMasker ${ASSEMBLY}

RM_OUT="${SAMPLE}_RepeatMasker/${BASE}.out"

###############################################################################
# 6. Solo and intact LTR analysis
###############################################################################

perl find_LTR.pl -lib ${CURATED_LIBRARY} > library.LTR.info
awk '{print $1"\t"$(NF-2)"\t"$(NF-1)"\t"$NF}' \
  library.LTR.info > library.LTR.info.clean

perl solo_finder.pl -i ${RM_OUT} -info library.LTR.info.clean \
  > ${SAMPLE}_solo_LTR.txt
perl intact_finder_coarse.pl library.LTR.info.clean ${RM_OUT} \
  > ${SAMPLE}_intact_LTR.txt
perl solo_intact_ratio.pl ${SAMPLE}_solo_LTR.txt ${SAMPLE}_intact_LTR.txt \
  > ${SAMPLE}_solo_intact_ratio.txt

###############################################################################
# 7. Repeat landscape
###############################################################################

# Passerine substitution rate: 3.3e-3 substitutions per site per million years.
perl parseRM.pl -i ${RM_OUT} -l 80,1 -v -m 0.0033
