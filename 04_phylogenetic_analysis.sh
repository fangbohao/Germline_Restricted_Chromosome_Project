#!/bin/bash

# Reconstruct the evolutionary history of shared GRC-linked genes.
# Repeat the commands for each of the 12 genes found on GRCs of at least three species.

THREADS=30
GENE="CPEB1" # for example, CPEB1 gene
CDS_FASTA="${GENE}_CDS.fa"
ALT_TREES="${GENE}_alternative_topologies.nwk"

# Each FASTA contains curated GRC and A-chr copies plus orthologs from the
# main passerine lineages and chicken.

###############################################################################
# 1. Multiple sequence alignment
###############################################################################

mafft --localpair --maxiterate 1000 --adjustdirectionaccurately \
  ${CDS_FASTA} > ${GENE}_aligned.fa

###############################################################################
# 2. Remove poorly aligned sites
###############################################################################

clipkit ${GENE}_aligned.fa -o ${GENE}_aligned_clipkit.fa

###############################################################################
# 3. Maximum-likelihood phylogeny
###############################################################################

iqtree2 -s ${GENE}_aligned_clipkit.fa -m MFP \
  -B 1000 -T ${THREADS} --prefix ${GENE}

###############################################################################
# 4. Approximately unbiased topology test
###############################################################################

cat ${GENE}.treefile ${ALT_TREES} > ${GENE}_candidate_trees.nwk

iqtree2 -s ${GENE}_aligned_clipkit.fa -m MFP \
  -z ${GENE}_candidate_trees.nwk -zb 1000 -au \
  -T ${THREADS} --prefix ${GENE}_AU_test
