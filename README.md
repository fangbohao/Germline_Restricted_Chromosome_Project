# Germline Restricted Chromosome Project

This repository contains the main code used for the study:

**Avian germline-restricted chromosomes are reservoirs for active and expressed long-terminal-repeat retroviruses**

File paths and sample names are examples and should be replaced with the corresponding data. Commands repeated across samples or species are shown once using variables such as `${SAMPLE}`.

## Files

1. `01_GRC_assembly.sh`
   - Assemble germline and somatic genomes from PacBio HiFi reads.
   - Identify regions with zero somatic coverage.
   - Extract germline-specific reads and assemble GRC contigs.
   - Add the House Finch SNP-based refinement and validate the assembly.

2. `02_gene_annotation.sh`
   - Map RNA-seq reads and construct transcripts with HISAT2 and StringTie.
   - Predict coding regions with TransDecoder.
   - Combine RNA, protein, and ab initio evidence with GALBA and AGAT.
   - Assign homologs with BLAST and perform GO enrichment.

3. `03_repeat_TE_analysis.sh`
   - Build repeat libraries with RepeatModeler, LTR_retriever, and SRF.
   - Combine the libraries with avian repeat databases and remove redundancy.
   - Annotate repeats with RepeatMasker.
   - Identify solo and intact LTRs and generate repeat landscapes.

4. `04_phylogenetic_analysis.sh`
   - Align the 12 shared GRC-linked genes with MAFFT.
   - Trim alignments with ClipKIT.
   - Infer trees and test alternative topologies with IQ-TREE.

5. `05_expression_analysis.sh`
   - Map brain and heart RNA-seq reads to A-chrs and testis reads to A-chrs plus GRC.
   - Count genes, other repeats, and intact LTRs with featureCounts.
   - Compare GRC and A-chromosome ERV sequences with BLAST.
   - Calculate TPM, run DESeq2 tissue comparisons, and test germ-cell fractions of 1%, 10%, 20%, and 30% in the embedded R section.

## Notes

- Run the repeat workflow for the A-chrs and GRCs of House Finch, Common Rosefinch, and Blue Tit.
- The expression code expects a sample table named `Tag_RNA_tissue_IDs.txt` with the columns `file`, `ID`, and `tissue`.
