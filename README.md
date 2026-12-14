# Chromosome-Linear-Regression

This notebook explores predicting gene density along the human genome from DNA sequence features.

## Data:

GRCh38 chromosome sequences from UCSC and gene annotations from Ensembl BioMart, with attributes like Gene Stable ID, gene count, gc content, Gene start (bp), Gene end (bp).

## Methods so far:

1 Mb windows -> GC content, repeat fraction, N fraction -> protein-coding gene count per window(about 3100 windows)

## Findings so far:
Chromosome length alone was weak predictor. On Chr21, GC correlates 0.51 with gene count, rising to 0.72 without the KRATP cluster.

## Chr21 gc-content vs genes scatter plot:
<img width="562" height="432" alt="image" src="https://github.com/user-attachments/assets/deb5b4ee-3432-4897-bdea-9264fcd11184" />
