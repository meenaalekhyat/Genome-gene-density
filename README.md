# Genome Gene Density

![tests](https://github.com/meenaalekhyat/Genome-gene-density/actions/workflows/tests.yml/badge.svg)

Predicting how many protein-coding genes sit in each 1 Mb window of the human genome, using only features computed from the raw DNA sequence.

**Headline:** A 5-percentage-point increase in GC content is associated with 2.36x the expected protein-coding gene count, yet nonlinear machine learning offers only a little improvement over Linear Regression.

## Key findings
-  Chromosome length alone is a poor predictor. An initial chromosome-level linear regression produced a test R2 of -0.889, it came from a 6-chromosome test set and LOOCV gave about 0.21, performing worse than mean-based benchmark. This caused a pivot to local, sequence derived features at 1Mb resolution instead of chromosome level analysis.
-  GC content is the dominant predictive feature. Negative binomial regression estimated that a five-percentage-point increase in GC content corresponds to approximately 2.36 times the expected protein-coding gene count, controlling for repeat fraction.
- Gene counts are substantially overdispersed. The variance was approximately 10.3 times the mean, motivating a negative binomial model over a Poisson model. Accounting for overdispersion substantially weakened the apparent positive association between repeat fraction and gene density.
-  Gradient boosting reveals nonlinear relationships. SHAP analysis identified a sharp reduction in predicted gene density at very low GC content, followed by a progressive increase and eventual plateau. Extremely repeat-rich regions also exhibited strong negative contributions to predictions.
-  **Model complexity is not the primary bottleneck.** Gradient boosting with Poisson loss improved count-based prediction error but achieved approximately the same held-out R² as linear regression, suggesting that additional biological features may offer greater improvements than increasing model complexity alone.

## Data
| Source | What I used |
|---|---|
| [UCSC hg38 chromosomes](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/) | GRCh38 sequence for chr1–22, X, Y (FASTA) |
| [Ensembl BioMart](https://www.ensembl.org/biomart) | Gene stable ID, Chromosome/scaffold name, Gene type, Gene start (bp), Gene end (bp) |

## Pipeline
1. Split each chromosome into 1 Mb windows (3,102 windows).
2. Compute per window, directly from the sequence:
   - **GC content**: fraction of G/C among sequenced bases
   - **Repeat fraction**: fraction of soft-masked (lowercase) bases
   - **N fraction**: fraction of unsequenced bases
3. Count protein-coding genes starting in each window (20,094 genes in total, matching independent per-chromosome counts).
4. Drop windows that are ≥50% unsequenced (2,964 windows remain).

## Evaluation
Genomic observations are spatially correlated: neighbouring windows can share similar sequence composition and gene density. Randomly splitting windows into training and testing sets may therefore inflate model performance by allowing closely related genomic regions to appear in both sets.

To reduce spatial leakage, I used five-fold GroupKFold cross-validation, with chromosome identity as the grouping variable. This evaluates the model's ability to generalise to entirely unseen chromosomes rather than unseen windows within familiar chromosomes.

## Results (5-fold CV, held-out chromosomes)
| Model | R² ↑ | Poisson deviance ↓ |
|---|---|---|
| Baseline (predict mean) | −0.03 | — |
| Linear regression | 0.382 | 4.69 |
| Poisson GLM | 0.360 | 4.44 |
| Gradient boosting (squared loss) | 0.371 | 4.18 |
| **Gradient boosting (Poisson loss)** | **0.382** | **4.10** |

Negative binomial vs. Poisson (full data): AIC 16,036 vs 21,891. Variance of gene counts is ~10× the mean.

Although R² measures how much variation in gene counts a model explains, it does not account for the non-negative, discrete nature of the target variable. Linear regression produced 222 negative out-of-fold predictions, whereas Poisson regression and Poisson-loss gradient boosting generated strictly positive predictions and achieved lower Poisson deviance despite comparable or lower R² scores.

## What the model learned


<img width="572" height="453" alt="image" src="https://github.com/user-attachments/assets/6a8dbeac-6cf6-49c9-81f6-47c8f998b6dd" />


SHAP analysis of the Poisson-loss gradient boosting model identified GC content as the dominant predictive feature, with a distinctly nonlinear relationship between nucleotide composition and predicted gene density.

At GC fractions below approximately 36–37%, the model assigned strongly negative contributions, consistent with gene-poor genomic regions. Between approximately 37% and 55%, increasing GC content generally contributed to higher predicted gene counts. Beyond approximately 55%, the relationship began to plateau, although observations in this range were relatively sparse.

Repeat fraction had comparatively little predictive influence across most windows. However, extremely repeat-rich regions exhibited strongly negative SHAP values, revealing a nonlinear pattern that was not captured adequately by a single global regression coefficient.

## Case study: the KRTAP cluster
<img width="562" height="432" alt="image" src="https://github.com/user-attachments/assets/e60affed-c455-49fe-8227-c21dc82ef05e" />


An exploratory analysis of chromosome 21 revealed a striking exception to the general association between GC content and gene density. The 30–31 Mb window contained 34 protein-coding genes despite having a relatively low GC content of approximately 37%.

This interval contains members of the keratin-associated protein (KRTAP) gene family, illustrating how local gene-family organisation may produce unusually gene-dense regions that are not adequately explained by broad sequence-composition features.

Excluding this single window increased the Pearson correlation between GC content and gene count on chromosome 21 from 0.505 to 0.719.

Rather than treating this observation as erroneous data, I retained it as a biologically informative outlier. It highlights an important limitation of composition-based prediction: windows with similar nucleotide composition can exhibit substantially different gene densities due to underlying genomic architecture.

## Limitations & next steps
- Limited feature representation: GC content and repeat fraction are the only predictive features currently used. N fraction is used for quality filtering rather than prediction.

- Spatial resolution: Aggregating the genome into 1 Mb windows obscures finer-scale genomic organisation, including local gene clusters.

- Unmodelled biological variation: Gene duplication, gene-family clustering and regional genomic architecture may explain variation that nucleotide composition alone cannot capture.

- Reference dependency: The analysis is based on a single human reference assembly and gene annotation dataset.

- Variable effective sequence length: Terminal windows and windows containing ambiguous bases do not necessarily contain the same amount of observed sequence.

Future work will investigate:

- CpG density and CpG observed-to-expected ratio.

- Dinucleotide and k-mer frequencies.

- Sequence complexity and entropy.

- Repeat-class-specific features rather than aggregate repeat fraction.

- Multi-resolution analysis using 100 kb, 500 kb and 1 Mb windows.

- Count regression with an appropriate sequence-length exposure term.

- Residual analysis to identify systematically underpredicted and overpredicted genomic regions.

## How to run

### 1. Install dependencies
- install with:
```bash
 pip install -r requirements.txt

```
- the functions live in genome_density.py
- run the tests with python -m pytest

### 2. Prepare input data

Place the following files in the notebook's working directory:

- `human_genes.csv` — Ensembl BioMart gene identifiers,
  chromosome names and gene biotypes.
- `ensemble_gene_coords.txt` — Ensembl BioMart gene identifiers
  and genomic coordinates.
- `GCF_000001405.40_GRCh38.p14_assembly_report.txt` —
  GRCh38 assembly report from NCBI.
- `chr21.fa.gz` — chromosome 21 sequence from UCSC hg38.

The remaining chromosome FASTA files are downloaded
automatically during genome-wide feature extraction.

### 3. Run the notebook

```bash
jupyter notebook linear_model.ipynb
```

Run all cells sequentially to reproduce:

- Chromosome-level baseline regression
- Genome-wide feature extraction
- Exploratory data analysis
- Chromosome-grouped cross-validation
- Poisson and negative binomial regression
- Histogram-based gradient boosting
- SHAP visualisations

The feature extraction pipeline generates
`all_windows.csv`, along with intermediate
chromosome 21 datasets.
