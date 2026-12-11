# Paired re-analysis of GSE33075 (CML, before and after imatinib)

Learning exercise in R/Bioconductor for a planned PhD project on
expression markers of treatment response in chronic myeloid leukemia (CML).
Date: 12 December 2026.

## Data
GSE33075 (Benito et al., Pharmacogenet Genomics 2012; PMID 22388797):
bone marrow, Affymetrix HG-U133 Plus 2.0, 9 CML patients at diagnosis and
after 4 weeks of imatinib 400 mg/day, plus 9 healthy donors (27 arrays).

## What was done
1. Downloaded with GEOquery (returnType = "ExpressionSet", no platform annotation, because of the 1 GB memory limit).
2. Values were already log2 (range 1.76-14.28).
3. Groups from sample titles (letter = patient, last digit = time).
4. QC: boxplot (uniform) and PCA on the 5,000 most variable probes.
5. Paired analysis with limma: ~ patient + group; week 4 vs diagnosis; Benjamini-Hochberg FDR.

## Results
- 54,675 probes tested; 7,972 with FDR < 0.05 (3,867 up, 4,105 down at week 4).
- 4,712 with FDR < 0.05 and |log2FC| > 0.6.
- PC1 separates week-4 samples from diagnosis and healthy samples.
- One diagnosis sample (GSM818672, patient D) lies among week-4 samples on the PCA; it was kept.

## Limitations
- Only 9 patients, all with a good response; this shows early treatment effects, not response differences.
- Probes, not genes; no gene annotation or pathway analysis yet.
- No probe filtering, so counts are not comparable with the original paper (594 genes, SAM, filtered).
- Part of the change may reflect altered cell composition of bone marrow; not tested.
- GEO metadata: patient H age differs between diagnosis (70) and week 4 (42).

## Use of AI assistance
The code and the interpretation of the results were developed step by step with an
AI assistant (Claude, Anthropic) as a learning exercise. The author ran each step,
checked that the outputs matched what was described, and is learning to interpret
such analyses. The interpretations in this README have not been independently
verified and this is not claimed as fully independent work.

## Files
Analysis 2.R (code), paired_results.csv (limma table), boxplot.png, pca.png,
volcano.png, sessionInfo.txt.
