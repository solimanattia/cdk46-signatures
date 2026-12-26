# Do CDK4/6 inhibitor resistance signatures tell us more than proliferation?

A reproducible re-analysis of public RNA-seq data from patients with HR+/HER2- metastatic breast cancer treated with palbociclib plus endocrine therapy (GSE186901).

**Short answer:** two published markers (CCNE1 and RBsig) are linked to faster progression and beat random gene sets. RBsig carries almost the same information as a simple proliferation score (Spearman 0.96). No signature showed clear added value over proliferation in 59 patients.

![Forest plot](results/fig3_forest_signatures.png)

## Question

Many expression signatures are proposed as markers of resistance to CDK4/6 inhibitors. Do they measure something specific, or mainly how fast the tumor is dividing?

## Data

| Item | Source |
|---|---|
| Expression (TPM, 90 samples: 64 baseline, 26 at progression) | GEO GSE186901, downloaded by the script |
| Progression-free survival, therapy line, tissue type, biopsy site | Additional file 1 of Park et al. 2023, saved in `data/` |

Raw reads are under controlled access (EGAS00001005736) and were not used.

## Problems found in the data, and how they were handled

1. **TPM totals are not one million.** They range from 93,222 to 851,071 per sample and correlate with PC1 (Spearman 0.82). Each sample was rescaled to one million.
2. **Six samples show a pattern that fits genomic DNA contamination.** In the three most extreme, about 94% of genes appear expressed and olfactory receptor genes are about 120 times higher than in other FFPE samples. Samples with a mean olfactory receptor TPM above 5 were excluded. The cutoff was chosen from the distribution of this score, before testing expression against outcome. Raw reads would be needed to confirm the cause.
3. **Biopsy site matters.** Liver biopsies explain 71% of PC2, and are more common at progression (11/26) than at baseline (6/64). Baseline and progression samples were therefore not compared directly.

![PCA](results/fig1_pca.png)

## Results

Analysis set: 59 baseline patients, 44 progression events. Hazard ratios are per 1 SD.

**Proliferation (positive control, already reported by the original authors):** HR 1.74 (95% CI 1.25-2.42), and 1.72 (1.23-2.41) after adjusting for therapy line and FFPE. It stays between 1.67 and 1.74 under three other QC choices.

| Signature | Correlation with proliferation | HR alone (95% CI) | FDR | HR adjusted for proliferation (95% CI) | p vs random sets |
|---|---|---|---|---|---|
| CCNE1 | 0.51 | 1.73 (1.23-2.43) | 0.002 | 1.43 (0.96-2.11) | 0.012 |
| PALOMA-3, equal weights | 0.09 | 1.22 (0.92-1.62) | 0.166 | 1.17 (0.88-1.56) | 0.318 |
| RBsig | 0.96 | 1.86 (1.32-2.61) | 0.001 | 3.27 (0.81-13.20) | 0.001 |
| RBsig without 9 shared genes | 0.95 | 1.86 (1.33-2.61) | 0.001 | 2.76 (0.80-9.53) | 0.001 |

**Random gene sets are often "significant".** Between 12% and 18% of random sets, matched on size and expression, reached p < 0.05. A significant p-value alone is weak evidence for a signature in this cohort.

The adjusted RBsig estimates are unstable because RBsig and proliferation are nearly the same variable. They do not show a stronger effect.

## Limitations

- One cohort with 44 events. A modest added value cannot be ruled out, and nothing here is externally validated.
- Every patient received palbociclib. The results describe prognosis in treated patients. They do not show who benefits from the drug.
- The PALOMA-3 signature was scored with equal weights because the original weights were not available to me. This is not a full test of that model.
- Two other signatures (IRPS and a 33-gene NeoPalAna signature) were left out before testing because gene lists or gene directions were incomplete.
- The QC cutoff was chosen from this dataset and should not be reused elsewhere without checking.

## Reproduce

    Rscript scripts/run_analysis.R

Needs R with the `survival` package. The script downloads the expression file if it is missing, writes all tables and figures to `results/`, and checks its output against the recorded values.

## References

- Park YH et al. Genome Medicine 2023. doi:10.1186/s13073-023-01201-7
- Turner NC et al. J Clin Oncol 2019. doi:10.1200/JCO.18.00925 (CCNE1)
- Malorni L et al. Oncotarget 2016. doi:10.18632/oncotarget.12010 (RBsig)
- Expanding control of the tumor cell cycle with a CDK2/4/6 inhibitor. Cancer Cell 2021. PII S1535-6108(21)00449-9 (PALOMA-3 signature)

## Author and licence

Soliman Attia Soliman Morsi, M.Sc. candidate in Genetics and Molecular Biology, Benha University. Code: MIT licence. The files in `data/` come from Park et al. 2023; cite that paper if you use them.


Code and text were drafted with an AI assistant (Claude). I ran the analysis and checked the results.
