# Figure 1 reproduction vs. Li et al. 2022 (GSE91061, 109 samples: 51 Pre / 58 On, 22,067 genes, FDR < 0.05)

| Metric | Method | Ours | Paper | Match |
|---|---|---|---|---|
| DEGs from original data | DESeq2 | 144 | 144 | exact |
| DEGs from original data | edgeR | 319 | 319 | exact (requires `glmQLFit(..., legacy=TRUE)`; edgeR 4.4 default gives 383) |
| DEGs from original data | Wilcoxon | 0 | ~0 (Fig 1A) | yes |
| DEGs shared by DESeq2 & edgeR | - | 36 | 36 | exact |
| % permutations with more DEGs than original | DESeq2 | 84.88% (567/668) | 84.88% | exact, using authors' Q1-Q3 filter (85.20% with all 1000) |
| % permutations with more DEGs than original | edgeR | 78.89% (527/668) | 78.89% | exact, using authors' Q1-Q3 filter (77.50% with all 1000) |
| Genes called DEG in >=50% of permutations | DESeq2 | 30 | 30 | exact (all 1000) |
| Genes called DEG in >=50% of permutations | edgeR | 233 | 233 | exact (all 1000) |
| Original DEGs called in >=50% of permutations | DESeq2 | 22 / 144 | 22 / 144 | exact |
| Original DEGs called in >=50% of permutations | edgeR | 194 / 319 | 194 / 319 | exact |
| Mean (SD) DEGs per permutation, Fig 1A | DESeq2 | 405.7 (293.7) | ~400 (bar) | yes |
| Mean (SD) DEGs per permutation, Fig 1A | edgeR | 485.9 (224.2) | ~480 (bar) | yes |
| Mean (SD) DEGs per permutation, Fig 1A | Wilcoxon | 0.2 (4.2) | ~0 | yes |
| Mean (SD) original DEGs per permutation, Fig 1C | DESeq2 | 33.2 (17.6) | ~30 (bar) | yes |
| Mean (SD) original DEGs per permutation, Fig 1C | edgeR | 199.9 (31.8) | ~200 (bar) | yes |
| Spearman rho, Fig 1D | DESeq2 | -0.70 | -0.70 | exact |
| Spearman rho, Fig 1D | edgeR | -0.61 | -0.61 | exact |
| Top-5 GO BP terms, Fig 1E | DESeq2 / edgeR | see results/fig1/summary/Fig1E_GO_*_Q1Q3_668.tsv | see paper |

## Reproducibility notes
1. edgeR version: paper used 3.30.3; edgeR >= 4.0 changed the glmQLFit default. `legacy=TRUE` restores the paper's 319 DEGs (scripts/DEGs.R).
2. Undocumented permutation filter: the paper's "% more DEGs" values (and the GO gene list, >66 of 668) use only the 668 permutations whose Pre-label retention ratio falls within its Q1-Q3 (authors' dataProcessing.sh). Gene-level counts and Fig 1B use all 1000. This filter is not described in the Methods.
3. Data: Fig 1 inputs are in Zenodo record version v6 (record 8320659, "permuted datasets_ImmunotherapyStudy.zip"); the latest version (v10) does not contain them.
4. Permutations: we used the authors' exact 1000 permuted label sets from Zenodo (generated with set.seed(100)).
