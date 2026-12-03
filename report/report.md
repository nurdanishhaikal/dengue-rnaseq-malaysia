# Report: host blood transcriptome in Malaysian dengue patients

Re-analysis of GEO GSE279208 (Institute for Medical Research, NIH Malaysia). Analysis run on 4 December 2026.

## 1. Question

Which host genes and pathways differ between the blood of dengue patients and healthy people in this Malaysian cohort, and does an open, reproducible re-analysis give a biologically sensible picture?

## 2. Data

- 26 blood/PBMC samples: 10 healthy controls, 13 dengue with warning signs, 3 severe dengue.
- Paired-end RNA-seq on DNBSEQ-G400; raw reads in BioProject PRJNA1171376 (26 runs, ~75 GB).
- Used here: the per-sample read counts published on GEO (RSEM expected counts from the authors' BGI pipeline, GRCh38). Every sample lists the same 16,642 genes.

## 3. Methods

| Step | Script | What and why |
| --- | --- | --- |
| Download | `scripts/01_download_geo.py` | Count files and sample metadata from GEO's file server |
| Count matrix | `scripts/02_build_count_matrix.py` | 16,642 genes × 26 samples; checks all samples list the same genes |
| QC + DE | `scripts/03_deseq2.R` | Counts rounded (RSEM gives decimals). Genes kept if ≥10 reads in ≥10 samples (13,263 kept). DESeq2 with design `~ condition`, healthy as reference. VST for PCA and sample distances. apeglm-shrunk log2 fold changes. Significant = padj < 0.05 and abs(log2FC) > 1 |
| Enrichment | `scripts/04_enrichment.R` | GSEA (fgsea) on MSigDB Hallmark sets, genes ranked by the Wald statistic. GO Biological Process over-representation (clusterProfiler) for up and down genes separately, with all tested genes as background, near-duplicate terms merged |

Versions: R 4.6.2, Bioconductor 3.24, DESeq2 1.54.0, apeglm 1.36.0, fgsea 1.40.0, clusterProfiler 4.22.1, msigdbr 26.1.1, org.Hs.eg.db 3.24.6, Python 3.13. Full list in `results/sessionInfo.txt`.

## 4. Quality control

![PCA](../results/figures/pca.png)

- PC1 (45% of variance) separates healthy controls from most dengue samples, so disease status is the main source of variation, as expected.
- No sample is more than 3 standard deviations from the mean on PC1.
- One sample with warning signs sits among the healthy controls. Possible reasons: sampled later in the illness, or milder disease. Day of illness is not in the GEO metadata, so this cannot be checked. The sample was kept: removing samples because they do not fit the expected pattern would bias the result.
- The 3 severe cases do not form a separate group from the warning-signs cases.

Sample-to-sample distances: `results/figures/sample_distances.png`.

## 5. Differential expression: dengue vs healthy

| Comparison | Samples | Up | Down |
| --- | --- | --- | --- |
| Dengue (all) vs healthy | 16 vs 10 | 970 | 373 |
| Warning signs vs healthy | 13 vs 10 | 1,201 | 629 |
| Severe vs healthy | 3 vs 10 | 689 | 226 |

padj < 0.05 and abs(log2FC) > 1. The severe row rests on only 3 samples and should be read as exploratory.

![Volcano](../results/figures/volcano.png)

Main findings:

1. **Interferon response.** *IFI27* is the strongest effect in the dataset (log2FC 8.4, about 330-fold, padj 2e-34). Other interferon-stimulated genes also rise (*ISG15*, *IFI44L*, *RSAD2*). *IFI27* has been reported before as a marker of viral infection, including dengue.
2. **Plasmablast expansion.** Many of the top genes run the cell cycle (*CDK1*, *BUB1*, *RRM2*, *ASPM*, *CDC20*), alongside plasma-cell markers *SDC1* (CD138, log2FC 6.6), *MZB1* (5.0), *TNFRSF17*/BCMA (4.1) and *JCHAIN* (3.9). Together these point to large numbers of dividing, antibody-producing plasmablasts in the blood, a known feature of acute dengue.
3. **Strongest decrease:** *LYPD2* (log2FC -5.6). Its role in blood cells is not well described, so it is reported but not interpreted.

Top 50 genes: `results/figures/heatmap_top50.png`. Full list of 1,343 significant genes: `results/tables/deg_dengue_vs_healthy.tsv`.

## 6. Pathways

![Hallmark GSEA](../results/figures/gsea_hallmark.png)

- 25 Hallmark sets change (padj < 0.05). The strongest are higher in dengue: E2F targets (NES 3.1), G2M checkpoint (2.9), MYC targets, mTORC1 signalling, interferon-alpha (2.5) and interferon-gamma (2.3) response, unfolded protein response (2.5) and oxidative phosphorylation.
- This fits the gene-level picture: dividing cells (E2F, G2M), an antiviral interferon response, and cells under heavy protein-making load (unfolded protein response, protein secretion), as expected for antibody-secreting plasmablasts.
- GO over-representation: up genes are dominated by cell division terms (78 terms). Down genes give 57 terms, mostly neural development and synapse terms. These look like generic gene-family overlaps rather than real blood biology and are not interpreted. One down term, *antigen processing and presentation of exogenous antigen*, fits reports of reduced antigen presentation in dengue, but rests on only 9 genes.

Figure: `results/figures/go_bp_ora.png`. Tables: `results/tables/gsea_hallmark.tsv`, `results/tables/go_bp_ora.tsv`.

## 7. Comparison with the original study

The authors reported 6,466 genes changed in the warning-signs group and 3,082 in the severe group at P < 0.05 (unadjusted). This re-analysis finds 1,830 and 915 genes for the same comparisons, using an adjusted p-value and a 2-fold minimum change. The difference comes mainly from the stricter, multiple-testing-corrected threshold, not from disagreement in direction. Both analyses point to strong immune and cell-cycle changes.

## 8. Limitations

- **Published counts, not raw reads.** The counts come from the authors' pipeline, with an undocumented gene filter (16,642 genes listed). `nextflow/run_nfcore.sh` is ready to re-quantify 4 samples from raw reads with nf-core/rnaseq and compare (`nextflow/compare_counts.R`), but has not been run yet: it needs a 16 GB machine (GitHub Codespaces), and the laptop used here has 3.4 GB.
- **Rounded RSEM counts.** Standard practice when only RSEM output exists, but a small approximation.
- **Small severe group (n = 3).** No reliable severe-specific conclusions.
- **Missing clinical data.** No day of illness, age, sex, serotype or primary/secondary infection status in GEO, so none of these could be adjusted for. Blood cell composition changes a lot in dengue, so part of the gene-level signal reflects changes in which cells are present (for example more plasmablasts), not only changes inside each cell.
- **Tissue label "blood/pbmc".** It is not clear whether all samples are whole blood or PBMC.

## 9. What failed or surprised

- The first package install failed on a temporary DNS error, and two annotation packages (org.Hs.eg.db, GO.db) are only published as source. `scripts/00_install_r_packages.R` now checks that every package loads.
- GEO's web pages block scripts with a CAPTCHA, so data and metadata come from GEO's file server and NCBI E-utilities.
- The "xls" count files are tab-separated text.
- ENA's API was unreachable from this network, so SRA run information came from NCBI instead.
