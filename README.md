# EN.601.639 final project

Reanalysis of cortical single-nucleus RNA-seq from the Gba and SNCA mouse study by [Vidyadhara et al. (2025)](https://doi.org/10.1038/s41467-025-63444-9). The study data are available in GEO under GSE283187.

1. Apply QC, log-normalize RNA, integrate the mice by RPCA, and review Louvain clusters with a weighted Leiden comparison. Use marker expression to assign cell classes
2. Run nucleus-level MAST for comparison with the published results. Use mouse-level edgeR pseudobulk analysis to explore DGE in excitatory nuclei from Gba and Gba-SNCA mice relative to wt, treating each mouse as a biological replicate so the analysis accounts for variability between animals. Check sensitivity to uncertain cluster labels and the inferred X/Y expression profile.
3. Fit a mouse-level model across all four genotypes to estimate the effects of Gba and SNCA and test their interaction by comparing the Gba effect with and without the SNCA transgene.
4. Test whether the Gba-associated expression pattern carries over to mice with the SNCA transgene, using mouse-level splits.

## Set up the R environment

Run this setup once. All packages and the notebook kernel use the same Conda environment, `gba-cortex-r`.

```bash
conda create -n gba-cortex-r --override-channels -c conda-forge -c bioconda \
  r-base=4.2.3 r-matrix=1.5_4.1 r-seurat=4.2.0 r-seuratobject=4.1.3 \
  r-igraph=1.5.1 r-mclust r-irkernel=1.3.2 jupyter_client=8 python=3.11 pip ipykernel \
  bioconductor-singlecellexperiment=1.20.0 bioconductor-limma=3.54.0 \
  bioconductor-org.mm.eg.db=3.16.0 bioconductor-go.db=3.16.0 \
  bioconductor-decoupler=2.4.0 bioconductor-dorothea=1.10.0 \
  r-locfit r-statmod r-reshape2 r-abind r-plyr r-progress cxx-compiler

conda run -n gba-cortex-r Rscript -e '
  sources <- c(
    MAST = "https://codeload.github.com/bioc/MAST/tar.gz/4f179872a4268680788506730fa7f318750c274e",
    edgeR = "https://codeload.github.com/bioc/edgeR/tar.gz/ddb1cb9b22c1d27179ea4be7adefd72cc66c4fa7"
  )
  archives <- file.path(tempdir(), paste0(names(sources), ".tar.gz"))
  for (i in seq_along(sources)) download.file(sources[i], archives[i], mode = "wb")
  install.packages(archives, lib = .Library, repos = NULL, type = "source")
  stopifnot(packageVersion("MAST") == "1.24.1", packageVersion("edgeR") == "3.40.2")
'

conda run -n gba-cortex-r Rscript -e \
  'IRkernel::installspec(user = TRUE, name = "gba-cortex-r", displayname = "R (Gba Cortex)")'
```

For the scVI cells on linux, install (cpu) PyTorch and scvi-tools in the same environment.

```bash
conda run -n gba-cortex-r python -m pip install --index-url https://download.pytorch.org/whl/cpu \
  'torch==2.7.1+cpu'
conda run -n gba-cortex-r python -m pip install 'scvi-tools==1.3.3' 'anndata==0.11.4' \
  'jax==0.6.2' 'jaxlib==0.6.2' 'flax==0.10.7' 'optax==0.2.9' 'numpyro==0.19.0'
conda run -n gba-cortex-r python -m ipykernel install --user \
  --name gba-cortex-python --display-name 'Python (Gba Cortex)'
```

## Download the study data

The GEO archive is about 1.1 GB. It contains one sparse UMI count matrix, one feature table, and one barcode table per mouse. These are the deposited counts used as input for the analysis. FASTQ files are only needed to repeat read alignment and counting.

| Genotype | GEO samples | Mice |
| --- | --- | --- |
| WT | GSM8657363–GSM8657366 | 4 |
| Gba | GSM8657356–GSM8657359 | 4 |
| SNCA | GSM8657360–GSM8657362 | 3 |
| Gba-SNCA | GSM8657353–GSM8657355 | 3 |

```bash
mkdir -p data/raw
curl -fL --retry 3 -C - -o data/GSE283187_RAW.tar \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283187/suppl/GSE283187_RAW.tar
tar -xf data/GSE283187_RAW.tar -C data/raw
```

## Open the notebooks

| Notebook | Analysis | Outputs |
| --- | --- | --- |
| [data_processing.ipynb](data_processing.ipynb) | Import, filter, log-normalize, integrate by RPCA, and cluster nuclei. Annotate cell types and check mixed markers in raw counts. | Filtered raw counts in `data/qc/`, normalized expression in `data/normalized/`, and cluster labels and annotations in `data/clustering/`. |
| [differential_expression.ipynb](differential_expression.ipynb) | Compare Gba and Gba-SNCA with WT using MAST and mouse-level edgeR, check X/Y sensitivity, test GO enrichment, and estimate the Gba × SNCA interaction. | Pseudobulk inputs and differential expression tables in `data/differential_expression/`, with figures in its `figures/` subdir. |
| [pca_expression_state_transfer.ipynb](pca_expression_state_transfer.ipynb) | Validate a Gba expression classifier by leaving out one source mouse at a time, then score held-out SNCA-background mice. | Mouse cohorts, PCA scores, and raw counts prepared for scVI in `data/expression_state_transfer/`. |
| [scvi_expression_state_transfer.ipynb](scvi_expression_state_transfer.ipynb) | Run in Python (Gba Cortex) after exporting counts from the R notebook. Fit scVI using the saved mouse split and compare with PCA scores. | scVI scores and comparison tables in `data/expression_state_transfer/`. |
