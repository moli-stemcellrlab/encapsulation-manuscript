# `01_preimplantation` Conda Environments

- **`pre-preprocessing.yml`**: Used by `00_prepare_references.py` and `01_preprocessing.py` (Python 3.12 + Scanpy + rpy2/anndata2ri + R 4.3.1 base/conda stack).
- **`pre-manuscript.yml`**: Used by `02_integration.py`, `03_reference_mapping.R`, `04_figures.R`, `05_de_and_enrichment.R`, `06_hdwgcna.R`, `07_comparative_figures.R`, `02_postimplantation/{04,05}_*.R`, and `03_across_implantation/02_figures.R` (Python 3.12 + R 4.3.3 base/conda stack).
- **`extra_r_packages.tsv`** & **`install_extra_r.R`**: R packages from CRAN, Bioconductor and GitHub that conda does not provide (e.g. `SoupX`, `Seurat`, `hdWGCNA`, `miloR`), pinned to exact versions or commits and installed after the conda environment is created.
- **`reference_checksums.sha256`**: SHA-256 digests of the E-MTAB-3929, GSE177689, and MSigDB KEGG legacy GMT references fetched by `fetch_references.sh`; `00_prepare_references.py` stops if any file does not match.

## Recreating Both Environments

Both `.yml` files pin exact `linux-64` conda builds. Create each environment on a node with internet access, then run `install_extra_r.R` inside it. `PIP_NO_CACHE_DIR=1` makes `rpy2` build against that environment's own R:

```bash
# 1. pre-preprocessing
PIP_NO_CACHE_DIR=1 conda env create -f 01_preimplantation/env/pre-preprocessing.yml
conda activate pre-preprocessing
R_LIBS_USER=/nonexistent R_HOME="$CONDA_PREFIX/lib/R" RENV_CONFIG_AUTOLOADER_ENABLED=FALSE \
  Rscript --vanilla 01_preimplantation/env/install_extra_r.R --env pre-preprocessing --jobs 4

# 2. pre-manuscript
PIP_NO_CACHE_DIR=1 conda env create -f 01_preimplantation/env/pre-manuscript.yml
conda activate pre-manuscript
R_LIBS_USER=/nonexistent R_HOME="$CONDA_PREFIX/lib/R" RENV_CONFIG_AUTOLOADER_ENABLED=FALSE \
  Rscript --vanilla 01_preimplantation/env/install_extra_r.R --env pre-manuscript --jobs 4
```

`install_extra_r.R` installs the pinned packages in dependency order, adds the Carlito figure fonts (`pre-manuscript` only), and ends by checking every pinned version, the `rpy2` link to R and the fonts.

To verify an existing environment offline without installing anything, run the check inside that activated environment:

```bash
conda activate pre-preprocessing
R_LIBS_USER=/nonexistent R_HOME="$CONDA_PREFIX/lib/R" RENV_CONFIG_AUTOLOADER_ENABLED=FALSE \
  Rscript --vanilla 01_preimplantation/env/install_extra_r.R --env pre-preprocessing --check-only

conda activate pre-manuscript
R_LIBS_USER=/nonexistent R_HOME="$CONDA_PREFIX/lib/R" RENV_CONFIG_AUTOLOADER_ENABLED=FALSE \
  Rscript --vanilla 01_preimplantation/env/install_extra_r.R --env pre-manuscript --check-only
```

If the `rpy2` check reports the wrong R version, rebuild `rpy2-rinterface` in that environment and check again:

```bash
pip install --no-cache-dir --force-reinstall --no-deps rpy2-rinterface==3.6.2
```
