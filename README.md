# Encapsulation Manuscript

Reproducible analysis repository for regenerating the scRNA-seq and imaging tables, processed objects, and publication figures for blastoid encapsulation manuscript.

Archived on Zenodo: [10.5281/zenodo.25275063](https://doi.org/10.5281/zenodo.25275063) (all versions; resolves to the latest).

## Pipeline and figures

| Section | Manuscript panels | Description | Figure script |
|---|---|---|---|
| `01_preimplantation` | Fig. 3d–e, Extended Data Figs. 5c–f and 6e (pre) | Preimplantation annotation, Zhao 2025 reference mapping, canonical markers, and 4-dataset fastMNN integration | `01_preimplantation/04_figures.R` |
| `01_preimplantation` | Fig. 5a–g, Extended Data Fig. 8a–b | Hatched vs. unencapsulated DE, curated GSEA, *ACTB* lineage expression, and hdWGCNA | `01_preimplantation/07_comparative_figures.R` |
| `02_postimplantation` | Fig. 3k–l, Extended Data Figs. 6b–d and 6e (post) | Postimplantation annotation (with manual EVT subcluster), Zhao 2025 reference mapping, and lineage markers | `02_postimplantation/05_figures.R` |
| `03_across_implantation` | Fig. 3m–n, Extended Data Fig. 6f–g | Across-implantation integrated Monocle3 trajectories (Hatched and all-4-samples) | `03_across_implantation/02_figures.R` |
| `04_imaging` | Fig. 6d, Supplementary Table | Polar-angle density PERMANOVA across four markers (Hatched vs. unencapsulated) | `04_imaging/01_permanova.R` |
| `04_imaging` | Fig. 4c, Extended Data Fig. 7a | Blastoid vs. human embryo strain trajectory permutation tests (hatching- and expansion-aligned) | `04_imaging/02_strain_permutation.R` |
| `04_imaging` | Fig. 6h | F-actin polar-angle density curves, two imaging batches pooled (Hatched, unencapsulated, Big capsule), no statistical test | `04_imaging/03_factin_angular_curves.R` |

All figures export to `output/<section>/figs/` (named by figure and panel, e.g. `fig3d_*`, `ed5c_*`) as `.png`, `.pdf`, and editable `.pptx` via `style/palette_and_theme.R`.

## Requirements

- Linux (x86-64) with `bash` and `conda` or `mamba` (for `01_preimplantation` and `02`/`03` figure scripts).
- R 4.4.0 (`02_postimplantation`, `03_across_implantation`) and R 4.6.1 (`04_imaging`), either locally or via Apptainer/Singularity (`containers/`).
- SLURM is optional (`--mode slurm`); everything also runs in a plain shell.

Tested on Rocky Linux 9.4 (x86-64) with bash 5.1, conda 26.5 (Miniforge), Singularity 3.9.7 and SLURM 25.05.

A full run takes ~50 min total (peak ~22 GB RAM); one-time environment setup takes ~1–1.5 h.

## Input data

| Input | Source | Variable |
|---|---|---|
| Preimplantation scRNA-seq (DNBelab C4) | GEO [GSE359228](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE359228) | `PRE_INPUT_DIR` |
| Postimplantation scRNA-seq (Cell Ranger) | GEO [GSE359228](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE359228) | `POST_INPUT_DIR` |
| Organoid polar-angle density curves (`curve_raw_relative_density.csv`) | Source Data, Fig. 6d, 6h | `IMG_CURVE_CSV` |
| Blastoid and human embryo strain workbook (`hatching20261109.xlsx`) | Source Data, Fig. 4c and Extended Data Fig. 7a | `IMG_STRAIN_XLSX` |
| F-actin polar-angle curves, Hatched, unencapsulated and Big capsule (`Factin_angular_raw.xlsx`) | Source Data, Fig. 6h | `IMG_FACTIN_XLSX` |

Public references are downloaded and checksum-verified once by `./fetch_references.sh` into `REF_DIR` (default `references/`); all sections then run offline:

- Petropoulos et al. (`E-MTAB-3929`) and Kagawa et al. (`GSE177689`) scRNA-seq
- Zhao et al. (2025) human early embryo reference projection (Zenodo [10.5281/zenodo.12189592](https://doi.org/10.5281/zenodo.12189592))
- Xiang et al. (2020) and Zhao et al. (2025) marker spreadsheets
- MSigDB KEGG legacy v2024.1.Hs

### GEO GSE359228 layout

Unpack `GSE359228_RAW.tar` and copy (do not symlink if using containers) each library's three `*<prefix>_filtered_*` files into its filtered directory and its three `*<prefix>_raw_*` files into its raw directory. The files can keep their GEO names (`GSM…_<prefix>_filtered_matrix.mtx.gz`) or be renamed to `barcodes.tsv.gz`, `features.tsv.gz` and `matrix.mtx.gz`. The `.bam` alignment files are not needed.

| Library | Prefix | Filtered directory | Raw directory |
|---|---|---|---|
| Preimplantation Hatched | `pre_hatched` | `$PRE_INPUT_DIR/capsuled/output/filter_matrix/` | `$PRE_INPUT_DIR/capsuled/output/raw_matrix/` |
| Preimplantation unencapsulated | `pre_uncap` | `$PRE_INPUT_DIR/uncapsuled/output/filter_matrix/` | `$PRE_INPUT_DIR/uncapsuled/output/raw_matrix/` |
| Postimplantation Hatched | `post_hatched` | `$POST_INPUT_DIR/Treatment/sample_filtered_feature_bc_matrix/` | `$POST_INPUT_DIR/Treatment/sample_raw_feature_bc_matrix/` |
| Postimplantation unencapsulated | `post_uncap` | `$POST_INPUT_DIR/Control/sample_filtered_feature_bc_matrix/` | `$POST_INPUT_DIR/Control/sample_raw_feature_bc_matrix/` |

## Setup

### 1. Configure paths

Copy `encapsulation_paths.example.sh` to `encapsulation_paths.sh` and set your input paths, `CONDA_SH`, and any optional container or reference overrides (defaults live in `config.sh`).

### 2. Fetch public references

Download and checksum-verify all public references once on a machine with internet access:

```bash
./run_all.sh --fetch-refs
# or directly: ./fetch_references.sh [--force]
```

### 3. Software environments

All environment setup steps below require internet access.

| Section / scripts | Environment | Pinned by |
|---|---|---|
| `01_preimplantation` 00–01 | conda `pre-preprocessing` | `01_preimplantation/env/pre-preprocessing.yml` + `extra_r_packages.tsv` |
| `01_preimplantation` 02–07, `02_postimplantation` 04–05, `03_across_implantation` 02 | conda `pre-manuscript` | `01_preimplantation/env/pre-manuscript.yml` + `extra_r_packages.tsv` |
| `02_postimplantation` 01–03 | R 4.4.0 + `renv` | `02_postimplantation/renv.lock` |
| `03_across_implantation` 01 | R 4.4.0 + `renv` | `03_across_implantation/renv.lock` |
| `04_imaging` | R 4.6.1 + `renv` | `04_imaging/renv.lock` |

**Conda:** create both environments with `PIP_NO_CACHE_DIR=1 conda env create -f <file>.yml`, then install the extra R packages in each activated environment following [`01_preimplantation/env/README_envs.md`](01_preimplantation/env/README_envs.md).

**R containers (optional):** build the Apptainer images from `containers/` and set their paths in `encapsulation_paths.sh`:

```bash
apptainer build --fakeroot r-4.4.0.sif containers/r-4.4.0.def   # POST_SIF, ACROSS_SIF
apptainer build --fakeroot r-4.6.1.sif containers/r-4.6.1.def   # IMG_SIF
```

Prebuilt images are on Zenodo: [10.5281/zenodo.25275764](https://doi.org/10.5281/zenodo.25275764).

**`renv` libraries:** after setting any `*_SIF` paths in `encapsulation_paths.sh`, restore each section's R library (set `GITHUB_PAT` if GitHub rate-limits downloads):

```bash
for s in 02_postimplantation 03_across_implantation 04_imaging; do
  (cd "$s" && bash run_section.slurm setup)
done
```

Figures use Calibri, falling back automatically to bundled Carlito where Calibri is absent.

## Running

```bash
# Smoke test: checks all environments and runs 04 on synthetic data (~3 min, no input data or references needed)
./run_all.sh --smoke-test

# Run all sections in order (03 needs 01 and 02)
./run_all.sh --section all --mode local

# Run a single section
./run_all.sh --section 01 --mode local

# Submit sections to SLURM (03 waits for 01 and 02; 04 is independent)
./run_all.sh --section all --mode slurm
```

Pass `--outdir DIR` to write outputs and logs under `DIR`. For SLURM, set `SBATCH_PARTITION` and `SBATCH_ACCOUNT` as needed.

## License

Released under the MIT License; see [`LICENSE`](LICENSE).
