#!/usr/bin/env bash
# Template for site-specific settings. Copy to encapsulation_paths.sh (gitignored) and fill in.
# config.sh sources it; any variable can also be supplied from the environment.

# Raw inputs
export PRE_INPUT_DIR="/path/to/preimplantation/rawdata"          # contains capsuled/ and uncapsuled/ DNBelab outputs
export POST_INPUT_DIR="/path/to/cellranger_output/per_sample_outs" # contains Treatment/ (and Control/)
export IMG_CURVE_CSV="/path/to/curve_raw_relative_density.csv"
export IMG_STRAIN_XLSX="/path/to/hatching20261109.xlsx"            # sheet 1: hatching, sheet 2: expansion
export IMG_FACTIN_XLSX="/path/to/Factin_angular_raw.xlsx"

# Public references (populated once by ./fetch_references.sh or ./run_all.sh --fetch-refs)
# Leave unset to use the defaults (<repo>/references and <repo>/references/zhao_2025).
export REF_DIR=""                                                  # optional shared directory for all downloaded public references
export ZHAO_REF_DIR=""                                             # optional override if HumanEarlyEmbryoRefProjection/ is already unpacked elsewhere

# Conda (01_preimplantation and all figure scripts)
export CONDA_SH="/path/to/miniforge/etc/profile.d/conda.sh"

# R for the renv sections (02_postimplantation scripts 01-03 and 03_across_implantation script 01: R 4.4.0; 04_imaging: R 4.6.1).
# Point each *_SIF at an Apptainer/Singularity image with that R (containers/ has definitions for
# both), or leave it empty to use the Rscript on PATH. Then restore each section's library: (cd <section> && bash run_section.slurm setup)
export POST_SIF=""                                                 # 02_postimplantation scripts 01-03
export ACROSS_SIF=""                                               # 03_across_implantation script 01
export IMG_SIF=""                                                  # 04_imaging
# Optional: environment modules that provide R (loaded inside the image when one is set),
# shell code to run before loading them, and the container runtime to use.
export POST_R_MODULES=""
export ACROSS_R_MODULES=""
export IMG_R_MODULES=""
export CONTAINER_INIT=""
export CONTAINER_CMD=""                                            # apptainer or singularity; found on PATH if empty
export FONT_DIR=""                                                 # optional host font dir (e.g. Calibri), mounted read-only
