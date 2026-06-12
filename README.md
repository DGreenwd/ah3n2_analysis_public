# Assessment of human immunity to A/H3N2 influenza subclade K during 2025 emergence

Data and analysis scripts for Harvey et al. (2026), eBioMedicine, 129:106332. [DOI: 10.1016/j.ebiom.2026.106332](https://doi.org/10.1016/j.ebiom.2026.106332).

## Reproducible container environment

This repository uses a Slurm-aware container launcher `rstudio` to provide a reproducible R/Bioconductor analysis environment. Container execution is supported through Docker or Singularity/Apptainer, with configuration managed through layered `.env` files. The environment pins software versions, manages R dependencies through `renv`, supports Python tooling through `uv`, and provides optional RStudio/Jupyter/Shiny access on HPC systems.

`.env` defines the shared reproducible container environment, including software versions, container images, project paths, and default runtime configuration used across systems.

`.env.local` contains system specific overrides for the container environment, such as HPC modules, storage locations, and cache directories that should be modified for your system. 

## Repository structure

```text
ah3n2_analysis_public/
├── config.R
├── data
│   ├── ferret_hai
│   ├── ferret_nab
│   ├── public_ah3n2_data_2026-06-08.RData
│   └── variant_clade_info.csv
├── R-4.3.2
├── README.html
├── README.md
├── ref
│   └── custom-reference-doc.docx
├── renv
│   ├── activate.R
│   ├── library
│   ├── settings.json
│   └── staging
├── renv.lock
├── rstudio
├── scripts
│   ├── AH3N2_Ferret_HAI_ACMaps_public.qmd
│   ├── AH3N2_Ferret_MN_ACMaps_public.qmd
│   └── uk_cohort_ah3n2_doc_public.qmd
└── utils
    ├── AC_config.R
    ├── AC_HAI_parameters.R
    ├── AC_MN_parameters.R
    ├── AC_utils.R
    ├── functions_for_bootstrapping_unpaired_FC.R
    ├── global_utils.R
    └── helper_functions.R
```
