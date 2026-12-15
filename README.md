# Mortality and first reported difficulty with basic activities according to prior function and self-rated health in five aging cohorts

This repository provides the R analysis code for our longitudinal study across five population-based aging cohorts: the Health and Retirement Study (HRS), Mexican Health and Aging Study (MHAS), Survey of Health, Ageing and Retirement in Europe (SHARE), English Longitudinal Study of Ageing (ELSA), and China Health and Retirement Longitudinal Study (CHARLS).

This README follows the Nature Portfolio Code and Software Submission Guidelines.

## 1. System requirements

* **Operating system**: Tested on Windows 64-bit (`x86_64-w64-mingw32/x64`). Compatible with Windows, macOS, and Linux environments running R.
* **Software**: R version 4.4.2.
* **R package dependencies**: `data.table` (1.18.6.1), `dplyr` (1.2.1), `haven` (2.5.5), `purrr` (1.0.4), `readr` (2.2.0), `tidyr` (1.3.2), `tidyselect` (1.2.1), `tibble` (3.3.1), `survival` (3.8-11), and `lavaan` (0.6-19). Exact session versions are recorded in `package-versions.txt`.
* **Hardware**: Standard desktop or workstation computer (16 GB RAM or higher recommended for full multi-cohort bootstrap resampling). No GPU or non-standard hardware is required.

## 2. Installation guide

1. Install R (version 4.4.2 or later) from CRAN (https://cran.r-project.org/).
2. Clone or download this repository to a local directory:

```bash
git clone [https://github.com/vshi2316/functional-history-prognosis.git](https://github.com/vshi2316/functional-history-prognosis.git)
cd functional-history-prognosis
3. Data availabilityNo participant-level data are included in this repository. Under the data-use agreements and participant privacy protections of the parent studies, individual-level microdata cannot be redistributed. Researchers wishing to reproduce the analyses must register with and obtain the official Stata data releases directly from each cohort portal:HRS: https://hrs.isr.umich.edu/data-products (RAND HRS Longitudinal File 2022, Gateway Harmonized HRS D, and Cross-Wave Tracker)MHAS: https://www.mhasweb.org/ (Gateway Harmonized MHAS D)SHARE: https://share-eric.eu/data/data-access (easySHARE Release 9.0.0, Gateway Harmonized SHARE G, and Gateway End-of-Life)ELSA: https://www.elsa-project.ac.uk/accessing-elsa-data (Gateway Harmonized ELSA H and End-of-Life archives via the UK Data Service)CHARLS: https://charls.charlsdata.com/ (Gateway Harmonized CHARLS D, wave-specific Health Status and Functioning modules, and Exit Interviews)After authorized download, configure the local paths to your provider files in config/config.R or set the FHH_DATA_DIR environment variable to point to your local data directory. Derived visit-date, interview-status, and mortality-endpoint tables are constructed automatically from the provider releases by the pipeline in scripts/Inputs/.4. Repository contentsOnly analysis scripts, configuration files, and metadata are distributed in this repository:Plaintext.
├── config/
│   ├── config.R                  # Centralized paths for local inputs and output directories
│   └── selfcare_items.csv        # Cross-cohort item dictionary for the five basic self-care tasks
├── scripts/
│   ├── Inputs/                   # Extraction of visit dates, direct/proxy status, and mortality endpoints
│   ├── Prepare/                  # Cohort harmonization, composite/affective scores, and CFA invariance
│   ├── Mortality/                # Time-updated mortality, component/timing models, 5-year risk, and AUC
│   └── Activity/                 # Five-task landmarks, clinical/IPOW/component models, and mobility models
├── run_all.R                     # End-to-end execution of the full analysis pipeline
├── run_rebuild_visit_inputs.R    # Standalone entry point for visit dates and interview status
├── run_prepare.R                 # Standalone entry point for cohort preparation and five-task records
├── run_build_mortality_inputs.R  # Standalone entry point for cohort mortality endpoints
├── run_mortality.R               # Standalone entry point for all mortality analyses
├── run_activity.R                # Standalone entry point for all basic activity analyses
├── package-versions.txt          # Recorded R and package versions from completed runs
├── .gitignore                    # Excludes local data and generated results from version control
└── LICENSE                       # MIT License
5. Instructions for useRunning the full pipelineAfter configuring local cohort data paths in config/config.R (or setting FHH_DATA_DIR), run the complete workflow from the repository root in R:RSys.setenv(FHH_DATA_DIR = "/path/to/your/local/cohort_data")
source("run_all.R", encoding = "UTF-8")
Running stage by stageTo execute individual stages sequentially:Rsource("run_rebuild_visit_inputs.R", encoding = "UTF-8")
source("run_prepare.R", encoding = "UTF-8")
source("run_build_mortality_inputs.R", encoding = "UTF-8")
source("run_mortality.R", encoding = "UTF-8")
source("run_activity.R", encoding = "UTF-8")
Individual scripts inside scripts/ also load config/config.R automatically when sourced directly and read upstream artifacts from results/. All bootstrap procedures use 1,000 participant-level resamples with fixed random seeds.Expected outputs and mapping to manuscript resultsAll numerical outputs are written to a local results/ directory (created automatically at runtime and excluded from Git). Expected runtime for the complete five-cohort pipeline including all 1,000-draw bootstrap resamples is several hours on a standard desktop computer, depending on CPU speed and available memory.ModuleOutput folder (results/)Corresponding manuscript resultsscripts/Inputs/01–03visit_inputs/, mortality_inputs/Derived visit timing, direct/proxy status, and mortality endpointsscripts/Prepare/01–04preparation/Table 1 (Panel A), Supplementary Table S2scripts/Mortality/01–03mortality_dynamic/, mortality_nonlinearity/Table 1 (Panels B–C), Supplementary Tables S1, S3–S5, S10scripts/Mortality/04mortality_components/Fig. 1c, Supplementary Table S8scripts/Mortality/05mortality_clinical/Fig. 1b, Supplementary Figs. 1–2, Supplementary Tables S6–S7scripts/Mortality/06mortality_recent_and_earlier/Fig. 1d, Supplementary Table S9scripts/Mortality/07mortality_absolute_risk/Fig. 2a–b, Supplementary Table S11scripts/Mortality/08–09mortality_discrimination/Fig. 2c–d, Supplementary Table S12scripts/Activity/01–03activity_records/, activity_landmarks/, activity_models/Fig. 3a–b, Supplementary Figs. 3–4, Supplementary Tables S13–S16, S18scripts/Activity/04–05activity_followup_and_mobility/, activity_mobility_models/Table 2, Fig. 3c–d, Supplementary Tables S17, S196. License and contactThis codebase is released under the MIT License (see LICENSE). For questions regarding the analysis scripts or reproducibility, please contact the corresponding author: Jing-yi Sun (sunjy@sdfmu.edu.cn).
