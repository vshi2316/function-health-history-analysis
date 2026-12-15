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
