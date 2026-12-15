# Mortality and first reported difficulty with basic activities according to prior function and self-rated health in five aging cohorts

This repository contains the R analysis scripts accompanying our multi-cohort longitudinal study across five population-based aging cohorts: the Health and Retirement Study (HRS), Mexican Health and Aging Study (MHAS), Survey of Health, Ageing and Retirement in Europe (SHARE), English Longitudinal Study of Ageing (ELSA), and China Health and Retirement Longitudinal Study (CHARLS).

The pipeline reproduces all data harmonization, measurement invariance checks, time-updated mortality models, five-year standardized mortality risks, mortality discrimination analyses, and next-visit basic activity difficulty models (including current-mobility benchmarks and survivor observation weighting) reported in the manuscript and Supplementary Tables S1–S19.

## Data availability and access

**No participant-level data are included in this repository.** All cohort datasets are governed by their respective data-use agreements and participant privacy protections and must be obtained directly by registered researchers from the official study portals:

- **HRS**: https://hrs.isr.umich.edu/data-products (RAND HRS Longitudinal File 2022, Gateway Harmonized HRS D, and Cross-Wave Tracker)
- **MHAS**: https://www.mhasweb.org/ (Gateway Harmonized MHAS D)
- **SHARE**: https://share-eric.eu/data/data-access (easySHARE Release 9.0.0, Gateway Harmonized SHARE G, and SHARE End-of-Life)
- **ELSA**: https://www.elsa-project.ac.uk/accessing-elsa-data (Gateway Harmonized ELSA H and End-of-Life archives via UK Data Service)
- **CHARLS**: https://charls.charlsdata.com/ (Gateway Harmonized CHARLS D, wave-specific Health Status and Functioning modules, and Exit Interviews)

### Expected local data layout

After obtaining the provider Stata (`.dta`) files, place them in a local directory and either point the environment variable `FHH_DATA_DIR` to that folder or place them in a local `data/` folder at the repository root (excluded from Git via `.gitignore`). File paths can also be customized directly in `config/config.R`.

```text
<FHH_DATA_DIR>/
├── HRS/
│   ├── randhrs1992_2022v1.dta
│   ├── H_HRS_d.dta
│   └── trk2022tr_r.dta
├── MHAS/
│   └── H_MHAS_d.dta
├── SHARE/
│   ├── GH_SHARE_g.dta
│   ├── easySHARE_rel9-0-0.dta
│   └── GH_SHARE_EOL_g.dta
├── ELSA/
│   ├── gh_elsa_h.dta
│   ├── elsa_eol_w2_archive_v1.dta
│   ├── elsa_eol_w3_archive_v1.dta
│   ├── elsa_eol_w4_archive_v1.dta
│   ├── elsa_endoflife_w6archive.dta
│   ├── elsa_endoflife_hcap2_w10.dta
│   ├── h_elsa_eol_a2.dta
│   └── wave_11_elsa_eol_eul.dta
└── CHARLS/
    ├── H_CHARLS_D_Data.dta
    ├── 2011/health_status_and_functioning.dta
    ├── 2013/Health_Status_and_Functioning.dta
    ├── 2013/Exit_Interview.dta
    ├── 2015/Health_Status_and_Functioning.dta
    ├── 2018/Health_Status_and_Functioning.dta
    └── 2020/Exit_Module.dta
