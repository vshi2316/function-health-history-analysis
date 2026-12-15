data_root <- normalizePath(Sys.getenv("FHH_DATA_DIR", unset = file.path(project_dir, "data")), winslash = "/",
    mustWork = FALSE)
result_root <- file.path(project_dir, "results")
pipeline <- file.path(result_root, "preparation")
adjudicated_dir <- file.path(data_root, "adjudicated")
longitudinal <- file.path(pipeline, "analysis_ready_core/longitudinal_models_v1/affective_functional_longitudinal_input_v1.rds")
domain <- file.path(pipeline, "analysis_ready_core/domain_ready_v1/pooled_domain_ready_v1.rds")
candidate <- file.path(result_root, "mortality_dynamic/candidate/dynamic_candidate_exact.rds")
scaling <- file.path(dirname(candidate), "fixed_scaling.csv")
linear_contrasts <- file.path(result_root, "mortality_dynamic/models/history_vs_deviation_contrasts.csv")
overlay <- file.path(result_root, "activity_records/selfcare5_overlay.rds")
raw_files <- c(HRS = file.path(data_root, "HRS/randhrs1992_2022v1.dta"), HRS_harmonized = file.path(data_root,
    "HRS/H_HRS_d.dta"), MHAS = file.path(data_root, "MHAS/H_MHAS_d.dta"), SHARE = file.path(data_root,
    "SHARE/GH_SHARE_g.dta"), SHARE_easy = file.path(data_root, "SHARE/easySHARE_rel9-0-0.dta"), ELSA = file.path(data_root,
    "ELSA/gh_elsa_h.dta"), CHARLS = file.path(data_root, "CHARLS/H_CHARLS_D_Data.dta"))
charls_proxy_files <- c(`2` = file.path(data_root, "CHARLS/2013/Health_Status_and_Functioning.dta"),
    `3` = file.path(data_root, "CHARLS/2015/Health_Status_and_Functioning.dta"),
    `4` = file.path(data_root, "CHARLS/2018/Health_Status_and_Functioning.dta"))
mortality_files <- c(HRS_tracker = file.path(data_root, "HRS/trk2022tr_r.dta"),
    SHARE_EOL = file.path(data_root, "SHARE/GH_SHARE_EOL_g.dta"),
    CHARLS_exit2013 = file.path(data_root, "CHARLS/2013/Exit_Interview.dta"),
    CHARLS_exit2020 = file.path(data_root, "CHARLS/2020/Exit_Module.dta"),
    CHARLS_wave1 = file.path(data_root, "CHARLS/2011/health_status_and_functioning.dta"))
elsa_eol_files <- file.path(data_root, "ELSA", c("elsa_endoflife_hcap2_w10.dta",
    "elsa_endoflife_w6archive.dta", "elsa_eol_w2_archive_v1.dta", "elsa_eol_w3_archive_v1.dta",
    "elsa_eol_w4_archive_v1.dta", "h_elsa_eol_a2.dta", "wave_11_elsa_eol_eul.dta"))
study_inputs <- c(candidate = candidate, scaling = scaling, dates = file.path(adjudicated_dir, "visit_dates.csv"),
    proxy = file.path(adjudicated_dir, "interview_status.csv"), endpoint = file.path(adjudicated_dir,
        "mortality_main.rds"), charls_endpoint = file.path(adjudicated_dir, "mortality_charls.rds"),
    longitudinal = longitudinal)
config <- list(project_dir = project_dir, data_root = data_root, result_root = result_root, pipeline = pipeline,
    adjudicated_dir = adjudicated_dir, longitudinal = longitudinal, domain = domain, candidate = candidate,
    scaling = scaling, linear_contrasts = linear_contrasts, overlay = overlay, raw_files = raw_files,
    charls_proxy_files = charls_proxy_files, mortality_files = mortality_files, elsa_eol_files = elsa_eol_files,
    study_inputs = study_inputs)
dir.create(result_root, recursive = TRUE, showWarnings = FALSE)
