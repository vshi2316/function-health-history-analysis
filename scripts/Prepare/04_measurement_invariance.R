if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    options(stringsAsFactors = FALSE)
    suppressPackageStartupMessages({
        library(dplyr)
        library(lavaan)
        library(readr)
        library(tibble)
    })
    fit_stats <- function(fit, model_name) {
        idx <- c("cfi", "tli", "rmsea", "srmr", "aic", "bic", "chisq.scaled", "df.scaled", "pvalue.scaled")
        vals <- lavaan::fitMeasures(fit, idx)
        tibble(model = model_name, cfi = unname(vals["cfi"]), tli = unname(vals["tli"]), rmsea = unname(vals["rmsea"]),
            srmr = unname(vals["srmr"]), aic = unname(vals["aic"]), bic = unname(vals["bic"]), chisq = unname(vals["chisq.scaled"]),
            df = unname(vals["df.scaled"]), pvalue = unname(vals["pvalue.scaled"]))
    }
    compare_fits <- function(fits_tbl) {
        fits_tbl %>% mutate(delta_cfi = c(NA_real_, diff(cfi)), delta_rmsea = c(NA_real_, diff(rmsea)),
            invariance_pass = case_when(is.na(delta_cfi) ~ "baseline", abs(delta_cfi) <= 0.01 & abs(delta_rmsea) <=
                0.015 ~ "pass", TRUE ~ "fail"))
    }
    na_codes_to_na <- function(x, extra = c(-1, -3, -4, -9, -10, -11, -12, -13, -14, -15, -16, -17, -18,
        88, 99, 999, 9999)) {
        x <- suppressWarnings(as.numeric(x))
        x[x %in% extra] <- NA_real_
        x
    }
    safe_cfa <- function(model, data, group, group.equal = NULL) {
        tryCatch(lavaan::cfa(model, data = data, group = group, group.equal = group.equal, estimator = "MLR",
            std.lv = TRUE, missing = "listwise"), error = function(e) e)
    }
    is_successful_fit <- function(x) inherits(x, "lavaan")
    summarise_fit_result <- function(fit_obj, model_name) {
        if (is_successful_fit(fit_obj)) {
            fit_stats(fit_obj, model_name) %>% mutate(status = "ok", error_message = NA_character_)
        }
        else {
            tibble(model = model_name, cfi = NA_real_, tli = NA_real_, rmsea = NA_real_, srmr = NA_real_,
                aic = NA_real_, bic = NA_real_, chisq = NA_real_, df = NA_real_, pvalue = NA_real_, status = "failed",
                error_message = conditionMessage(fit_obj))
        }
    }
    input_dir <- file.path(config$pipeline, "analysis_ready_core", "harmonized_affective_functional_v1")
    out_dir <- file.path(config$pipeline, "analysis_ready_core", "measurement_invariance_v1")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    input_file <- file.path(input_dir, "pooled_affective_functional_harmonized_v1.rds")
    if (!file.exists(input_file)) {
        stop("Missing required input file: ", input_file)
    }
    aff_func <- readRDS(input_file)
    analysis_df <- aff_func %>% mutate(cohort = as.character(cohort), subject_id = paste(cohort, id,
        sep = "::"), across(c(depression_score, loneliness_score, adl_count, iadl_count, self_rated_health),
        na_codes_to_na), indicator_non_missing_n = rowSums(!is.na(cbind(depression_score, loneliness_score,
        adl_count, iadl_count, self_rated_health))), affective_indicator_n = rowSums(!is.na(cbind(depression_score,
        loneliness_score))), functional_indicator_n = rowSums(!is.na(cbind(adl_count, iadl_count, self_rated_health)))) %>%
        filter(harmonization_eligibility_v1 == 1) %>% arrange(cohort, subject_id, desc(wave), desc(indicator_non_missing_n)) %>%
        group_by(cohort, subject_id) %>% slice(1) %>% ungroup() %>% mutate(complete_indicator_case_v1 = ifelse(affective_indicator_n ==
        2 & functional_indicator_n == 3, 1, 0))
    cohort_snapshot_summary <- analysis_df %>% group_by(cohort) %>% summarise(n_subjects = n(), n_complete_indicator_cases = sum(complete_indicator_case_v1 ==
        1, na.rm = TRUE), depression_non_missing_n = sum(!is.na(depression_score)), loneliness_non_missing_n = sum(!is.na(loneliness_score)),
        adl_non_missing_n = sum(!is.na(adl_count)), iadl_non_missing_n = sum(!is.na(iadl_count)), srh_non_missing_n = sum(!is.na(self_rated_health)),
        depression_var = stats::var(depression_score, na.rm = TRUE), loneliness_var = stats::var(loneliness_score,
            na.rm = TRUE), adl_var = stats::var(adl_count, na.rm = TRUE), iadl_var = stats::var(iadl_count,
            na.rm = TRUE), srh_var = stats::var(self_rated_health, na.rm = TRUE), .groups = "drop") %>%
        mutate(cohort_pass_screen_v1 = n_complete_indicator_cases >= 100 & depression_non_missing_n >=
            100 & loneliness_non_missing_n >= 100 & adl_non_missing_n >= 100 & iadl_non_missing_n >=
            100 & srh_non_missing_n >= 100 & !is.na(depression_var) & depression_var > 0 & !is.na(loneliness_var) &
            loneliness_var > 0 & !is.na(adl_var) & adl_var > 0 & !is.na(iadl_var) & iadl_var > 0 & !is.na(srh_var) &
            srh_var > 0)
    included_cohorts <- cohort_snapshot_summary %>% filter(cohort_pass_screen_v1) %>% pull(cohort)
    analysis_df_mi <- analysis_df %>% filter(cohort %in% included_cohorts, complete_indicator_case_v1 ==
        1)
    if (length(included_cohorts) < 2) {
        write_csv(cohort_snapshot_summary, file.path(out_dir, "affective_functional_mi_snapshot_summary_v1.csv"),
            na = "")
        stop("Fewer than two cohorts passed the measurement invariance screening. ", "See affective_functional_mi_snapshot_summary_v1.csv.")
    }
    model_syntax <- "\n  affective =~ depression_score + loneliness_score\n  functional =~ adl_count + iadl_count + self_rated_health\n  affective ~~ functional\n"
    fit_configural <- safe_cfa(model_syntax, analysis_df_mi, "cohort")
    fit_metric <- safe_cfa(model_syntax, analysis_df_mi, "cohort", group.equal = c("loadings"))
    fit_scalar <- safe_cfa(model_syntax, analysis_df_mi, "cohort", group.equal = c("loadings", "intercepts"))
    fit_strict <- safe_cfa(model_syntax, analysis_df_mi, "cohort", group.equal = c("loadings", "intercepts",
        "residuals"))
    fits_tbl <- bind_rows(summarise_fit_result(fit_configural, "configural"), summarise_fit_result(fit_metric,
        "metric"), summarise_fit_result(fit_scalar, "scalar"), summarise_fit_result(fit_strict, "strict"))
    fits_tbl <- if (all(fits_tbl$status == "ok"))
        compare_fits(fits_tbl)
    else fits_tbl %>% mutate(delta_cfi = NA_real_, delta_rmsea = NA_real_, invariance_pass = ifelse(status ==
        "ok", "baseline_or_partial", "failed"))
    parameter_summary <- bind_rows(if (is_successful_fit(fit_configural))
        parameterEstimates(fit_configural, standardized = TRUE) %>% mutate(model = "configural")
    else tibble(), if (is_successful_fit(fit_metric))
        parameterEstimates(fit_metric, standardized = TRUE) %>% mutate(model = "metric")
    else tibble(), if (is_successful_fit(fit_scalar))
        parameterEstimates(fit_scalar, standardized = TRUE) %>% mutate(model = "scalar")
    else tibble(), if (is_successful_fit(fit_strict))
        parameterEstimates(fit_strict, standardized = TRUE) %>% mutate(model = "strict")
    else tibble())
    saveRDS(analysis_df, file.path(out_dir, "affective_functional_mi_snapshot_v1.rds"))
    saveRDS(analysis_df_mi, file.path(out_dir, "affective_functional_mi_analysis_subset_v1.rds"))
    saveRDS(list(configural = fit_configural, metric = fit_metric, scalar = fit_scalar, strict = fit_strict,
        included_cohorts = included_cohorts), file.path(out_dir, "affective_functional_mi_fits_v1.rds"))
    writeLines("Completed.", file.path(out_dir, "affective_functional_mi_model_v1.txt"))
    write_csv(cohort_snapshot_summary, file.path(out_dir, "affective_functional_mi_snapshot_summary_v1.csv"),
        na = "")
    write_csv(fits_tbl, file.path(out_dir, "affective_functional_mi_fit_summary_v1.csv"), na = "")
    write_csv(parameter_summary, file.path(out_dir, "affective_functional_mi_parameter_summary_v1.csv"),
        na = "")
})
