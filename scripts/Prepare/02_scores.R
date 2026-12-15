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
        library(purrr)
        library(readr)
        library(tibble)
    })
    input_core4_dir <- file.path(config$pipeline, "analysis_ready_core", "ready_v3_core4")
    input_hrs_dir <- file.path(config$pipeline, "analysis_ready_core", "ready_v3_hrs")
    out_dir <- file.path(config$pipeline, "analysis_ready_core", "domain_ready_v1")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    required_files <- c(file.path(input_core4_dir, "share_analysis_ready_long_v3_core4.rds"), file.path(input_core4_dir,
        "elsa_analysis_ready_long_v3_core4.rds"), file.path(input_core4_dir, "mhas_analysis_ready_long_v3_core4.rds"),
        file.path(input_core4_dir, "charls_analysis_ready_long_v3_core4.rds"), file.path(input_hrs_dir,
            "hrs_analysis_ready_long_v3.rds"))
    missing_files <- required_files[!file.exists(required_files)]
    if (length(missing_files) > 0) {
        stop("Missing required input files:\n", paste(missing_files, collapse = "\n"))
    }
    z_score <- function(x) {
        x <- suppressWarnings(as.numeric(x))
        if (all(is.na(x)))
            return(rep(NA_real_, length(x)))
        s <- stats::sd(x, na.rm = TRUE)
        if (is.na(s) || s == 0)
            return(rep(NA_real_, length(x)))
        (x - mean(x, na.rm = TRUE)) / s
    }
    z_by_cohort <- function(x, cohort) {
        ave(x, cohort, FUN = z_score)
    }
    mean_na <- function(...) {
        mat <- cbind(...)
        out <- rowMeans(mat, na.rm = TRUE)
        all_missing <- apply(is.na(mat), 1, all)
        out[all_missing] <- NA_real_
        out
    }
    count_nonmissing <- function(...) {
        mat <- cbind(...)
        rowSums(!is.na(mat))
    }
    read_inputs <- function() {
        files <- list(SHARE = file.path(input_core4_dir, "share_analysis_ready_long_v3_core4.rds"), ELSA = file.path(input_core4_dir,
            "elsa_analysis_ready_long_v3_core4.rds"), MHAS = file.path(input_core4_dir, "mhas_analysis_ready_long_v3_core4.rds"),
            CHARLS = file.path(input_core4_dir, "charls_analysis_ready_long_v3_core4.rds"), HRS = file.path(input_hrs_dir,
                "hrs_analysis_ready_long_v3.rds"))
        out <- purrr::imap(files, ~ readRDS(.x) %>% mutate(cohort = .y))
        dplyr::bind_rows(out)
    }
    derive_domains <- function(df) {
        df %>% mutate(depression_z = z_by_cohort(depression_score, cohort), loneliness_z = z_by_cohort(loneliness_score,
            cohort), adl_z = z_by_cohort(adl_count, cohort), iadl_z = z_by_cohort(iadl_count, cohort),
            srh_z = z_by_cohort(self_rated_health, cohort), affective_score_v1 = mean_na(depression_z,
                loneliness_z), affective_component_n = count_nonmissing(depression_score, loneliness_score),
            functional_score_v1 = mean_na(adl_z, iadl_z, srh_z), functional_component_n = count_nonmissing(adl_count,
                iadl_count, self_rated_health), functional_any_limitation_v1 = ifelse(is.na(adl_any) &
                is.na(iadl_any), NA_real_, pmax(adl_any, iadl_any, na.rm = TRUE)), affective_ready_v1 = ifelse(!is.na(depression_score),
                1, 0), functional_ready_v1 = ifelse(functional_component_n >= 2, 1, 0))
    }
    build_dictionary <- function(df) {
        tibble(variable = names(df), class = purrr::map_chr(df, ~ paste(class(.x), collapse = ";")), non_missing_n = purrr::map_int(df,
            ~ sum(!is.na(.x))), observed_values = purrr::map_chr(df, ~ {
            vals <- unique(.x[!is.na(.x)])
            if (length(vals) == 0)
                return("")
            paste(head(as.character(vals), 3), collapse = " | ")
        }))
    }
    save_split_outputs <- function(df) {
        purrr::iwalk(split(df, df$cohort), function(x, nm) {
            saveRDS(x, file.path(out_dir, paste0(tolower(nm), "_domain_ready_v1.rds")))
        })
    }
    analysis_ready_v3 <- read_inputs()
    domain_ready_v1 <- derive_domains(analysis_ready_v3)
    save_split_outputs(domain_ready_v1)
    saveRDS(domain_ready_v1, file.path(out_dir, "pooled_domain_ready_v1.rds"))
    write_csv(build_dictionary(domain_ready_v1), file.path(out_dir, "domain_variable_dictionary_v1.csv"),
        na = "")
})
local({
    options(stringsAsFactors = FALSE)
    suppressPackageStartupMessages({
        library(dplyr)
        library(purrr)
        library(readr)
        library(tibble)
    })
    input_dir <- file.path(config$pipeline, "analysis_ready_core", "domain_ready_v1")
    out_dir <- file.path(config$pipeline, "analysis_ready_core", "harmonization_input_v1")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    pooled_file <- file.path(input_dir, "pooled_domain_ready_v1.rds")
    if (!file.exists(pooled_file)) {
        stop("Missing required input file: ", pooled_file)
    }
    domain_ready <- readRDS(pooled_file)
    count_nonmissing <- function(...) {
        mat <- cbind(...)
        rowSums(!is.na(mat))
    }
    harmonization_input <- domain_ready %>% transmute(cohort, source_file, source_type, id, wave, year,
        country, age, sex, education_years, education_level, depression_score, loneliness_score, affective_score_v1,
        affective_component_n, affective_ready_v1, adl_count, iadl_count, adl_any, iadl_any, self_rated_health,
        functional_any_limitation_v1, functional_score_v1, functional_component_n, functional_ready_v1,
        affective_functional_joint_ready_v1 = ifelse(affective_ready_v1 == 1 & functional_ready_v1 ==
            1, 1, 0), affective_source_profile_v1 = case_when(!is.na(depression_score) & !is.na(loneliness_score) ~
            "depression_plus_loneliness", !is.na(depression_score) ~ "depression_only", !is.na(loneliness_score) ~
            "loneliness_only", TRUE ~ NA_character_), functional_source_profile_v1 = case_when(!is.na(adl_count) &
            !is.na(iadl_count) & !is.na(self_rated_health) ~ "adl_plus_iadl_plus_srh", !is.na(adl_count) &
            !is.na(iadl_count) ~ "adl_plus_iadl", !is.na(adl_count) & !is.na(self_rated_health) ~ "adl_plus_srh",
            !is.na(iadl_count) & !is.na(self_rated_health) ~ "iadl_plus_srh", !is.na(adl_count) ~ "adl_only",
            !is.na(iadl_count) ~ "iadl_only", !is.na(self_rated_health) ~ "srh_only", TRUE ~ NA_character_))
    purrr::iwalk(split(harmonization_input, harmonization_input$cohort), function(x, nm) {
        saveRDS(x, file.path(out_dir, paste0(tolower(nm), "_harmonization_input_affective_functional_v1.rds")))
    })
    harmonization_summary <- harmonization_input %>% group_by(cohort) %>% summarise(n_rows = n(), affective_ready_n = sum(affective_ready_v1 ==
        1, na.rm = TRUE), functional_ready_n = sum(functional_ready_v1 == 1, na.rm = TRUE), joint_ready_n = sum(affective_functional_joint_ready_v1 ==
        1, na.rm = TRUE), affective_score_non_missing_n = sum(!is.na(affective_score_v1)), functional_score_non_missing_n = sum(!is.na(functional_score_v1)),
        age_non_missing_n = sum(!is.na(age)), sex_non_missing_n = sum(!is.na(sex)), education_level_non_missing_n = sum(!is.na(education_level)),
        .groups = "drop")
    harmonization_dictionary <- tibble(variable = names(harmonization_input), class = purrr::map_chr(harmonization_input,
        ~ paste(class(.x), collapse = ";")), non_missing_n = purrr::map_int(harmonization_input, ~ sum(!is.na(.x))),
        observed_values = purrr::map_chr(harmonization_input, ~ {
            vals <- unique(.x[!is.na(.x)])
            if (length(vals) == 0)
                return("")
            paste(head(as.character(vals), 3), collapse = " | ")
        }))
    saveRDS(harmonization_input, file.path(out_dir, "pooled_harmonization_input_affective_functional_v1.rds"))
    write_csv(harmonization_summary, file.path(out_dir, "harmonization_input_affective_functional_summary_v1.csv"),
        na = "")
    write_csv(harmonization_dictionary, file.path(out_dir, "harmonization_input_affective_functional_dictionary_v1.csv"),
        na = "")
})
local({
    options(stringsAsFactors = FALSE)
    suppressPackageStartupMessages({
        library(dplyr)
        library(purrr)
        library(readr)
        library(tibble)
    })
    input_dir <- file.path(config$pipeline, "analysis_ready_core", "harmonization_input_v1")
    out_dir <- file.path(config$pipeline, "analysis_ready_core", "harmonized_affective_functional_v1")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    input_file <- file.path(input_dir, "pooled_harmonization_input_affective_functional_v1.rds")
    if (!file.exists(input_file)) {
        stop("Missing required input file: ", input_file)
    }
    harm_input <- readRDS(input_file)
    na_codes_to_na <- function(x, extra = c(-1, -3, -4, -9, -10, -11, -12, -13, -14, -15, -16, -17, -18,
        88, 99, 999, 9999)) {
        x <- suppressWarnings(as.numeric(x))
        x[x %in% extra] <- NA_real_
        x
    }
    z_score <- function(x) {
        x <- na_codes_to_na(x)
        if (all(is.na(x)))
            return(rep(NA_real_, length(x)))
        s <- stats::sd(x, na.rm = TRUE)
        if (is.na(s) || s == 0)
            return(rep(NA_real_, length(x)))
        (x - mean(x, na.rm = TRUE)) / s
    }
    z_by_group <- function(x, grp) {
        ave(x, grp, FUN = z_score)
    }
    affective_functional_harmonized <- harm_input %>% mutate(across(c(age, sex, education_years, education_level,
        depression_score, loneliness_score, adl_count, iadl_count, self_rated_health, affective_score_v1,
        functional_score_v1), ~ if (cur_column() %in% c("age", "age_baseline")) {
        ifelse(.x %in% c(88, 99), as.numeric(.x), na_codes_to_na(.x))
    }
    else na_codes_to_na(.x)), sex_female_v1 = case_when(cohort == "SHARE" & sex %in% c(0, 1) ~ sex, sex ==
        2 ~ 1, sex == 1 ~ 0, TRUE ~ NA_real_), education_level_clean_v1 = education_level, affective_harmonized_v1 = z_by_group(affective_score_v1,
        cohort), functional_harmonized_v1 = z_by_group(functional_score_v1, cohort), harmonization_eligibility_v1 = ifelse(affective_functional_joint_ready_v1 ==
        1 & !is.na(age) & !is.na(sex_female_v1) & !is.na(education_level_clean_v1), 1, 0))
    purrr::iwalk(split(affective_functional_harmonized, affective_functional_harmonized$cohort), function(x,
        nm) {
        saveRDS(x, file.path(out_dir, paste0(tolower(nm), "_affective_functional_harmonized_v1.rds")))
    })
    harmonization_summary <- affective_functional_harmonized %>% group_by(cohort) %>% summarise(n_rows = n(),
        affective_non_missing_n = sum(!is.na(affective_harmonized_v1)), functional_non_missing_n = sum(!is.na(functional_harmonized_v1)),
        eligible_n = sum(harmonization_eligibility_v1 == 1, na.rm = TRUE), sex_female_non_missing_n = sum(!is.na(sex_female_v1)),
        education_non_missing_n = sum(!is.na(education_level_clean_v1)), .groups = "drop")
    harmonization_dictionary <- tibble(variable = names(affective_functional_harmonized), class = purrr::map_chr(affective_functional_harmonized,
        ~ paste(class(.x), collapse = ";")), non_missing_n = purrr::map_int(affective_functional_harmonized,
        ~ sum(!is.na(.x))), observed_values = purrr::map_chr(affective_functional_harmonized, ~ {
        vals <- unique(.x[!is.na(.x)])
        if (length(vals) == 0)
            return("")
        paste(head(as.character(vals), 3), collapse = " | ")
    }))
    saveRDS(affective_functional_harmonized, file.path(out_dir, "pooled_affective_functional_harmonized_v1.rds"))
    write_csv(harmonization_summary, file.path(out_dir, "affective_functional_harmonization_summary_v1.csv"),
        na = "")
    write_csv(harmonization_dictionary, file.path(out_dir, "affective_functional_harmonization_dictionary_v1.csv"),
        na = "")
})
