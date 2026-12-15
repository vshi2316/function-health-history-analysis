if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    suppressPackageStartupMessages(library(dplyr))
    na_codes_to_na <- function(x, extra = c(-1, -3, -4, -9, -10, -11, -12, -13, -14, -15, -16, -17, -18,
        88, 99, 999, 9999)) {
        x <- suppressWarnings(as.numeric(x))
        x[x %in% extra] <- NA_real_
        x
    }
    prepare_data <- function(df) {
        df %>% mutate(cohort = as.character(cohort), subject_id = paste(cohort, id, sep = "::"), across(c(year,
            age, sex_female_v1, education_level_clean_v1, affective_harmonized_v1, functional_harmonized_v1),
            ~ if (cur_column() %in% c("age", "age_baseline")) {
                ifelse(.x %in% c(88, 99), as.numeric(.x), na_codes_to_na(.x))
            }
            else na_codes_to_na(.x))) %>% arrange(cohort, subject_id, year, wave) %>% group_by(cohort,
            subject_id) %>% mutate(baseline_year = min(year, na.rm = TRUE), baseline_year = ifelse(is.infinite(baseline_year),
            NA_real_, baseline_year), time_since_baseline_years = year - baseline_year, age_baseline = first(age[!is.na(age)]),
            education_baseline = first(education_level_clean_v1[!is.na(education_level_clean_v1)]), sex_baseline = first(sex_female_v1[!is.na(sex_female_v1)])) %>%
            ungroup()
    }
    input <- file.path(config$pipeline, "analysis_ready_core/harmonized_affective_functional_v1/pooled_affective_functional_harmonized_v1.rds")
    records <- prepare_data(readRDS(input))
    dir.create(dirname(config$longitudinal), recursive = TRUE, showWarnings = FALSE)
    saveRDS(records, config$longitudinal)
    repeated <- records %>% filter(if_all(all_of(c("year", "age_baseline", "sex_baseline", "education_baseline",
        "affective_harmonized_v1", "functional_harmonized_v1")), ~ !is.na(.x))) %>% group_by(cohort, subject_id) %>%
        filter(n() >= 2) %>% ungroup()
    counts <- repeated %>% group_by(cohort) %>% summarise(participants = n_distinct(subject_id), observations = n(),
        first_year = min(year), last_year = max(year), .groups = "drop")
    baseline <- repeated %>% arrange(cohort, subject_id, year, wave) %>% group_by(cohort, subject_id) %>%
        summarise(age = first(age_baseline), female = first(sex_baseline), followup = max(year) - min(year),
            assessments = n(), affective = first(affective_harmonized_v1), functional = first(functional_harmonized_v1),
            .groups = "drop")
    profile <- baseline %>% group_by(cohort) %>% summarise(age_mean = mean(age), age_sd = sd(age), female_n = sum(female ==
        1), female_percent = 100 * mean(female == 1), followup_median = median(followup), followup_q1 = quantile(followup,
        0.25), followup_q3 = quantile(followup, 0.75), assessments_median = median(assessments), assessments_q1 = quantile(assessments,
        0.25), assessments_q3 = quantile(assessments, 0.75), affective_mean = mean(affective), affective_sd = sd(affective),
        functional_mean = mean(functional), functional_sd = sd(functional), .groups = "drop") %>% left_join(counts,
        by = "cohort")
    data.table::fwrite(counts, file.path(dirname(config$longitudinal), "repeated_assessment_counts.csv"))
    data.table::fwrite(profile, file.path(dirname(config$longitudinal), "repeated_assessment_profile.csv"))
})
