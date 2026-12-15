local({
    if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]]))
        invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
    frames <- sys.frames()
    files <- vapply(frames, function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    files <- files[nzchar(files)]
    script_path <- if (length(files))
        tail(files, 1)
    else sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
    project_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
    old_options <- options(stringsAsFactors = FALSE, warn = 1)
    on.exit(options(old_options), add = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
    required <- c("data.table", "dplyr", "haven", "purrr", "readr", "tidyr", "tidyselect", "tibble",
        "survival", "lavaan")
    missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing))
        stop("Install packages: ", paste(missing, collapse = ", "))
    build_visits <- any(!file.exists(config$study_inputs[c("dates", "proxy")]))
    build_mortality <- any(!file.exists(config$study_inputs[c("endpoint", "charls_endpoint")]))
    source_inputs <- c(config$raw_files, if (build_visits) config$charls_proxy_files,
        if (build_mortality) c(config$mortality_files, config$elsa_eol_files))
    missing_inputs <- source_inputs[!file.exists(source_inputs)]
    if (length(missing_inputs))
        stop("Missing input files:\n", paste(missing_inputs, collapse = "\n"))
    if (build_visits)
        sys.source(file.path(project_dir, "scripts/Inputs/01_visit_dates_and_status.R"), envir = new.env(parent = environment()))
    scripts <- c("scripts/Prepare/01_read_cohorts.R", "scripts/Prepare/02_scores.R", "scripts/Prepare/03_longitudinal_records.R",
        if (build_mortality) c("scripts/Inputs/02_death_sources.R", "scripts/Inputs/03_mortality_endpoints.R"),
        "scripts/Prepare/04_measurement_invariance.R", "scripts/Activity/01_five_task_records.R", "scripts/Mortality/01_dynamic_records.R",
        "scripts/Mortality/02_dynamic_models.R", "scripts/Mortality/03_current_score_and_timing.R", "scripts/Mortality/04_history_components.R",
        "scripts/Mortality/05_current_components_and_clinical.R", "scripts/Mortality/06_recent_and_earlier_records.R",
        "scripts/Mortality/07_conditional_absolute_risk.R", "scripts/Mortality/08_prediction_landmarks.R",
        "scripts/Mortality/09_discrimination.R", "scripts/Activity/02_landmarks.R", "scripts/Activity/03_conditional_risks_and_components.R",
        "scripts/Activity/04_followup_and_mobility.R", "scripts/Activity/05_mobility_adjusted_risks.R")
    for (script in scripts) {
        message(basename(script))
        sys.source(file.path(project_dir, script), envir = new.env(parent = environment()), keep.source = FALSE)
    }
})
