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
    if (any(!file.exists(config$study_inputs[c("dates", "proxy", "endpoint", "charls_endpoint")])))
        sys.source(file.path(project_dir, "run_build_mortality_inputs.R"), envir = new.env(parent = environment()))
    scripts <- c("scripts/Mortality/01_dynamic_records.R", "scripts/Mortality/02_dynamic_models.R", "scripts/Mortality/03_current_score_and_timing.R",
        "scripts/Mortality/04_history_components.R", "scripts/Mortality/05_current_components_and_clinical.R",
        "scripts/Mortality/06_recent_and_earlier_records.R", "scripts/Mortality/07_conditional_absolute_risk.R",
        "scripts/Mortality/08_prediction_landmarks.R", "scripts/Mortality/09_discrimination.R")
    for (script in scripts) {
        message(basename(script))
        sys.source(file.path(project_dir, script), envir = new.env(parent = environment()), keep.source = FALSE)
    }
})
