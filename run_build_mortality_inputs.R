local({
    if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]]))
        invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
    frames <- sys.frames()
    files <- vapply(frames, function(frame) if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1], "")
    files <- files[nzchar(files)]
    script_path <- if (length(files)) tail(files, 1) else sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
    project_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
    required <- c("data.table", "dplyr", "haven", "purrr", "tidyselect")
    missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Install packages: ", paste(missing, collapse = ", "))
    if (any(!file.exists(config$study_inputs[c("dates", "proxy")])))
        sys.source(file.path(project_dir, "scripts/Inputs/01_visit_dates_and_status.R"), envir = new.env(parent = environment()))
    if (!file.exists(config$longitudinal)) {
        for (script in c("01_read_cohorts.R", "02_scores.R", "03_longitudinal_records.R"))
            sys.source(file.path(project_dir, "scripts/Prepare", script), envir = new.env(parent = environment()))
    }
    for (script in c("02_death_sources.R", "03_mortality_endpoints.R"))
        sys.source(file.path(project_dir, "scripts/Inputs", script), envir = new.env(parent = environment()))
})
