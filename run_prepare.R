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
    scripts <- c("scripts/Prepare/01_read_cohorts.R", "scripts/Prepare/02_scores.R", "scripts/Prepare/03_longitudinal_records.R",
        "scripts/Prepare/04_measurement_invariance.R", "scripts/Activity/01_five_task_records.R")
    for (script in scripts) {
        message(basename(script))
        sys.source(file.path(project_dir, script), envir = new.env(parent = environment()), keep.source = FALSE)
    }
})
