local({
    if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]]))
        invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
    files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1], "")
    files <- files[nzchar(files)]
    script_path <- if (length(files)) tail(files, 1) else sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
    project_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
    sys.source(file.path(project_dir, "scripts/Inputs/01_visit_dates_and_status.R"), envir = environment())
})
