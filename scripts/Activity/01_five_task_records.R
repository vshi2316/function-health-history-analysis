if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
suppressPackageStartupMessages({
    library(data.table)
    library(haven)
})
project <- config$project_dir
out <- dirname(config$overlay)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dictionary <- fread(file.path(project, "config", "selfcare_items.csv"))
files <- config$raw_files[c("HRS", "ELSA", "SHARE", "CHARLS", "MHAS")]
id_fields <- list(HRS = "hhidpn", ELSA = "idauniqc", SHARE = "mergeid", CHARLS = "ID", MHAS = c("rahhidnp",
    "unhhidnp"))
overlays <- lapply(names(files), function(cohort_name) {
    metadata <- dictionary[cohort == cohort_name]
    header <- names(read_dta(files[[cohort_name]], n_max = 0))
    id_field <- intersect(id_fields[[cohort_name]], header)[1L]
    if (is.na(id_field))
        stop("Missing identifier in ", cohort_name)
    variables <- unique(metadata[status == "present", variable])
    if (length(setdiff(variables, header)))
        stop("Missing self-care items in ", cohort_name)
    raw <- read_dta(files[[cohort_name]], col_select = tidyselect::all_of(c(id_field, variables)))
    records <- lapply(sort(unique(metadata$wave)), function(w) {
        item_names <- metadata[wave == w, variable]
        if (length(item_names) != 5L)
            stop("Expected five self-care items per wave.")
        items <- vapply(item_names, function(v) {
            if (!v %in% names(raw))
                return(rep(NA_real_, nrow(raw)))
            x <- as.numeric(raw[[v]])
            x[!x %in% c(0, 1)] <- NA_real_
            x
        }, numeric(nrow(raw)))
        observed <- rowSums(!is.na(items))
        any_difficulty <- as.integer(rowSums(items == 1, na.rm = TRUE) > 0)
        any_difficulty[observed == 0L] <- NA_integer_
        data.table(cohort = cohort_name, id = as.character(raw[[id_field]]), wave = as.integer(w), selfcare5_any = any_difficulty,
            selfcare5_n_observed = observed)
    })
    rbindlist(records)
})
overlay <- rbindlist(overlays)
if (anyDuplicated(overlay[, .(cohort, id, wave)])) stop("Duplicate self-care participant-wave records.")
saveRDS(overlay, config$overlay)
