if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1], "")
    project_dir <- normalizePath(file.path(dirname(tail(source_files[nzchar(source_files)], 1)), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    suppressPackageStartupMessages({library(data.table); library(haven)})
    files <- c(config$mortality_files, config$elsa_eol_files, config$raw_files[c("MHAS", "SHARE", "CHARLS")])
    if (any(!file.exists(files))) stop("Missing source files:\n", paste(files[!file.exists(files)], collapse = "\n"))
    out <- file.path(config$result_root, "mortality_inputs")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    normalize_id <- function(x) {
        y <- toupper(gsub("\\s+", "", trimws(as.character(x))))
        y <- sub("\\.0+$", "", y)
        i <- !is.na(y) & grepl("^[0-9]+$", y)
        y[i] <- sub("^0+", "", y[i])
        y[y %in% c("", "NA", "NAN")] <- NA_character_
        y
    }
    field_log <- list()
    extract <- function(path, cohort, capture, priority, family = "death", year_only = FALSE) {
        h <- haven::read_dta(path, n_max = 0)
        nm <- tolower(names(h))
        lab <- tolower(vapply(h, function(x) paste(attr(x, "label"), collapse = " "), ""))
        id <- names(h)[match(c(if (cohort == "HRS") "hhidpn", if (cohort == "MHAS") "rahhidnp",
            if (cohort == "SHARE") "mergeid", if (cohort == "ELSA") "idauniq", if (cohort == "CHARLS") "id"), nm)]
        id <- id[!is.na(id)]
        tracker <- cohort == "HRS" && !length(id)
        if (tracker) id <- names(h)[match(c("hhid", "pn"), nm)]
        if (!length(id) || anyNA(id)) stop("Participant ID fields not found: ", basename(path))
        year_names <- if (family == "gateway") nm == "radyear" else if (cohort == "HRS")
            grepl("^(knexit|knownexit|knowndeceased|ndi).*(yr|year)$", nm) else
            grepl("(^|_)(death|died|dod|decease).*(year|yr)$|^(radyear|deathy|dody|dod_y)$", nm)
        year_labels <- grepl("year.*(death|died|deceased)|(death|died|deceased).*year", lab)
        if (cohort == "HRS") year_labels <- year_labels | (grepl("known|ndi|national death", lab) & grepl("year| yr", lab))
        exclude <- grepl("spouse|partner|mother|father|child|sister|brother|parent|grand|imput|flag|accuracy|reliab|birth|born|before|interview|expect", lab)
        yy <- which((year_names | (family != "gateway" & year_labels)) & !exclude)
        month_names <- if (family == "gateway") nm == "radmonth" else
            grepl("(death|died|dod|decease|knexit|knownexit|ndi).*(month|mo|mon)$|^(radmonth|deathm|dodm|dod_m)$", nm)
        month_labels <- grepl("month.*(death|died|deceased)|(death|died|deceased).*month", lab)
        if (cohort == "HRS") month_labels <- month_labels | (grepl("known|ndi|national death", lab) & grepl("month", lab))
        mm <- which((month_names | (family != "gateway" & month_labels)) & !exclude)
        if (!length(yy)) stop("Death-year field not found: ", basename(path))
        stem <- function(x) gsub("[^a-z0-9]", "", sub("(year|month|yr|mon|mo|y|m)$", "", x))
        pairs <- lapply(yy, function(y) {
            m <- if (year_only) integer() else mm[stem(nm[mm]) == stem(nm[y])]
            if (!length(m) && !year_only && length(mm) == 1L && length(yy) == 1L) m <- mm
            if (length(m) > 1L) stop("Multiple death-month fields for ", names(h)[y], " in ", basename(path))
            list(year = names(h)[y], month = if (length(m)) names(h)[m] else NA_character_)
        })
        keep <- unique(c(id, unlist(lapply(pairs, unlist), use.names = FALSE)))
        d <- haven::read_dta(path, col_select = tidyselect::all_of(keep[!is.na(keep)]))
        key <- if (tracker) {
            hh <- normalize_id(d[[id[1]]]); pn <- suppressWarnings(as.integer(d[[id[2]]]))
            ifelse(!is.na(hh) & !is.na(pn), paste0(hh, sprintf("%03d", pn)), NA_character_)
        } else normalize_id(d[[id[1]]])
        rbindlist(lapply(pairs, function(p) {
            field_log[[length(field_log) + 1L]] <<- data.table(cohort = cohort, source_file = path,
                id_field = paste(id, collapse = "+"), year_field = p$year, month_field = p$month)
            y <- suppressWarnings(as.numeric(d[[p$year]]))
            m <- if (is.na(p$month)) rep(NA_real_, nrow(d)) else suppressWarnings(as.numeric(d[[p$month]]))
            y[!is.finite(y) | y < 1900 | y > 2100 | y != floor(y)] <- NA_real_
            m[!m %in% 1:12] <- NA_real_
            data.table(cohort = cohort, id_norm = normalize_id(key), death_year = y, death_month = m,
                death_capture = capture, source_priority = priority, source_file = path,
                year_field = p$year, month_field = p$month)[!is.na(id_norm) & is.finite(death_year)]
        }))
    }
    parts <- list(
        extract(config$mortality_files[["HRS_tracker"]], "HRS", "HRS_tracker_known_exit_NDI", 3),
        extract(config$raw_files[["MHAS"]], "MHAS", "MHAS_harmonized_radyear", 3, "gateway"),
        extract(config$raw_files[["SHARE"]], "SHARE", "SHARE_harmonized_radyear", 3, "gateway"),
        extract(config$mortality_files[["SHARE_EOL"]], "SHARE", "SHARE_proxy_EOL", 1),
        extract(config$raw_files[["CHARLS"]], "CHARLS", "CHARLS_harmonized_radyear", 3, "gateway"),
        extract(config$mortality_files[["CHARLS_exit2013"]], "CHARLS", "CHARLS_exit_2013", 1),
        extract(config$mortality_files[["CHARLS_exit2020"]], "CHARLS", "CHARLS_exit_2020", 1))
    for (path in config$elsa_eol_files) parts[[length(parts) + 1L]] <- extract(path, "ELSA", "ELSA_proxy_EOL", 1, year_only = TRUE)
    deaths <- unique(rbindlist(parts))
    setorder(deaths, cohort, id_norm, source_priority, death_year, death_month)
    saveRDS(deaths, file.path(out, "death_sources.rds"))
    fwrite(rbindlist(field_log), file.path(out, "death_source_fields.csv"), bom = TRUE)
    fwrite(deaths[, .(source_records = .N, participants = uniqueN(id_norm)), by = .(cohort, death_capture, source_file)],
        file.path(out, "death_source_counts.csv"), bom = TRUE)
})
