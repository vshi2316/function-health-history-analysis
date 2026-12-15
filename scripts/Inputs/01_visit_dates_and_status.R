if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    required <- c("data.table", "haven", "tidyselect")
    missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Install packages: ", paste(missing, collapse = ", "))
    suppressPackageStartupMessages(library(data.table))
    paths <- c(config$raw_files[c("HRS", "MHAS", "SHARE", "SHARE_easy", "ELSA", "CHARLS")],
        config$charls_proxy_files)
    if (any(!file.exists(paths))) stop("Missing source files: ", paste(paths[!file.exists(paths)], collapse = ", "))
    out <- file.path(config$result_root, "visit_inputs")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    waves <- list(HRS = 2:15, MHAS = 1:6, SHARE = c(1, 2, 4:9), ELSA = 1:10, CHARLS = 1:4)
    ids <- c(HRS = "hhidpn", MHAS = "rahhidnp", SHARE = "mergeid", ELSA = "idauniq", CHARLS = "ID")
    normal_id <- function(x) {
        x <- toupper(gsub("\\s+", "", as.character(x)))
        x <- sub("\\.0+$", "", x)
        numeric <- !is.na(x) & grepl("^[0-9]+$", x)
        x[numeric] <- sub("^0+", "", x[numeric])
        x[x %in% c("", "NA", "NaN", "-1", "-8", "-9")] <- NA_character_
        x
    }
    read_fields <- function(path, fields) {
        as.data.table(haven::read_dta(path, col_select = tidyselect::all_of(unique(fields))))
    }
    canonical <- function(x, kind) {
        x <- copy(x)
        x[, `:=`(cohort = as.character(cohort), id_norm = normal_id(id_norm), wave = as.numeric(wave))]
        if (kind == "dates") {
            x[, `:=`(interview_year_raw = as.numeric(interview_year_raw),
                interview_month_raw = as.numeric(interview_month_raw))]
            x[!interview_year_raw %between% c(1900, 2100), interview_year_raw := NA_real_]
            x[!interview_month_raw %in% 1:12, interview_month_raw := NA_real_]
            x <- x[is.finite(interview_year_raw)]
            conflicts <- x[, .(years = uniqueN(interview_year_raw, na.rm = TRUE),
                months = uniqueN(interview_month_raw, na.rm = TRUE)), by = .(cohort, id_norm, wave)]
            if (any(conflicts$years > 1L | conflicts$months > 1L)) stop("Conflicting interview dates.")
            first_valid <- function(z) if (any(is.finite(z))) z[is.finite(z)][1] else NA_real_
            x <- x[, .(interview_year_raw = first_valid(interview_year_raw),
                interview_month_raw = first_valid(interview_month_raw)), by = .(cohort, id_norm, wave)]
        } else {
            x[, proxy_status := as.character(proxy_status)]
            if (any(!x$proxy_status %in% c("direct", "proxy_or_exit", "unknown")))
                stop("Unrecognized interview status.")
            x <- x[, .(proxy_status = if (any(proxy_status == "proxy_or_exit")) "proxy_or_exit" else
                if (any(proxy_status == "direct")) "direct" else "unknown"), by = .(cohort, id_norm, wave)]
        }
        setorder(x, cohort, id_norm, wave)
        x
    }
    store_input <- function(x, kind, path) {
        x <- canonical(x, kind)
        fwrite(x, file.path(out, basename(path)), bom = TRUE, na = "")
        if (file.exists(path)) {
            reference <- canonical(fread(path, select = names(x), colClasses = c(id_norm = "character")), kind)
            added <- fsetdiff(x, reference)
            removed <- fsetdiff(reference, x)
            audit <- data.table(input = basename(path), rebuilt_rows = nrow(x), reference_rows = nrow(reference),
                rebuilt_only_rows = nrow(added), reference_only_rows = nrow(removed), action = "compared_existing")
            fwrite(audit, file.path(out, paste0(kind, "_comparison.csv")), bom = TRUE)
            if (nrow(added) || nrow(removed)) stop("Rebuilt input differs from existing input: ", basename(path),
                ". Comparison saved in ", out)
        } else {
            dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
            fwrite(x, path, bom = TRUE, na = "")
            audit <- data.table(input = basename(path), rebuilt_rows = nrow(x), reference_rows = NA_integer_,
                rebuilt_only_rows = NA_integer_, reference_only_rows = NA_integer_, action = "created_missing")
            fwrite(audit, file.path(out, paste0(kind, "_comparison.csv")), bom = TRUE)
        }
        message(basename(path), ": ", nrow(x), " unique cohort-ID-wave records")
        invisible(x)
    }
    date_parts <- list()
    for (co in names(waves)) {
        source <- config$raw_files[[if (co == "SHARE") "SHARE_easy" else co]]
        id <- ids[[co]]
        if (co == "SHARE") {
            x <- read_fields(source, c(id, "wave", "int_year", "int_month"))
            date_parts[[co]] <- x[as.numeric(wave) %in% waves[[co]], .(cohort = co, id_norm = normal_id(get(id)),
                wave = as.numeric(wave), interview_year_raw = as.numeric(int_year), interview_month_raw = as.numeric(int_month))]
        } else {
            year_suffix <- if (co == "HRS") "iwendy" else "iwy"
            month_suffix <- if (co == "HRS") "iwendm" else "iwm"
            x <- read_fields(source, c(id, paste0("r", waves[[co]], year_suffix), paste0("r", waves[[co]], month_suffix)))
            date_parts[[co]] <- rbindlist(lapply(waves[[co]], function(w) {
                data.table(cohort = co, id_norm = normal_id(x[[id]]), wave = as.numeric(w),
                    interview_year_raw = as.numeric(x[[paste0("r", w, year_suffix)]]),
                    interview_month_raw = as.numeric(x[[paste0("r", w, month_suffix)]]))
            }))
        }
    }
    date_records <- store_input(rbindlist(date_parts), "dates", config$study_inputs[["dates"]])
    proxy_parts <- list()
    for (co in c("HRS", "MHAS", "SHARE", "ELSA")) {
        source <- config$raw_files[[co]]
        fields <- paste0("r", waves[[co]], "proxy")
        if (co == "HRS") fields <- c(fields, paste0("r", waves[[co]], "pexit"))
        x <- read_fields(source, c(ids[[co]], fields))
        proxy_parts[[co]] <- rbindlist(lapply(waves[[co]], function(w) {
            a <- as.numeric(x[[paste0("r", w, "proxy")]])
            b <- if (co == "HRS") as.numeric(x[[paste0("r", w, "pexit")]]) else rep(NA_real_, nrow(x))
            a[a < 0] <- NA_real_
            b[b < 0] <- NA_real_
            data.table(cohort = co, id_norm = normal_id(x[[ids[[co]]]]), wave = as.numeric(w),
                proxy_status = fifelse((!is.na(a) & a > 0) | (!is.na(b) & b > 0), "proxy_or_exit",
                    fifelse(!is.na(a) | !is.na(b), "direct", "unknown")))
        }))
    }
    for (w in names(config$charls_proxy_files)) {
        source <- config$charls_proxy_files[[w]]
        header <- haven::read_dta(source, n_max = 0)
        labels <- vapply(header, function(z) {
            label <- attr(z, "label")
            if (is.null(label)) "" else as.character(label)
        }, "")
        reason <- names(header)[grepl("reason.*proxy", labels, ignore.case = TRUE)]
        if (length(reason) != 1L) stop("Expected one CHARLS proxy-reason field in ", source)
        fields <- c("ID", reason, if ("proxy" %in% names(header)) "proxy")
        x <- read_fields(source, fields)
        a <- if ("proxy" %in% names(x)) as.numeric(x$proxy) else rep(NA_real_, nrow(x))
        b <- as.numeric(x[[reason]])
        a[a < 0] <- NA_real_
        b[b < 0] <- NA_real_
        proxy_parts[[paste0("CHARLS_", w)]] <- data.table(cohort = "CHARLS", id_norm = normal_id(x$ID),
            wave = as.numeric(w), proxy_status = fifelse((!is.na(a) & a > 0) | !is.na(b), "proxy_or_exit", "direct"))
    }
    proxy_records <- merge(rbindlist(proxy_parts), date_records[, .(cohort, id_norm, wave)],
        by = c("cohort", "id_norm", "wave"))
    store_input(proxy_records, "proxy", config$study_inputs[["proxy"]])
})
