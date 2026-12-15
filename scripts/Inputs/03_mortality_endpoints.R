if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1], "")
    project_dir <- normalizePath(file.path(dirname(tail(source_files[nzchar(source_files)], 1)), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    suppressPackageStartupMessages({library(data.table); library(haven)})
    out <- file.path(config$result_root, "mortality_inputs")
    paths <- c(config$longitudinal, config$study_inputs[c("dates", "proxy")],
        file.path(out, "death_sources.rds"), config$mortality_files[["CHARLS_wave1"]])
    if (any(!file.exists(paths))) stop("Missing input files:\n", paste(paths[!file.exists(paths)], collapse = "\n"))
    normalize_id <- function(x) {
        y <- toupper(gsub("\\s+", "", trimws(as.character(x))))
        y <- sub("\\.0+$", "", y)
        i <- !is.na(y) & grepl("^[0-9]+$", y)
        y[i] <- sub("^0+", "", y[i])
        y[y %in% c("", "NA", "NAN")] <- NA_character_
        y
    }
    month_date <- function(y, m) {
        ans <- rep(as.Date(NA), length(y))
        ok <- is.finite(y) & y >= 1900 & y <= 2100
        ans[ok] <- as.Date(sprintf("%04d-%02d-15", as.integer(y[ok]), ifelse(m[ok] %in% 1:12, as.integer(m[ok]), 7L)))
        ans
    }
    long <- as.data.table(readRDS(config$longitudinal))
    long[, `:=`(cohort = as.character(cohort), subject_id = as.character(subject_id), id_norm = normalize_id(id))]
    required <- c("cohort", "subject_id", "id", "wave", "age", "age_baseline", "sex_baseline", "education_baseline",
        "affective_harmonized_v1", "functional_harmonized_v1")
    if (!all(required %in% names(long))) stop("Longitudinal fields missing: ", paste(setdiff(required, names(long)), collapse = ", "))
    visits <- long[is.finite(affective_harmonized_v1) & is.finite(functional_harmonized_v1) &
        is.finite(age_baseline) & is.finite(sex_baseline) & is.finite(education_baseline),
        .(cohort, subject_id, id = as.character(id), id_norm, wave, age, sex_baseline, education_baseline)]
    if (anyDuplicated(visits[, .(cohort, subject_id, wave)])) stop("Duplicate participant-wave records.")
    dates <- fread(config$study_inputs[["dates"]], colClasses = c(id_norm = "character"))
    dates[, id_norm := normalize_id(id_norm)]
    dates[, interview_date := month_date(interview_year_raw, interview_month_raw)]
    status <- fread(config$study_inputs[["proxy"]], colClasses = c(id_norm = "character"))
    status[, id_norm := normalize_id(id_norm)]
    if (anyDuplicated(dates[, .(cohort, id_norm, wave)]) || anyDuplicated(status[, .(cohort, id_norm, wave)]))
        stop("Duplicate visit-date or interview-status keys.")
    visits <- merge(visits, dates[, .(cohort, id_norm, wave, interview_year_raw, interview_month_raw, interview_date)],
        by = c("cohort", "id_norm", "wave"), all.x = TRUE)
    visits <- merge(visits, status[, .(cohort, id_norm, wave, proxy_status)], by = c("cohort", "id_norm", "wave"), all.x = TRUE)
    w1 <- unique(visits[cohort == "CHARLS" & wave == 1, .(subject_id, id, id_norm)])
    if (nrow(w1)) {
        w1[, raw_id := normalize_id(paste0(substr(id, 1, 9), substring(id, 11)))]
        path <- config$mortality_files[["CHARLS_wave1"]]
        h <- haven::read_dta(path, n_max = 0)
        id_field <- names(h)[match("id", tolower(names(h)))]
        reason <- names(h)[vapply(h, function(x) grepl("reason.*proxy", paste(attr(x, "label"), collapse = " "), ignore.case = TRUE), logical(1))]
        proxy <- names(h)[tolower(names(h)) == "proxy"]
        if (is.na(id_field) || length(reason) != 1L || length(proxy) != 1L) stop("CHARLS wave-1 proxy fields not found.")
        raw <- as.data.table(haven::read_dta(path, col_select = tidyselect::all_of(c(id_field, proxy, reason))))
        raw[, raw_id := normalize_id(get(id_field))]
        if (anyDuplicated(w1$raw_id) || anyDuplicated(raw$raw_id)) stop("CHARLS wave-1 IDs are not one-to-one.")
        p <- as.numeric(raw[[proxy]])
        r <- as.numeric(raw[[reason]])
        raw[, proxy_status := fifelse((is.finite(p) & p > 0) | (is.finite(r) & r >= 0), "proxy_or_exit",
            fifelse(p %in% 0, "direct", "unknown"))]
        w1 <- merge(w1, raw[, .(raw_id, proxy_status)], by = "raw_id", all.x = TRUE)
        if (anyNA(w1$proxy_status) || any(w1$proxy_status != "direct")) stop("CHARLS wave-1 direct-interview mapping differs.")
        w1[, wave := 1]
        visits[w1, on = .(subject_id, wave), proxy_status := i.proxy_status]
        fwrite(w1, file.path(out, "charls_wave1_keys.csv"), bom = TRUE)
    }
    visits <- visits[!is.na(interview_date)]
    setorder(visits, cohort, subject_id, interview_date, wave)
    frame <- visits[, .(id_norm = first(id_norm), first_any_wave = first(wave), first_any_date = first(interview_date),
        last_any_wave = last(wave), last_any_date = last(interview_date), n_eligible_visits = .N), by = .(cohort, subject_id)]
    direct <- visits[proxy_status %in% "direct", .(baseline_wave_direct = first(wave), baseline_year_direct = first(interview_year_raw),
        baseline_month_direct = first(interview_month_raw), baseline_date_direct = first(interview_date),
        baseline_age_direct = first(age), sex_baseline = first(sex_baseline), education_baseline = first(education_baseline),
        first_direct_date = first(interview_date), last_direct_date = last(interview_date),
        last_direct_year = last(interview_year_raw), last_direct_month = last(interview_month_raw), direct_visits = .N), by = .(cohort, subject_id)]
    frame <- merge(frame, direct, by = c("cohort", "subject_id"), all.x = TRUE)
    keys <- unique(long[, .(cohort, id_norm, subject_id)])
    if (nrow(keys[, .N, by = .(cohort, id_norm)][N > 1L])) stop("Normalized ID maps to multiple participant keys.")
    sources <- as.data.table(readRDS(file.path(out, "death_sources.rds")))
    sources <- merge(sources, keys, by = c("cohort", "id_norm"), all.x = TRUE)
    if (nrow(w1)) {
        repair <- sources[cohort == "CHARLS" & is.na(subject_id)]
        repair[, subject_id := w1$subject_id[match(id_norm, w1$raw_id)]]
        sources <- rbindlist(list(sources[!(cohort == "CHARLS" & is.na(subject_id))], repair))
    }
    fwrite(sources[, .(source_rows = .N, mapped_rows = sum(!is.na(subject_id)), participants = uniqueN(subject_id, na.rm = TRUE)),
        by = .(cohort, death_capture)], file.path(out, "death_source_matching.csv"), bom = TRUE)
    sources <- merge(sources[!is.na(subject_id)], frame[, .(cohort, subject_id, last_direct_year, last_direct_month)],
        by = c("cohort", "subject_id"))
    sources[, compatible := is.finite(last_direct_year) & (death_year > last_direct_year |
        (death_year == last_direct_year & (!is.finite(death_month) | !is.finite(last_direct_month) | death_month >= last_direct_month)))]
    sources[, month_observed := death_month %in% 1:12]
    setorderv(sources, c("cohort", "subject_id", "compatible", "source_priority", "death_year", "month_observed", "death_month", "source_file"),
        c(1L, 1L, -1L, 1L, 1L, -1L, 1L, 1L), na.last = TRUE)
    selected <- sources[, .SD[1L], by = .(cohort, subject_id)]
    selected <- selected[, .(cohort, subject_id, death_year, death_month, death_capture, source_priority, source_file,
        selected_candidate_compatible = compatible)]
    frame <- merge(frame, selected, by = c("cohort", "subject_id"), all.x = TRUE)
    frame[, `:=`(death_observed = is.finite(death_year), has_explicit_direct = !is.na(first_direct_date),
        age_baseline = baseline_age_direct, death_date_midmonth = month_date(death_year, death_month))]
    frame[, `:=`(event_resolved_primary = death_observed & has_explicit_direct & (death_year > last_direct_year |
        (death_year == last_direct_year & death_month %in% 1:12 & last_direct_month %in% 1:12 & death_month > last_direct_month)),
        event_conflict = death_observed & has_explicit_direct & (death_year < last_direct_year |
        (death_year == last_direct_year & death_month %in% 1:12 & last_direct_month %in% 1:12 & death_month < last_direct_month)))]
    frame[, event_ambiguous := death_observed & has_explicit_direct & !event_resolved_primary & !event_conflict]
    frame[, `:=`(primary_event = event_resolved_primary,
        primary_exit_date = fifelse(event_resolved_primary, death_date_midmonth, fifelse(!death_observed, last_direct_date, as.Date(NA))))]
    frame[, `:=`(primary_followup_years = as.numeric(primary_exit_date - baseline_date_direct) / 365.25,
        primary_entry_age = baseline_age_direct)]
    frame[, primary_exit_age := primary_entry_age + primary_followup_years]
    frame[, primary_eligible := has_explicit_direct & !event_conflict & !event_ambiguous &
        is.finite(baseline_age_direct) & is.finite(sex_baseline) & is.finite(education_baseline) &
        is.finite(primary_followup_years) & primary_followup_years > 0]
    if (any(frame$primary_eligible & frame$death_observed & !frame$primary_event)) stop("Observed deaths coded as censored.")
    if (any(frame$primary_event & frame$primary_eligible & frame$primary_exit_date <= frame$last_direct_date))
        stop("Death does not follow the last direct interview.")
    setorder(frame, cohort, subject_id)
    dir.create(config$adjudicated_dir, recursive = TRUE, showWarnings = FALSE)
    outputs <- list(endpoint = frame[cohort != "CHARLS"], charls_endpoint = frame[cohort == "CHARLS"])
    compare <- c("cohort", "subject_id", "baseline_date_direct", "baseline_age_direct", "sex_baseline", "education_baseline",
        "last_any_date", "death_year", "death_month", "death_observed", "event_conflict", "primary_event", "primary_exit_date", "primary_eligible")
    for (name in names(outputs)) {
        target <- config$study_inputs[[name]]
        value <- outputs[[name]]
        saveRDS(value, file.path(out, basename(target)))
        if (file.exists(target)) {
            reference <- as.data.table(readRDS(target))[, ..compare]
            rebuilt <- value[, ..compare]
            if (nrow(fsetdiff(rebuilt, reference)) || nrow(fsetdiff(reference, rebuilt)))
                stop("Mortality input differs from existing file: ", target)
        }
    }
    for (name in names(outputs)) if (!file.exists(config$study_inputs[[name]]))
        saveRDS(outputs[[name]], config$study_inputs[[name]])
    fwrite(frame[, .(participants = .N, direct_interview = sum(has_explicit_direct), primary_eligible = sum(primary_eligible),
        primary_events = sum(primary_eligible & primary_event), ambiguous_deaths = sum(event_ambiguous), conflicting_deaths = sum(event_conflict)),
        by = cohort], file.path(out, "mortality_sample_counts.csv"), bom = TRUE)
})
