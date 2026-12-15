if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    if (.Platform$OS.type == "windows")
        invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
    suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(haven)
    })
    clinical_dir <- file.path(config$result_root, "mortality_clinical")
    paths <- c(clinical_dir = file.path(clinical_dir, "audited_current_clinical_input.rds"), long = config$longitudinal,
        dates = config$study_inputs[["dates"]], direct = config$study_inputs[["proxy"]], overlay = config$overlay,
        mort = config$study_inputs[["endpoint"]], charls_mort = config$study_inputs[["charls_endpoint"]],
        charls_clinical = config$raw_files[["CHARLS"]])
    stopifnot(all(file.exists(paths)))
    out <- file.path(config$result_root, "activity_landmarks")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    write <- function(x, nm) fwrite(x, file.path(out, nm), na = "")
    md5_initial <- unname(tools::md5sum(paths))
    write(data.frame(input = names(paths), path = unname(paths), md5 = md5_initial), "00_input_lineage.csv")
    normid <- function(x) {
        x <- toupper(gsub("\\s+", "", trimws(as.character(x))))
        x <- sub("\\.0+$", "", x)
        j <- !is.na(x) & grepl("^[0-9]+$", x)
        x[j] <- sub("^0+", "", x[j])
        x
    }
    d <- as.data.table(readRDS(paths[["clinical_dir"]]))
    setorder(d, cohort, subject_id, interval_start_date, wave)
    d[, `:=`(id, normid(id_norm))]
    stopifnot(!anyDuplicated(d[, .(cohort, subject_id, wave)]))
    ref <- d[interval_start_age >= 50, .SD[1], by = .(cohort, subject_id)][interval_start_age < 65]
    cuts <- ref[, .(X_p25 = as.numeric(quantile(X_F, 0.25)), X_p50 = as.numeric(quantile(X_F, 0.5)),
        X_p75 = as.numeric(quantile(X_F, 0.75))), by = cohort]
    write(cuts, "01_current_reference_cutpoints.csv")
    dates <- fread(paths[["dates"]], colClasses = c(id_norm = "character"))
    dates <- dates[!is.na(interview_year_raw) & interview_month_raw %in% 1:12, .(cohort, id = normid(id_norm),
        wave, visit_date = as.Date(sprintf("%04d-%02d-15", as.integer(interview_year_raw), as.integer(interview_month_raw))))]
    stopifnot(!anyDuplicated(dates[, .(cohort, id, wave)]))
    cal <- dates[, .(median_date = as.Date(round(median(as.numeric(visit_date))), origin = "1970-01-01")),
        by = .(cohort, wave)]
    setorder(cal, cohort, wave)
    cal[, `:=`(next_wave = shift(wave, type = "lead"), scheduled_next = shift(median_date, type = "lead")),
        by = cohort]
    cal[, `:=`(planned_gap_months, (as.integer(format(scheduled_next, "%Y")) - as.integer(format(median_date,
        "%Y"))) * 12L + as.integer(format(scheduled_next, "%m")) - as.integer(format(median_date, "%m")))]
    cal[, `:=`(pair_ok, !is.na(next_wave) & planned_gap_months >= 12 & planned_gap_months <= 36 & !(cohort ==
        "SHARE" & wave %in% c(6, 7)))]
    cal <- merge(cal, dates[, .(cohort, wave_end = max(visit_date)), by = .(cohort, wave)][, .(cohort,
        next_wave = wave, wave_end)], by = c("cohort", "next_wave"), all.x = TRUE)
    write(cal, "01_wave_calendar.csv")
    direct <- fread(paths[["direct"]], colClasses = c(id_norm = "character"))[, .(cohort, id = normid(id_norm),
        wave, proxy_status)]
    overlay <- as.data.table(readRDS(paths[["overlay"]]))
    overlay[, `:=`(id, normid(id))]
    stopifnot(!anyDuplicated(overlay[, .(cohort, id, wave)]))
    v <- merge(merge(dates, direct, by = c("cohort", "id", "wave"), all.x = TRUE), overlay, by = c("cohort",
        "id", "wave"), all.x = TRUE)
    v[, `:=`(complete5, selfcare5_n_observed == 5 & selfcare5_any %in% 0:1)]
    v[, `:=`(eligible_current5, proxy_status %in% "direct" & complete5 & selfcare5_any == 0)]
    setorder(v, cohort, id, visit_date, wave)
    v[, `:=`(prior_visits5 = seq_len(.N) - 1L, prior_incomplete5 = shift(cumsum(!complete5 | is.na(complete5)),
        fill = 0L), prior_positive5 = shift(cumsum(complete5 %in% TRUE & selfcare5_any == 1), fill = 0L)),
        by = .(cohort, id)]
    v[, `:=`(all_prior5_free, prior_visits5 >= 1 & prior_incomplete5 == 0 & prior_positive5 == 0)]
    base <- merge(d[interval_start_age >= 50 & interval_start_age < 65], cuts, by = "cohort")
    base <- base[X_F >= X_p25 - 1e-08 & X_F <= X_p75 + 1e-08]
    base <- merge(base, cal[pair_ok == TRUE], by = c("cohort", "wave"))
    base <- merge(base, v[, .(cohort, id, wave, baseline_date = visit_date, eligible_current5, all_prior5_free,
        prior_visits5, prior_incomplete5, prior_positive5)], by = c("cohort", "id", "wave"))
    base <- base[eligible_current5 %in% TRUE & as.Date(interval_start_date) == baseline_date & all_prior5_free %in%
        TRUE]
    setorder(base, cohort, subject_id, baseline_date, wave)
    base <- base[, .SD[1], by = .(cohort, subject_id)]
    stopifnot(!anyDuplicated(base[, .(cohort, subject_id)]))
    nextv <- v[, .(cohort, id, next_wave = wave, next_date = visit_date, next_direct = proxy_status %in%
        "direct", next_complete5 = complete5, next_y = selfcare5_any)]
    base <- merge(base, nextv, by = c("cohort", "id", "next_wave"), all.x = TRUE)
    base[, `:=`(observed, !is.na(next_date) & next_direct %in% TRUE & next_complete5 %in% TRUE & next_date >
        baseline_date)]
    base[, `:=`(y, ifelse(observed, as.integer(next_y == 1), NA_integer_))]
    base[, `:=`(age = interval_start_age, year_c = as.integer(format(baseline_date, "%Y")) - 2010, gap_planned = planned_gap_months / 12)]
    long <- as.data.table(readRDS(paths[["long"]]))
    long <- long[, .(cohort = as.character(cohort), subject_id = as.character(subject_id), id = normid(id),
        wave = as.numeric(wave), A = as.numeric(adl_count), I = as.numeric(iadl_count), S = as.numeric(self_rated_health),
        joint = is.finite(affective_harmonized_v1) & is.finite(functional_harmonized_v1))]
    history_dates <- fread(paths[["dates"]], colClasses = c(id_norm = "character"))
    history_dates <- history_dates[is.finite(interview_year_raw) & interview_year_raw >= 1900 & interview_year_raw <=
        2100, .(cohort, id = normid(id_norm), wave, visit_date = as.Date(sprintf("%04d-%02d-15", as.integer(interview_year_raw),
        ifelse(interview_month_raw %in% 1:12, as.integer(interview_month_raw), 7L))))]
    endpoint_keys <- rbindlist(list(as.data.table(readRDS(paths[["mort"]]))[cohort != "CHARLS"], as.data.table(readRDS(paths[["charls_mort"]]))),
        fill = TRUE)
    endpoint_keys <- endpoint_keys[, .(cohort, subject_id, primary_eligible, exit_date = as.Date(primary_exit_date),
        baseline_age_direct, baseline_date_direct, sex_baseline, education_baseline)]
    long <- merge(merge(merge(long, history_dates, by = c("cohort", "id", "wave")), direct, by = c("cohort",
        "id", "wave"), all.x = TRUE), endpoint_keys, by = c("cohort", "subject_id"))
    long[cohort == "CHARLS" & wave == 1, `:=`(proxy_status, "direct")]
    long <- long[joint & primary_eligible %in% TRUE & proxy_status %in% "direct" & !is.na(visit_date) &
        visit_date < exit_date & is.finite(baseline_age_direct) & !is.na(baseline_date_direct) & is.finite(sex_baseline) &
        is.finite(education_baseline)]
    setorder(long, cohort, subject_id, visit_date, wave)
    for (nm in c("A", "I", "S")) {
        long[, `:=`((paste0("prior_missing_", nm)), shift(cumsum(!is.finite(get(nm))), fill = 0L)), by = .(cohort,
            subject_id)]
        long[, `:=`((paste0("H_", nm)), shift(cumsum(fifelse(is.finite(get(nm)), get(nm), 0)), fill = 0) / pmax(seq_len(.N) -
            1L, 1L)), by = .(cohort, subject_id)]
        long[get(paste0("prior_missing_", nm)) > 0, `:=`(paste0("H_", nm), NA_real_)]
    }
    long[, `:=`(n_history_check, seq_len(.N) - 1L), by = .(cohort, subject_id)]
    base <- merge(base, long[, .(cohort, subject_id, wave, H_ADL = H_A, H_IADL = H_I, H_SRH = H_S, n_history_check)],
        by = c("cohort", "subject_id", "wave"), all.x = TRUE)
    stopifnot(all(base$prior_n == base$n_history_check))
    base[, `:=`(component_complete, is.finite(adl_count) & is.finite(iadl_count) & is.finite(srh))]
    base[, `:=`(history_complete, is.finite(H_ADL) & is.finite(H_IADL) & is.finite(H_SRH))]
    cp <- paths[["charls_clinical"]]
    head <- haven::read_dta(cp, n_max = 0)
    idfield <- intersect(c("ID", "id"), names(head))[1]
    stopifnot(!is.na(idfield))
    waves <- sort(unique(base[cohort == "CHARLS", wave]))
    suffix <- c(hypertension = "hibpe", diabetes = "diabe", stroke = "stroke", current_smoking = "smoken")
    fm <- CJ(wave = waves, covariate = names(suffix))
    fm[, `:=`(field, paste0("r", wave, suffix[covariate]))]
    fm[, `:=`(available = field %in% names(head), source_file = cp)]
    fm[, `:=`(label, vapply(field, function(nm) if (nm %in% names(head))
        as.character(attr(head[[nm]], "label"))
    else "", character(1)))]
    write(fm, "01_CHARLS_clinical_fields.csv")
    raw <- haven::read_dta(cp, col_select = all_of(unique(c(idfield, fm[available == TRUE, field]))))
    cid <- normid(raw[[idfield]])
    stopifnot(!anyDuplicated(cid[!is.na(cid)]))
    clinical <- rbindlist(lapply(waves, function(w) {
        z <- data.table(id = cid, wave = w)
        for (nm in names(suffix)) {
            field <- paste0("r", w, suffix[[nm]])
            val <- if (field %in% names(raw))
                as.numeric(raw[[field]])
            else rep(NA_real_, nrow(raw))
            val[!val %in% c(0, 1)] <- NA_real_
            z[[nm]] <- val
        }
        z
    }))
    bi <- base[cohort == "CHARLS", .(id, wave)]
    cl <- merge(bi, clinical, by = c("id", "wave"), all.x = TRUE, sort = FALSE)
    setkey(cl, id, wave)
    for (nm in names(suffix)) base[cohort == "CHARLS", `:=`((nm), cl[.SD, on = .(id, wave), get(nm)]),
        .SDcols = c("id", "wave")]
    base[, `:=`(clinical_complete4, rowSums(is.finite(as.matrix(.SD))) == 4), .SDcols = names(suffix)]
    mcols <- c("cohort", "subject_id", "primary_event", "death_observed", "death_year", "death_month",
        "death_date_midmonth", "primary_exit_date", "event_conflict", "last_any_date")
    m <- rbindlist(list(as.data.table(readRDS(paths[["mort"]]))[cohort != "CHARLS", ..mcols], as.data.table(readRDS(paths[["charls_mort"]]))[,
        ..mcols]))
    stopifnot(!anyDuplicated(m[, .(cohort, subject_id)]))
    m[, `:=`(death_known, death_observed %in% TRUE & is.finite(death_year))]
    m[, `:=`(death_first, as.Date(ifelse(death_known, sprintf("%04d-%02d-01", as.integer(death_year),
        ifelse(death_month %in% 1:12, as.integer(death_month), 1)), NA_character_)))]
    m[, `:=`(death_last, as.Date(ifelse(death_known, sprintf("%04d-%02d-01", as.integer(death_year) +
        ifelse(!death_month %in% 1:12 | death_month == 12, 1, 0), ifelse(death_month %in% 1:11, as.integer(death_month) +
        1, 1)), NA_character_)) - 1L)]
    base <- merge(base, m, by = c("cohort", "subject_id"), all.x = TRUE)
    contacts <- v[proxy_status %in% "direct", .(last_dated_contact = max(visit_date)), by = .(cohort,
        id)]
    base <- merge(base, contacts, by = c("cohort", "id"), all.x = TRUE)
    base[, `:=`(last_alive, last_dated_contact)]
    base[, `:=`(assessment_cutoff, as.Date(ifelse(!is.na(next_date), as.numeric(next_date), as.numeric(scheduled_next)),
        origin = "1970-01-01"))]
    base[, `:=`(death_before_assessment, death_known %in% TRUE & death_first > baseline_date & death_last <
        assessment_cutoff)]
    base[, `:=`(alive_to_assessment, last_alive >= assessment_cutoff | (death_known %in% TRUE & death_first >
        assessment_cutoff))]
    base[, `:=`(death_overlap_assessment, death_known %in% TRUE & death_first <= assessment_cutoff &
        death_last >= assessment_cutoff)]
    base[, `:=`(timing_conflict, event_conflict %in% TRUE | (observed & death_known %in% TRUE & death_last <
        next_date))]
    base[, `:=`(vital_state, fcase(timing_conflict, "timing_conflict", death_before_assessment, "death_before_assessment",
        observed, "observed_alive", alive_to_assessment & !death_overlap_assessment, "alive_unobserved",
        default = "vital_status_unknown"))]
    base[, `:=`(survivor_confirmed, vital_state %in% c("observed_alive", "alive_unobserved"))]
    base[, `:=`(death_in_window, death_known %in% TRUE & death_first > baseline_date & death_last <=
        wave_end)]
    base[, `:=`(death_overlap_window, death_known %in% TRUE & death_first <= wave_end & death_last >=
        wave_end)]
    base[, `:=`(alive_to_window, last_alive >= wave_end | (death_known %in% TRUE & death_first > wave_end))]
    base[, `:=`(composite_y, fcase(!timing_conflict & death_in_window, 1L, !timing_conflict & observed &
        y == 1, 1L, !timing_conflict & observed & y == 0 & alive_to_window & !death_overlap_window, 0L,
        default = NA_integer_))]
    base[, `:=`(current_profile, paste(adl_count, iadl_count, srh, sep = ":"))]
    hist_sample <- base[observed & !timing_conflict & component_complete & history_complete & all_components_through_current]
    write(rbindlist(lapply(c("H_ADL", "H_IADL", "H_SRH"), function(nm) hist_sample[, .(history = nm,
        n = .N, events = sum(y), zero = sum(get(nm) == 0), positive = sum(get(nm) > 0), positive_events = sum(y[get(nm) >
            0]), n_distinct = uniqueN(get(nm)), maximum = max(get(nm))), by = cohort])), "01_sparse_history_cells.csv")
    write(base[observed & !timing_conflict & component_complete & clinical_complete4, .(n = .N, events = sum(y),
        prior_once = sum(prior_n == 1), prior_multiple = sum(prior_n >= 2), events_prior_multiple = sum(y[prior_n >=
            2])), by = cohort], "01_clinical_sample_history_depth.csv")
    write(base[, .(eligible = .N, observed = sum(observed), events = sum(y == 1, na.rm = TRUE), native_ADL_positive = sum(adl_count >
        0, na.rm = TRUE), native_ADL_missing = sum(!is.finite(adl_count)), complete_components = sum(component_complete),
        complete_histories = sum(history_complete), clinical_complete = sum(clinical_complete4), composite_known = sum(!is.na(composite_y)),
        composite_events = sum(composite_y == 1, na.rm = TRUE)), by = cohort], "01_risk_set_flow.csv")
    write(base[, .N, by = .(cohort, vital_state)], "01_vital_observation_states.csv")
    write(base[, .(H_ADL_sd = sd(H_ADL, na.rm = TRUE), H_IADL_sd = sd(H_IADL, na.rm = TRUE), H_SRH_sd = sd(H_SRH,
        na.rm = TRUE), prior_once = sum(prior_n == 1), prior_multiple = sum(prior_n >= 2)), by = cohort],
        "01_history_variation.csv")
    saveRDS(base, file.path(out, "activity_landmarks.rds"))
    stopifnot(identical(md5_initial, unname(tools::md5sum(paths))))
    saveRDS(list(paths = paths, md5 = md5_initial, clinical_dir = clinical_dir), file.path(out, "input_manifest.rds"))
    writeLines("Completed.", file.path(out, "ACTIVITY_LANDMARKS_COMPLETE.txt"))
})
