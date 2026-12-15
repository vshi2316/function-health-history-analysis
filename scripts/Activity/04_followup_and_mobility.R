if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]]))
        invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
    needed <- c("data.table", "haven", "tidyselect")
    missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing))
        stop("Install packages first: ", paste(missing, collapse = ", "))
    suppressPackageStartupMessages(library(data.table))
    activity_dir <- file.path(config$result_root, "activity_landmarks")
    required <- file.path(activity_dir, c("activity_landmarks.rds", "input_manifest.rds", "01_wave_calendar.csv",
        "01_risk_set_flow.csv", "01_vital_observation_states.csv"))
    if (any(!file.exists(required)))
        stop("Missing activity landmark inputs: ", paste(required[!file.exists(required)], collapse = ", "))
    manifest <- readRDS(file.path(activity_dir, "input_manifest.rds"))
    if (any(!file.exists(manifest$paths)))
        stop("Missing activity landmark source files.")
    if (!identical(unname(tools::md5sum(manifest$paths)), manifest$md5))
        stop("Activity source checksums differ from the input manifest.")
    sources <- config$raw_files[c("HRS", "MHAS", "SHARE", "ELSA", "CHARLS")]
    if (any(!file.exists(sources)))
        stop("Missing mobility source files: ", paste(sources[!file.exists(sources)], collapse = ", "))
    inputs <- unique(c(required, unname(manifest$paths), unname(sources)))
    hashes_before <- unname(tools::md5sum(inputs))
    out <- file.path(config$result_root, "activity_followup_and_mobility")
    dir.create(out)
    write_csv <- function(x, name) fwrite(x, file.path(out, name), na = "")
    write_csv(data.table(path = inputs, md5 = hashes_before), "00_input_lineage.csv")
    normid <- function(x) {
        x <- toupper(gsub("\\s+", "", trimws(as.character(x))))
        x <- sub("\\.0+$", "", x)
        numeric_id <- !is.na(x) & grepl("^[0-9]+$", x)
        x[numeric_id] <- sub("^0+", "", x[numeric_id])
        x[x %in% c("", "NA", "NAN")] <- NA_character_
        x
    }
    qsafe <- function(x, p) {
        x <- x[is.finite(x)]
        if (length(x))
            as.numeric(quantile(x, p, names = FALSE))
        else NA_real_
    }
    b <- as.data.table(readRDS(file.path(activity_dir, "activity_landmarks.rds")))
    required_columns <- c("cohort", "subject_id", "id", "wave", "next_wave", "baseline_date", "scheduled_next",
        "observed", "y", "vital_state", "death_known", "death_first", "death_last", "last_alive", "event_conflict",
        "component_complete", "clinical_complete4", "H_F", "X_F")
    if (!all(required_columns %in% names(b)))
        stop("Unexpected activity landmark schema.")
    b[, `:=`(id, normid(id))]
    if (anyDuplicated(b[, .(cohort, id)]))
        stop("Landmark identifiers are not unique within cohort.")
    b[, `:=`(audit_row, .I)]
    for (nm in c("baseline_date", "scheduled_next", "death_first", "death_last", "last_alive")) set(b,
        j = nm, value = as.Date(b[[nm]]))
    cal <- fread(file.path(activity_dir, "01_wave_calendar.csv"))
    for (nm in c("median_date", "scheduled_next", "wave_end")) set(cal, j = nm, value = as.Date(cal[[nm]]))
    if (anyDuplicated(cal[, .(cohort, wave)]))
        stop("Duplicated calendar waves.")
    second <- cal[, .(cohort, next_wave = wave, second_wave = next_wave, scheduled_second = scheduled_next,
        second_gap_months = planned_gap_months, second_pair_ok = pair_ok)]
    b <- merge(b, second, by = c("cohort", "next_wave"), all.x = TRUE, sort = FALSE)
    setorder(b, audit_row)
    b[, `:=`(second_scheduled, !is.na(second_wave) & !is.na(scheduled_second))]
    b[, `:=`(comparable_calendar, second_scheduled & second_pair_ok %in% TRUE)]
    dates <- fread(manifest$paths[["dates"]], colClasses = c(id_norm = "character"))
    dates <- dates[!is.na(interview_year_raw) & interview_month_raw %in% 1:12, .(cohort, id = normid(id_norm),
        wave, visit_date = as.Date(sprintf("%04d-%02d-15", as.integer(interview_year_raw), as.integer(interview_month_raw))))]
    direct <- fread(manifest$paths[["direct"]], colClasses = c(id_norm = "character"))[, .(cohort, id = normid(id_norm),
        wave, proxy_status)]
    overlay <- as.data.table(readRDS(manifest$paths[["overlay"]]))
    overlay[, `:=`(id, normid(id))]
    for (z in list(dates, direct, overlay)) if (anyDuplicated(z[, .(cohort, id, wave)]))
        stop("Duplicated visit keys in reference inputs.")
    v <- merge(merge(dates, direct, by = c("cohort", "id", "wave"), all.x = TRUE), overlay[, .(cohort,
        id, wave, selfcare5_n_observed, selfcare5_any)], by = c("cohort", "id", "wave"), all.x = TRUE)
    v[, `:=`(complete5, selfcare5_n_observed == 5 & selfcare5_any %in% 0:1)]
    classify_followup <- function(landmarks, visits, wave_col, cutoff_col) {
        target <- landmarks[, .(audit_row, cohort, id, target_wave = get(wave_col), scheduled_cutoff = get(cutoff_col),
            baseline_date, death_known, death_first, death_last, last_alive, event_conflict)]
        future <- visits[, .(cohort, id, target_wave = wave, visit_date, proxy_status, complete5, selfcare5_any)]
        target <- merge(target, future, by = c("cohort", "id", "target_wave"), all.x = TRUE, sort = FALSE)
        target[, `:=`(scheduled, !is.na(target_wave) & !is.na(scheduled_cutoff))]
        target[, `:=`(observed, !is.na(visit_date) & proxy_status %in% "direct" & complete5 %in% TRUE &
            visit_date > baseline_date)]
        target[, `:=`(cutoff, scheduled_cutoff)]
        target[!is.na(visit_date), `:=`(cutoff, visit_date)]
        target[, `:=`(timing_conflict, event_conflict %in% TRUE | (observed & death_known %in% TRUE &
            death_last < visit_date))]
        target[, `:=`(death_before, death_known %in% TRUE & death_first > baseline_date & death_last <
            cutoff)]
        target[, `:=`(death_overlap, death_known %in% TRUE & death_first <= cutoff & death_last >= cutoff)]
        target[, `:=`(alive_confirmed, last_alive >= cutoff | (death_known %in% TRUE & death_first >
            cutoff))]
        target[, `:=`(vital_state, fcase(!scheduled, "no_scheduled_wave", timing_conflict %in% TRUE,
            "timing_conflict", death_before %in% TRUE, "death_before_assessment", observed, "observed_alive",
            (alive_confirmed & !death_overlap) %in% TRUE, "alive_unobserved", default = "vital_status_unknown"))]
        target[, `:=`(state, vital_state)]
        target[vital_state == "observed_alive", `:=`(state, fifelse(selfcare5_any == 1, "difficulty",
            "free"))]
        target[, `:=`(y, fifelse(observed, as.integer(selfcare5_any == 1), NA_integer_))]
        target[, `:=`(record_type, fcase(is.na(visit_date), "no_dated_record", !proxy_status %in% "direct",
            "proxy_or_direct_status_unknown", !complete5 %in% TRUE, "incomplete_five_tasks", default = "direct_complete"))]
        setorder(target, audit_row)
        target
    }
    first <- classify_followup(b, v, "next_wave", "scheduled_next")
    second <- classify_followup(b, v, "second_wave", "scheduled_second")
    stopifnot(identical(first$audit_row, b$audit_row), identical(second$audit_row, b$audit_row))
    y_equal <- (is.na(first$y) & is.na(b$y)) | (!is.na(first$y) & !is.na(b$y) & first$y == b$y)
    checks <- b[, .(cohort, audit_row)]
    checks[, `:=`(same_observation = first$observed == b$observed, same_outcome = y_equal, same_vital_state = first$vital_state ==
        b$vital_state)]
    replication <- checks[, .(N = .N, observation_mismatches = sum(!same_observation), outcome_mismatches = sum(!same_outcome),
        vital_mismatches = sum(!same_vital_state)), by = cohort]
    old_flow <- fread(file.path(activity_dir, "01_risk_set_flow.csv"))[, .(cohort, reference_N = eligible,
        reference_observed = observed, reference_events = events)]
    new_flow <- b[, .(rebuilt_observed = sum(observed), rebuilt_events = sum(y == 1, na.rm = TRUE)),
        by = cohort]
    replication <- merge(merge(replication, old_flow, by = "cohort"), new_flow, by = "cohort")
    replication[, `:=`(reference_counts_match, N == reference_N & rebuilt_observed == reference_observed &
        rebuilt_events == reference_events)]
    write_csv(replication, "01_landmark_reconstruction.csv")
    if (any(!checks$same_observation | !checks$same_outcome | !checks$same_vital_state) || any(!replication$reference_counts_match))
        stop("Activity landmark reconstruction failed. Review 01_landmark_reconstruction.csv.")
    for (nm in c("state", "vital_state", "visit_date", "cutoff", "observed", "record_type")) {
        set(b, j = paste0("first_", nm), value = first[[nm]])
        set(b, j = paste0("second_", nm), value = second[[nm]])
    }
    b[, `:=`(order_conflict, second_scheduled & !is.na(second_visit_date) & (second_visit_date <= baseline_date |
        (!is.na(first_visit_date) & second_visit_date <= first_visit_date)))]
    b[, `:=`(death_state_conflict, first_state == "death_before_assessment" & second_state %in% c("free",
        "difficulty"))]
    b[order_conflict %in% TRUE | death_state_conflict, `:=`(second_state, "timing_conflict")]
    b[, `:=`(path, paste(first_state, second_state, sep = " -> "))]
    b[first_state == "free" & second_state == "free", `:=`(path, "free_at_both_visits")]
    b[first_state == "free" & second_state == "difficulty", `:=`(path, "later_recorded_difficulty")]
    b[first_state == "difficulty" & second_state == "free", `:=`(path, "recovery_at_second_visit")]
    b[first_state == "difficulty" & second_state == "difficulty", `:=`(path, "repeated_difficulty_at_both_visits")]
    b[, `:=`(actual_second_gap_years, as.numeric(second_visit_date - first_visit_date) / 365.25)]
    b[, `:=`(clinical_ready, component_complete %in% TRUE & clinical_complete4 %in% TRUE)]
    calendar_summary <- b[, .(N = .N, second_wave = second_wave[1], planned_second_gap_months = second_gap_months[1],
        comparable_calendar = comparable_calendar[1], first_difficulty = sum(first_state == "difficulty"),
        first_observed = sum(first_state %in% c("free", "difficulty")), second_observed = sum(second_state %in%
            c("free", "difficulty")), repeated_difficulty = sum(path == "repeated_difficulty_at_both_visits"),
        actual_second_gap_Q1 = qsafe(actual_second_gap_years, 0.25), actual_second_gap_median = qsafe(actual_second_gap_years,
            0.5), actual_second_gap_Q3 = qsafe(actual_second_gap_years, 0.75)), by = .(cohort, wave,
        next_wave)]
    write_csv(calendar_summary, "02_calendar_coverage.csv")
    states <- rbindlist(list(b[, .(visit = "first", N = .N), by = .(cohort, state = first_state, record_type = first_record_type)],
        b[, .(visit = "second", N = .N), by = .(cohort, state = second_state, record_type = second_record_type)]))
    write_csv(states, "03_states_by_visit.csv")
    audit_sets <- rbindlist(list(b[, .(audit_row, calendar_set = "all_original_landmarks")], b[comparable_calendar ==
        TRUE, .(audit_row, calendar_set = "two_comparable_planned_gaps")]))
    bsets <- merge(b, audit_sets, by = "audit_row", allow.cartesian = TRUE)
    paths <- bsets[, .(N = .N, clinical_ready_N = sum(clinical_ready)), by = .(cohort, calendar_set,
        first_state, second_state, path)]
    paths[, `:=`(denominator, sum(N)), by = .(cohort, calendar_set)]
    paths[, `:=`(percent_of_original_calendar_set, 100 * N / denominator)]
    write_csv(paths, "04_two_visit_paths.csv")
    cases <- bsets[first_state == "difficulty", .(N = .N, clinical_ready_N = sum(clinical_ready)), by = .(cohort,
        calendar_set, second_state)]
    cases[, `:=`(first_visit_cases, sum(N)), by = .(cohort, calendar_set)]
    write_csv(cases, "05_first_difficulty_followup.csv")
    write_csv(bsets[, .(N = .N, history_SD = sd(H_F), history_P25 = qsafe(H_F, 0.25), history_median = qsafe(H_F,
        0.5), history_P75 = qsafe(H_F, 0.75), current_score_median = qsafe(X_F, 0.5)), by = .(cohort,
        calendar_set, path)], "06_history_distribution_by_path.csv")
    id_fields <- list(HRS = "hhidpn", MHAS = c("rahhidnp", "unhhidnp"), SHARE = "mergeid", ELSA = "idauniq",
        CHARLS = "ID")
    field_maps <- list()
    code_tables <- list()
    mobility <- list()
    for (cc in names(sources)) {
        p <- sources[[cc]]
        header <- haven::read_dta(p, n_max = 0)
        if (!all(id_fields[[cc]] %in% names(header)))
            stop("Identifier fields missing: ", cc)
        walk_suffix <- if (cc %in% c("HRS", "MHAS"))
            "walk1a"
        else "walk100a"
        suffix <- c(walking = walk_suffix, chair_rise = "chaira", several_flights = "climsa")
        waves <- sort(unique(b[cohort == cc, wave]))
        fm <- CJ(wave = waves, item = names(suffix))
        fm[, `:=`(cohort = cc, field = paste0("r", wave, suffix[item]), source_file = p)]
        fm[, `:=`(available, field %in% names(header))]
        fm[, `:=`(label, vapply(field, function(nm) {
            label <- attr(header[[nm]], "label")
            if (is.null(label))
                ""
            else as.character(label)
        }, character(1)))]
        fm[, `:=`(value_labels, vapply(field, function(nm) {
            labels <- attr(header[[nm]], "labels")
            if (is.null(labels))
                ""
            else paste(paste(names(labels), unname(labels), sep = "="), collapse = " | ")
        }, character(1)))]
        fm[, `:=`(walking_task, switch(cc, HRS = "one block", MHAS = "one block", SHARE = "100 metres",
            ELSA = "100 yards", CHARLS = "100 metres"))]
        field_maps[[cc]] <- fm
        selected <- unique(c(id_fields[[cc]], fm[available == TRUE, field]))
        raw <- haven::read_dta(p, col_select = tidyselect::all_of(selected))
        source_id <- as.character(raw[[id_fields[[cc]][1]]])
        if (length(id_fields[[cc]]) == 2) {
            alt <- as.character(raw[[id_fields[[cc]][2]]])
            source_id[is.na(source_id)] <- alt[is.na(source_id)]
        }
        source_id <- normid(source_id)
        used <- which(source_id %in% b[cohort == cc, id])
        if (anyDuplicated(source_id[used]))
            stop("Duplicated source identifiers: ", cc)
        for (w in waves) {
            current <- b[cohort == cc & wave == w, .(audit_row, id, wave)]
            positions <- match(current$id, source_id)
            current[, `:=`(source_id_matched, !is.na(positions))]
            for (item in names(suffix)) {
                field <- paste0("r", w, suffix[[item]])
                x <- if (field %in% names(raw))
                  as.numeric(raw[[field]][positions])
                else rep(NA_real_, nrow(current))
                tags <- rep("", length(x))
                tagged <- haven::is_tagged_na(x)
                tags[tagged] <- paste0("tagged_", haven::na_tag(x[tagged]))
                tags[is.na(x) & !tagged] <- "missing"
                tags[is.finite(x)] <- as.character(x[is.finite(x)])
                code_tables[[paste(cc, w, item)]] <- data.table(cohort = cc, wave = w, item = item, field = field,
                  code = tags)[, .N, by = .(cohort, wave, item, field, code)]
                x[!x %in% 0:1] <- NA_real_
                set(current, j = paste0("mob_", item), value = x)
            }
            mobility[[paste(cc, w)]] <- current
        }
        rm(raw, header)
        invisible(gc())
    }
    write_csv(rbindlist(field_maps), "07_mobility_source_map.csv")
    write_csv(rbindlist(code_tables), "08_mobility_raw_codes.csv")
    mob <- rbindlist(mobility)
    if (anyDuplicated(mob$audit_row) || nrow(mob) != nrow(b))
        stop("Incomplete mobility linkage.")
    mob[, `:=`(mobility_items_observed, rowSums(is.finite(as.matrix(.SD)))), .SDcols = c("mob_walking",
        "mob_chair_rise", "mob_several_flights")]
    mob[, `:=`(mobility_complete, mobility_items_observed == 3)]
    mob[, `:=`(mobility_count, rowSums(as.matrix(.SD), na.rm = TRUE)), .SDcols = c("mob_walking", "mob_chair_rise",
        "mob_several_flights")]
    mob[mobility_complete == FALSE, `:=`(mobility_count, NA_real_)]
    mob[, `:=`(mobility_any, fifelse(mobility_complete, as.integer(mobility_count > 0), NA_integer_))]
    b <- merge(b, mob[, !c("id", "wave"), with = FALSE], by = "audit_row", all.x = TRUE)
    setorder(b, audit_row)
    write_csv(b[, .(N = .N, source_id_matched = sum(source_id_matched), walking_observed = sum(is.finite(mob_walking)),
        walking_positive = sum(mob_walking == 1, na.rm = TRUE), chair_observed = sum(is.finite(mob_chair_rise)),
        chair_positive = sum(mob_chair_rise == 1, na.rm = TRUE), stairs_observed = sum(is.finite(mob_several_flights)),
        stairs_positive = sum(mob_several_flights == 1, na.rm = TRUE), three_items_complete = sum(mobility_complete),
        any_mobility_difficulty = sum(mobility_any == 1, na.rm = TRUE)), by = .(cohort, wave)], "09_mobility_coverage.csv")
    final_sets <- rbindlist(list(b[, .(audit_row, calendar_set = "all_original_landmarks")], b[comparable_calendar ==
        TRUE, .(audit_row, calendar_set = "two_comparable_planned_gaps")]))
    final <- merge(b, final_sets, by = "audit_row", allow.cartesian = TRUE)
    summary <- final[, .(baseline_N = .N, clinical_ready_N = sum(clinical_ready), scheduled_second_N = sum(second_scheduled),
        complete_mobility_N = sum(mobility_complete), clinical_and_mobility_N = sum(clinical_ready &
            mobility_complete), first_difficulty_N = sum(first_state == "difficulty"), both_visits_observed_N = sum(first_state %in%
            c("free", "difficulty") & second_state %in% c("free", "difficulty")), repeated_difficulty_N = sum(path ==
            "repeated_difficulty_at_both_visits"), recovered_N = sum(path == "recovery_at_second_visit"),
        later_difficulty_N = sum(path == "later_recorded_difficulty"), repeated_clinical_mobility_N = sum(path ==
            "repeated_difficulty_at_both_visits" & clinical_ready & mobility_complete), recovered_clinical_mobility_N = sum(path ==
            "recovery_at_second_visit" & clinical_ready & mobility_complete), second_death_state_N = sum(second_state ==
            "death_before_assessment"), second_alive_unobserved_N = sum(second_state == "alive_unobserved"),
        second_vital_unknown_N = sum(second_state == "vital_status_unknown"), second_timing_conflict_N = sum(second_state ==
            "timing_conflict"), no_second_scheduled_wave_N = sum(second_state == "no_scheduled_wave")),
        by = .(cohort, calendar_set)]
    write_csv(summary, "10_joint_feasibility.csv")
    saveRDS(b, file.path(out, "activity_landmarks_and_followup.rds"))
    saveRDS(v, file.path(out, "dated_five_task_visits.rds"))
    hashes_after <- unname(tools::md5sum(inputs))
    unchanged <- data.table(path = inputs, md5_before = hashes_before, md5_after = hashes_after, unchanged = hashes_before ==
        hashes_after)
    write_csv(unchanged, "11_original_inputs_unchanged.csv")
    if (any(!unchanged$unchanged))
        stop("An original input changed during this run.")
    writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
    writeLines("Completed.", file.path(out, "FOLLOWUP_MOBILITY_COMPLETE.txt"))
})
