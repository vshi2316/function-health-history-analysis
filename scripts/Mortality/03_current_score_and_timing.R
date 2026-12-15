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
    old_options <- options(stringsAsFactors = FALSE, warn = 1)
    on.exit(options(old_options), add = TRUE)
    input_paths <- config$study_inputs
    required_packages <- c("data.table", "dplyr", "survival")
    missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_packages))
        stop("Install packages first: ", paste(missing_packages, collapse = ", "))
    if (any(!file.exists(input_paths)))
        stop("Missing inputs: ", paste(input_paths[!file.exists(input_paths)], collapse = "; "))
    suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(survival)
    })
    out_dir <- file.path(config$result_root, "mortality_nonlinearity")
    dir.create(out_dir, recursive = TRUE)
    write_csv <- function(x, name) data.table::fwrite(as.data.frame(x), file.path(out_dir, name), na = "")
    as_num <- function(x) suppressWarnings(as.numeric(x))
    normalize_id <- function(x) {
        y <- trimws(as.character(x))
        y[y %in% c("", "NA", "NaN", "-1", "-8", "-9")] <- NA_character_
        y <- toupper(gsub("\\s+", "", y))
        y <- sub("\\.0+$", "", y)
        z <- !is.na(y) & grepl("^[0-9]+$", y)
        y[z] <- sub("^0+", "", y[z])
        y[y == ""] <- NA_character_
        y
    }
    first_finite <- function(x) {
        x <- x[is.finite(x)]
        if (length(x))
            x[1]
        else NA_real_
    }
    q3 <- function(x) as.numeric(quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE))
    fit_cohorts <- c("HRS", "MHAS", "SHARE", "ELSA")
    band_levels <- c("lt65", "65_74", "75_84", "ge85")
    rcs3 <- function(x, k) {
        if (length(k) != 3 || any(diff(k) <= 0))
            stop("RCS requires three distinct knots.")
        (pmax(x - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(x - k[2], 0)^3 + (k[2] - k[1]) / (k[3] -
            k[2]) * pmax(x - k[3], 0)^3) / (k[3] - k[1])^2
    }
    input_md5_before <- unname(tools::md5sum(input_paths))
    write_csv(data.frame(input = names(input_paths), path = unname(input_paths), md5 = input_md5_before),
        "01_input_lineage.csv")
    d0 <- as.data.frame(readRDS(input_paths[["candidate"]]))
    long0 <- as.data.frame(readRDS(input_paths[["longitudinal"]]))
    scaling <- as.data.frame(fread(input_paths[["scaling"]], encoding = "UTF-8"))
    dates0 <- fread(input_paths[["dates"]], select = c("cohort", "id_norm", "wave", "interview_year_raw",
        "interview_month_raw"), colClasses = "character", encoding = "UTF-8")
    dates <- as.data.frame(dates0) %>% transmute(cohort, id_norm = normalize_id(id_norm), wave = as_num(wave),
        yy = as_num(interview_year_raw), mm = as_num(interview_month_raw)) %>% group_by(cohort, id_norm,
        wave) %>% summarise(n_year = n_distinct(yy, na.rm = TRUE), n_month = n_distinct(mm, na.rm = TRUE),
        yy = first_finite(yy), mm = first_finite(mm), .groups = "drop")
    if (any(dates$n_year > 1 | dates$n_month > 1))
        stop("Conflicting visit dates.")
    dates$yy[dates$yy < 1900 | dates$yy > 2100] <- NA_real_
    dates$mm[dates$mm < 1 | dates$mm > 12] <- NA_real_
    dates$mm[is.na(dates$mm) & is.finite(dates$yy)] <- 7
    dates$interview_date <- as.Date(NA)
    ok <- is.finite(dates$yy) & is.finite(dates$mm)
    dates$interview_date[ok] <- as.Date(sprintf("%04d-%02d-15", as.integer(dates$yy[ok]), as.integer(dates$mm[ok])))
    proxy0 <- fread(input_paths[["proxy"]], select = c("cohort", "id_norm", "wave", "proxy_status"),
        colClasses = "character", encoding = "UTF-8")
    proxy <- as.data.frame(proxy0) %>% transmute(cohort, id_norm = normalize_id(id_norm), wave = as_num(wave),
        proxy_status) %>% group_by(cohort, id_norm, wave) %>% summarise(proxy_status = case_when(any(proxy_status ==
        "proxy_or_exit") ~ "proxy_or_exit", any(proxy_status == "direct") ~ "direct", TRUE ~ "unknown"),
        .groups = "drop")
    mort <- bind_rows(readRDS(input_paths[["endpoint"]]) %>% filter(as.character(cohort) != "CHARLS"),
        readRDS(input_paths[["charls_endpoint"]])) %>% transmute(cohort = as.character(cohort), subject_id = as.character(subject_id),
        baseline_date = as.Date(baseline_date_direct), baseline_age = as_num(baseline_age_direct), exit_date = as.Date(primary_exit_date),
        death_event = as.logical(primary_event), endpoint_eligible = as.logical(primary_eligible), sex_baseline = as_num(sex_baseline),
        education_baseline = as_num(education_baseline))
    if (anyDuplicated(mort[c("cohort", "subject_id")]))
        stop("Duplicated endpoint participants.")
    visits <- long0 %>% transmute(cohort = as.character(cohort), id_norm = normalize_id(id), subject_id = as.character(subject_id),
        wave = as_num(wave), affective_raw = as_num(affective_harmonized_v1), functional_raw = as_num(functional_harmonized_v1),
        adl_count = as_num(adl_count), iadl_count = as_num(iadl_count), srh = as_num(self_rated_health),
        component_n = as_num(functional_component_n)) %>% inner_join(mort, by = c("cohort", "subject_id")) %>%
        left_join(dates %>% select(cohort, id_norm, wave, interview_date), by = c("cohort", "id_norm",
            "wave")) %>% left_join(proxy, by = c("cohort", "id_norm", "wave")) %>% mutate(proxy_status = if_else(cohort ==
        "CHARLS" & wave == 1, "direct", proxy_status)) %>% filter(endpoint_eligible, proxy_status ==
        "direct", is.finite(affective_raw), is.finite(functional_raw), !is.na(interview_date), !is.na(exit_date),
        interview_date < exit_date, is.finite(baseline_age), !is.na(baseline_date), is.finite(sex_baseline),
        is.finite(education_baseline)) %>% arrange(cohort, subject_id, interview_date, wave)
    if (anyDuplicated(visits[c("cohort", "subject_id", "interview_date")]))
        stop("Duplicated qualifying dates.")
    v <- visits %>% left_join(scaling, by = "cohort") %>% group_by(cohort, subject_id) %>% mutate(prior_n_check = row_number() -
        1L, H_F_check = (lag(cummean(functional_raw)) - functional_first_mean) / functional_first_sd, X_F_check = (functional_raw -
        functional_first_mean) / functional_first_sd, gap_years = as.numeric(interview_date - lag(interview_date)) / 365.25,
        oldest_prior_years = as.numeric(interview_date - first(interview_date)) / 365.25, mean_prior_age_years = (as.numeric(interview_date) -
            lag(cummean(as.numeric(interview_date)))) / 365.25, prior_window_years = as.numeric(lag(interview_date) -
            first(interview_date)) / 365.25) %>% ungroup()
    audit_cols <- c("cohort", "subject_id", "wave", "interview_date", "prior_n_check", "H_F_check", "X_F_check",
        "gap_years", "oldest_prior_years", "mean_prior_age_years", "prior_window_years", "adl_count",
        "iadl_count", "srh", "component_n")
    joined <- d0 %>% mutate(cohort = as.character(cohort), subject_id = as.character(subject_id), wave = as_num(wave),
        interval_start_date = as.Date(interval_start_date)) %>% left_join(v %>% select(all_of(audit_cols)),
        by = c("cohort", "subject_id", "wave", interval_start_date = "interview_date"))
    check <- joined %>% group_by(cohort) %>% summarise(intervals = n(), missing_prior = sum(!is.finite(gap_years)),
        prior_n_errors = sum(prior_n != prior_n_check, na.rm = TRUE), max_H_error = max(abs(H_F - H_F_check),
            na.rm = TRUE), max_X_error = max(abs(H_F + D_F - X_F_check), na.rm = TRUE), .groups = "drop")
    write_csv(check, "01_history_reconstruction_check.csv")
    if (nrow(joined) != nrow(d0) || any(check$missing_prior > 0 | check$prior_n_errors > 0 | check$max_H_error >
        1e-08 | check$max_X_error > 1e-08) || any(joined$gap_years <= 0))
        stop("Reconstructed qualifying history does not reproduce reference data.")
    dat <- joined %>% group_by(cohort, subject_id) %>% arrange(interval_start_age, .by_group = TRUE) %>%
        mutate(entry_calendar_year_c = first(calendar_year_c), X_F = H_F + D_F) %>% ungroup()
    timing <- dat %>% group_by(cohort) %>% summarise(subjects = n_distinct(subject_id), intervals = n(),
        deaths = sum(interval_event), intervals_prior1 = sum(prior_n == 1), intervals_prior_ge2 = sum(prior_n >=
            2), gap_p25 = q3(gap_years)[1], gap_median = q3(gap_years)[2], gap_p75 = q3(gap_years)[3],
        oldest_p25 = q3(oldest_prior_years)[1], oldest_median = q3(oldest_prior_years)[2], oldest_p75 = q3(oldest_prior_years)[3],
        mean_prior_p25 = q3(mean_prior_age_years)[1], mean_prior_median = q3(mean_prior_age_years)[2],
        mean_prior_p75 = q3(mean_prior_age_years)[3], .groups = "drop")
    write_csv(timing, "01_history_time_windows.csv")
    landmark <- dat %>% filter(interval_start_age >= 50) %>% group_by(cohort, subject_id) %>% slice_min(interval_start_age,
        n = 1, with_ties = FALSE) %>% ungroup()
    age_audit <- bind_rows(lapply(c("dynamic_intervals", "earliest_age50_landmark"), function(pop) {
        d <- if (pop == "dynamic_intervals")
            dat
        else landmark
        bind_rows(lapply(c("50_to_64_inclusive", "50_to_under65", "64_to_under65_difference"), function(rule) {
            take <- switch(rule, `50_to_64_inclusive` = d$interval_start_age >= 50 & d$interval_start_age <=
                64, `50_to_under65` = d$interval_start_age >= 50 & d$interval_start_age < 65, `64_to_under65_difference` = d$interval_start_age >
                64 & d$interval_start_age < 65)
            d[take, ] %>% group_by(cohort) %>% summarise(rows = n(), subjects = n_distinct(subject_id),
                deaths_in_current_interval = sum(interval_event), prior1_percent = 100 * mean(prior_n ==
                  1), .groups = "drop") %>% mutate(population = pop, age_rule = rule)
        }))
    }))
    write_csv(age_audit, "01_age_boundary_audit.csv")
    components_audit <- dat %>% group_by(cohort) %>% summarise(rows = n(), adl_missing = sum(!is.finite(adl_count)),
        iadl_missing = sum(!is.finite(iadl_count)), srh_missing = sum(!is.finite(srh)), component_n_lt3 = sum(component_n <
            3, na.rm = TRUE), distinct_X = n_distinct(X_F), x_p10 = quantile(X_F, 0.1), x_p50 = median(X_F),
        x_p90 = quantile(X_F, 0.9), .groups = "drop")
    write_csv(components_audit, "01_component_availability.csv")
    saveRDS(dat, file.path(out_dir, "audited_dynamic_input.rds"))
    saveRDS(v, file.path(out_dir, "qualifying_joint_visits.rds"))
    rm(dates0, proxy0, long0, dates, proxy, visits, v, joined, d0)
    invisible(gc())
    knots <- dat %>% filter(cohort %in% fit_cohorts) %>% group_by(cohort) %>% summarise(k1 = quantile(X_F,
        0.1), k2 = quantile(X_F, 0.5), k3 = quantile(X_F, 0.9), .groups = "drop")
    write_csv(knots, "02_rcs_knots.csv")
    variants <- c("linear", "rcs3", "linear_gap", "rcs3_gap", "rcs3_gap_prior_ge2")
    all_est <- list()
    all_tests <- list()
    all_status <- list()
    wald <- function(fit, term_names, differences = FALSE) {
        b <- coef(fit)
        V <- vcov(fit)
        ix <- match(term_names, names(b))
        if (anyNA(ix))
            stop("Wald contrast terms missing.")
        L <- diag(length(b))[ix, , drop = FALSE]
        if (differences)
            L <- L[-1, , drop = FALSE] - matrix(L[1, ], nrow(L) - 1L, ncol(L), byrow = TRUE)
        z <- as.vector(L %*% b)
        S <- L %*% V %*% t(L)
        if (qr(S)$rank != nrow(S))
            return(c(statistic = NA_real_, df = nrow(S), p = NA_real_))
        w <- as.numeric(crossprod(z, solve(S, z)))
        c(statistic = w, df = length(z), p = pchisq(w, df = length(z), lower.tail = FALSE))
    }
    for (cc in fit_cohorts) {
        dd <- as.data.frame(dat[dat$cohort == cc, ])
        kk <- as.numeric(unlist(knots[knots$cohort == cc, c("k1", "k2", "k3")], use.names = FALSE))
        dd$X_F_nl <- rcs3(dd$X_F, kk)
        dd$gap_c <- dd$gap_years - median(dd$gap_years)
        for (variant in variants) {
            d <- dd
            if (variant == "rcs3_gap_prior_ge2")
                d <- d[d$prior_n >= 2, ]
            cols <- c("subject_id", "interval_start_age", "interval_end_age", "interval_event", "H_A",
                "D_A", "H_F", "X_F", "X_F_nl", "gap_c", "sex_baseline", "education_z", "entry_calendar_year_c")
            sp <- survSplit(Surv(interval_start_age, interval_end_age, interval_event) ~ ., data = d[,
                cols], cut = c(65, 75, 85), episode = "age_episode")
            sp$age_band <- band_levels[sp$age_episode]
            sp$sex_f <- factor(sp$sex_baseline)
            components <- c("H_A", "D_A", "X_F", "H_F")
            if (grepl("rcs3", variant))
                components <- c(components, "X_F_nl")
            terms <- character()
            for (cmp in components) for (bb in band_levels) {
                nm <- paste(cmp, bb, sep = "__")
                sp[[nm]] <- ifelse(sp$age_band == bb, sp[[cmp]], 0)
                terms <- c(terms, nm)
            }
            terms <- c(terms, "sex_f", "education_z", "entry_calendar_year_c")
            if (grepl("gap", variant))
                terms <- c(terms, "gap_c")
            form <- as.formula(paste("Surv(interval_start_age,interval_end_age,interval_event) ~", paste(terms,
                collapse = " + ")))
            warnings_seen <- character()
            fit <- withCallingHandlers(tryCatch(coxph(form, data = sp, ties = "efron", id = subject_id,
                robust = TRUE, model = FALSE, x = FALSE, y = FALSE), error = function(e) e), warning = function(w) {
                warnings_seen <<- c(warnings_seen, conditionMessage(w))
                invokeRestart("muffleWarning")
            })
            success <- !inherits(fit, "error") && all(is.finite(coef(fit))) && all(is.finite(vcov(fit)))
            converged <- success && !any(grepl("converg|infinite|singular", warnings_seen, ignore.case = TRUE))
            key <- paste(cc, variant, sep = "_")
            all_status[[key]] <- data.frame(cohort = cc, variant, success, converged, subjects = length(unique(d$subject_id)),
                intervals = nrow(d), split_rows = nrow(sp), deaths = sum(sp$interval_event), warnings = paste(warnings_seen,
                  collapse = " | "), error = if (inherits(fit, "error"))
                  conditionMessage(fit)
                else "")
            write_csv(bind_rows(all_status), "02_model_status.csv")
            if (!converged)
                next
            tn <- paste("H_F", band_levels, sep = "__")
            ix <- match(tn, names(coef(fit)))
            beta <- unname(coef(fit)[ix])
            se <- sqrt(diag(vcov(fit))[ix])
            pp <- 2 * pnorm(-abs(beta / se))
            all_est[[key]] <- data.frame(cohort = cc, variant, age_band = band_levels, beta, se, conditional_history_HR = exp(beta),
                ci_low = exp(beta - 1.96 * se), ci_high = exp(beta + 1.96 * se), p = pp, p_holm_four_age_bands = p.adjust(pp,
                  "holm"))
            tests <- list(history_global = wald(fit, tn), history_age_heterogeneity = wald(fit, tn, TRUE))
            if (grepl("rcs3", variant))
                tests$current_score_nonlinearity <- wald(fit, paste("X_F_nl", band_levels, sep = "__"))
            all_tests[[key]] <- bind_rows(lapply(names(tests), function(nm) data.frame(cohort = cc, variant,
                test = nm, t(tests[[nm]]))))
            saveRDS(fit, file.path(out_dir, paste0("model_", key, ".rds")))
            rm(sp, fit)
            invisible(gc())
        }
    }
    est <- bind_rows(all_est)
    tests <- bind_rows(all_tests)
    status <- bind_rows(all_status)
    tests <- tests %>% group_by(variant, test) %>% mutate(p_BH_four_cohorts = p.adjust(p, "BH")) %>%
        ungroup()
    write_csv(est, "02_conditional_history_estimates.csv")
    write_csv(tests, "02_robust_wald_tests.csv")
    if (nrow(status) != length(fit_cohorts) * length(variants) || !all(status$converged))
        stop("At least one core fit failed; inspect 02_model_status.csv. No completion marker written.")
    reference <- as.data.frame(fread(config$linear_contrasts, encoding = "UTF-8")) %>% filter(domain ==
        "F", contrast == "history_minus_deviation") %>% select(cohort, age_band, reference_beta = beta,
        reference_se = se)
    replication_check <- est %>% filter(variant == "linear") %>% inner_join(reference, by = c("cohort",
        "age_band")) %>% mutate(beta_abs_error = abs(beta - reference_beta), se_abs_error = abs(se -
        reference_se))
    write_csv(replication_check, "02_reference_estimand_replication.csv")
    if (nrow(replication_check) != 16 || any(replication_check$beta_abs_error > 1e-06 | replication_check$se_abs_error >
        1e-06))
        stop("Linear X+H model does not reproduce reference H-D coefficients/cluster-robust SEs.")
    endpoint_by_person <- dat %>% group_by(cohort, subject_id) %>% summarise(endpoint_age = max(interval_end_age),
        endpoint_event = any(interval_event), .groups = "drop")
    landmark_complete <- landmark %>% left_join(endpoint_by_person, by = c("cohort", "subject_id")) %>%
        mutate(followup = endpoint_age - interval_start_age, event5 = endpoint_event & followup <= 5,
            observed5 = event5 | followup >= 5)
    landmark_age_flow <- bind_rows(lapply(c("50_to_64_inclusive", "50_to_under65", "64_to_under65_difference"),
        function(rule) {
            keep <- switch(rule, `50_to_64_inclusive` = landmark_complete$interval_start_age <= 64, `50_to_under65` = landmark_complete$interval_start_age <
                65, `64_to_under65_difference` = landmark_complete$interval_start_age > 64 & landmark_complete$interval_start_age <
                65)
            landmark_complete[keep, ] %>% group_by(cohort) %>% summarise(subjects = n(), events_5y = sum(event5),
                observed_5y = sum(observed5), censored_before_5y = sum(!observed5), median_followup = median(followup),
                .groups = "drop") %>% mutate(age_rule = rule)
        }))
    write_csv(landmark_age_flow, "03_landmark_age_boundary_five_year_events.csv")
    overlay_path <- config$overlay
    if (!file.exists(overlay_path))
        stop("Missing five-task overlay for the construct audit: ", overlay_path)
    overlay_md5 <- unname(tools::md5sum(overlay_path))
    overlay <- as.data.frame(readRDS(overlay_path)) %>% transmute(cohort = as.character(cohort), id_norm = normalize_id(id),
        wave = as_num(wave), selfcare5_any = as_num(selfcare5_any), selfcare5_n_observed = as_num(selfcare5_n_observed))
    if (anyDuplicated(overlay[c("cohort", "id_norm", "wave")]))
        stop("Duplicated five-task overlay keys.")
    keymap <- as.data.frame(readRDS(input_paths[["longitudinal"]])) %>% transmute(cohort = as.character(cohort),
        subject_id = as.character(subject_id), wave = as_num(wave), id_norm = normalize_id(id))
    if (anyDuplicated(keymap[c("cohort", "subject_id", "wave")]))
        stop("Duplicated longitudinal visit keys.")
    task_audit <- dat %>% left_join(keymap, by = c("cohort", "subject_id", "wave")) %>% left_join(overlay,
        by = c("cohort", "id_norm", "wave")) %>% group_by(cohort) %>% summarise(dynamic_intervals = n(),
        complete_five_tasks = sum(selfcare5_n_observed == 5, na.rm = TRUE), five_tasks_zero = sum(selfcare5_n_observed ==
            5 & selfcare5_any == 0, na.rm = TRUE), five_tasks_zero_native_adl_positive = sum(selfcare5_n_observed ==
            5 & selfcare5_any == 0 & adl_count > 0, na.rm = TRUE), five_tasks_zero_native_adl_missing = sum(selfcare5_n_observed ==
            5 & selfcare5_any == 0 & !is.finite(adl_count), na.rm = TRUE), .groups = "drop")
    write_csv(task_audit, "03_native_adl_vs_five_task_endpoint.csv")
    write_csv(data.frame(input = "five_task_overlay", path = overlay_path, md5_before = overlay_md5,
        md5_after = unname(tools::md5sum(overlay_path))), "03_overlay_lineage.csv")
    rm(overlay, keymap)
    invisible(gc())
    comparison <- est %>% select(cohort, age_band, variant, beta, se, conditional_history_HR, ci_low,
        ci_high) %>% left_join(est %>% filter(variant == "linear") %>% select(cohort, age_band, linear_beta = beta),
        by = c("cohort", "age_band")) %>% mutate(change_in_log_HR_vs_linear = beta - linear_beta)
    write_csv(comparison, "03_sensitivity_comparisons.csv")
    input_md5_after <- unname(tools::md5sum(input_paths))
    unchanged <- data.frame(input = names(input_paths), before = input_md5_before, after = input_md5_after,
        unchanged = input_md5_before == input_md5_after)
    write_csv(unchanged, "03_original_inputs_unchanged.csv")
    if (!all(unchanged$unchanged))
        stop("An original input changed during this run.")
    writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"), useBytes = TRUE)
    writeLines("Completed.", file.path(out_dir, "CURRENT_SCORE_COMPLETE.txt"), useBytes = TRUE)
})
