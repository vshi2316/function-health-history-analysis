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
    needed <- c("data.table", "dplyr", "survival")
    missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing))
        stop("Install first: ", paste(missing, collapse = ", "))
    suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(survival)
    })
    clinical_dir <- file.path(config$result_root, "mortality_clinical")
    paths <- c(dynamic = file.path(clinical_dir, "audited_current_clinical_input.rds"), count_knots = file.path(clinical_dir,
        "01_current_count_knots.csv"), scaling = config$scaling, dates = config$study_inputs[["dates"]],
        proxy = config$study_inputs[["proxy"]], endpoint = config$study_inputs[["endpoint"]], long = config$longitudinal)
    stopifnot(file.exists(file.path(clinical_dir, "CLINICAL_MODELS_COMPLETE.txt")), all(file.exists(paths)))
    out <- file.path(config$result_root, "mortality_recent_and_earlier")
    dir.create(out)
    write <- function(x, nm) fwrite(as.data.frame(x), file.path(out, nm), na = "")
    hash_before <- unname(tools::md5sum(paths))
    write(data.frame(input = names(paths), path = unname(paths), md5 = hash_before), "00_input_lineage.csv")
    num <- function(x) suppressWarnings(as.numeric(x))
    normid <- function(x) {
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
    rcs3 <- function(x, k) {
        if (length(k) != 3 || any(!is.finite(k)) || any(diff(k) <= 0))
            stop("Invalid reference component knots")
        (pmax(x - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(x - k[2], 0)^3 + (k[2] - k[1]) / (k[3] -
            k[2]) * pmax(x - k[3], 0)^3) / (k[3] - k[1])^2
    }
    cohorts <- c("HRS", "MHAS", "SHARE", "ELSA")
    bands <- c("lt65", "65_74", "75_84", "ge85")
    clinical <- c("hypertension", "diabetes", "stroke", "current_smoking")
    d <- as.data.frame(readRDS(paths[["dynamic"]]))
    d <- d[as.character(d$cohort) %in% cohorts, ]
    d$cohort <- as.character(d$cohort)
    d$subject_id <- as.character(d$subject_id)
    d$wave <- num(d$wave)
    d$interval_start_date <- as.Date(d$interval_start_date)
    stopifnot(!anyDuplicated(d[c("cohort", "subject_id", "wave")]))
    scaling <- as.data.frame(fread(paths[["scaling"]]))
    count_knots <- as.data.frame(fread(paths[["count_knots"]]))
    dates <- as.data.frame(fread(paths[["dates"]], colClasses = "character")) %>% transmute(cohort, id_norm = normid(id_norm),
        wave = num(wave), yy = num(interview_year_raw), mm = num(interview_month_raw)) %>% group_by(cohort,
        id_norm, wave) %>% summarise(ny = n_distinct(yy, na.rm = TRUE), nm = n_distinct(mm, na.rm = TRUE),
        yy = first_finite(yy), mm = first_finite(mm), .groups = "drop")
    stopifnot(!any(dates$ny > 1 | dates$nm > 1))
    dates$yy[dates$yy < 1900 | dates$yy > 2100] <- NA_real_
    dates$mm[dates$mm < 1 | dates$mm > 12] <- NA_real_
    dates$mm[is.na(dates$mm) & is.finite(dates$yy)] <- 7
    dates$visit_date <- as.Date(NA)
    ok <- is.finite(dates$yy) & is.finite(dates$mm)
    dates$visit_date[ok] <- as.Date(sprintf("%04d-%02d-15", as.integer(dates$yy[ok]), as.integer(dates$mm[ok])))
    proxy <- as.data.frame(fread(paths[["proxy"]], colClasses = "character")) %>% transmute(cohort, id_norm = normid(id_norm),
        wave = num(wave), proxy_status) %>% group_by(cohort, id_norm, wave) %>% summarise(proxy_status = case_when(any(proxy_status ==
        "proxy_or_exit") ~ "proxy_or_exit", any(proxy_status == "direct") ~ "direct", TRUE ~ "unknown"),
        .groups = "drop")
    mort <- as.data.frame(readRDS(paths[["endpoint"]])) %>% transmute(cohort = as.character(cohort),
        subject_id = as.character(subject_id), baseline_date = as.Date(baseline_date_direct), baseline_age = num(baseline_age_direct),
        exit_date = as.Date(primary_exit_date), eligible = as.logical(primary_eligible), sex = num(sex_baseline),
        education = num(education_baseline)) %>% filter(cohort %in% cohorts)
    stopifnot(!anyDuplicated(mort[c("cohort", "subject_id")]))
    v <- as.data.frame(readRDS(paths[["long"]])) %>% transmute(cohort = as.character(cohort), subject_id = as.character(subject_id),
        id_norm = normid(id), wave = num(wave), functional_raw = num(functional_harmonized_v1), affective_raw = num(affective_harmonized_v1)) %>%
        filter(cohort %in% cohorts) %>% inner_join(mort, by = c("cohort", "subject_id")) %>% left_join(dates %>%
        select(cohort, id_norm, wave, visit_date), by = c("cohort", "id_norm", "wave")) %>% left_join(proxy,
        by = c("cohort", "id_norm", "wave")) %>% filter(eligible, proxy_status == "direct", is.finite(functional_raw),
        is.finite(affective_raw), !is.na(visit_date), !is.na(exit_date), visit_date < exit_date, is.finite(baseline_age),
        !is.na(baseline_date), is.finite(sex), is.finite(education)) %>% arrange(cohort, subject_id,
        visit_date, wave)
    stopifnot(!anyDuplicated(v[c("cohort", "subject_id", "visit_date")]))
    v <- v %>% left_join(scaling, by = "cohort") %>% group_by(cohort, subject_id) %>% mutate(X_check = (functional_raw -
        functional_first_mean) / functional_first_sd, n_check = row_number() - 1L, H_check = lag(cummean(X_check)),
        recent = lag(X_check), remote = lag(cummean(X_check), n = 2L), recent_gap = as.numeric(visit_date -
            lag(visit_date)) / 365.25, remote_gap = (as.numeric(visit_date) - lag(cummean(as.numeric(visit_date)),
            n = 2L)) / 365.25) %>% ungroup()
    joined <- d %>% left_join(v %>% select(cohort, subject_id, wave, visit_date, X_check, n_check, H_check,
        recent, remote, recent_gap, remote_gap), by = c("cohort", "subject_id", "wave", interval_start_date = "visit_date"))
    reconstruction <- joined %>% group_by(cohort) %>% summarise(intervals = n(), missing = sum(!is.finite(n_check)),
        n_mismatch = sum(prior_n != n_check, na.rm = TRUE), H_max_error = max(abs(H_F - H_check), na.rm = TRUE),
        X_max_error = max(abs(X_F - X_check), na.rm = TRUE), .groups = "drop")
    write(reconstruction, "01_original_history_reconstruction.csv")
    if (nrow(joined) != nrow(d) || any(reconstruction$missing > 0 | reconstruction$n_mismatch > 0 | reconstruction$H_max_error >
        1e-08 | reconstruction$X_max_error > 1e-08))
        stop("Original history was not reproduced. Inspect 01_original_history_reconstruction.csv; do not fit models.")
    two <- joined$prior_n >= 2
    identity_error <- max(abs(joined$H_F[two] - (joined$recent[two] + (joined$prior_n[two] - 1) * joined$remote[two]) / joined$prior_n[two]))
    if (!is.finite(identity_error) || identity_error > 1e-08)
        stop("Recent/remote decomposition identity failed")
    write(data.frame(identity_max_error = identity_error), "01_recent_remote_identity.csv")
    flow <- bind_rows(lapply(c("original_dynamic", "at_least_two_prior", "complete_clinical_history"),
        function(ss) {
            take <- switch(ss, original_dynamic = rep(TRUE, nrow(joined)), at_least_two_prior = two,
                complete_clinical_history = two & joined$all_components_through_current & joined$clinical_complete)
            joined[take %in% TRUE, ] %>% group_by(cohort) %>% summarise(persons = n_distinct(subject_id),
                intervals = n(), deaths = sum(interval_event), .groups = "drop") %>% mutate(sample = ss)
        }))
    write(flow, "01_sample_flow.csv")
    dat <- joined[two & joined$all_components_through_current & joined$clinical_complete, ]
    required <- c("recent", "remote", "recent_gap", "remote_gap", "adl_count", "iadl_count", "srh", clinical)
    if (any(!is.finite(as.matrix(dat[, required]))))
        stop("Unexpected missingness in the fixed eligible sample")
    if (any(dat$recent_gap <= 0 | dat$remote_gap <= dat$recent_gap))
        stop("Invalid strict prior ordering")
    rm(v, dates, proxy, mort, joined, d)
    invisible(gc())
    statuses <- list()
    estimates <- list()
    joint_tests <- list()
    diagnostics <- list()
    removed_rows <- list()
    age_flow <- list()
    for (cc in cohorts) {
        dd <- dat[dat$cohort == cc, ]
        if (!nrow(dd))
            stop("No eligible rows in ", cc)
        for (nm in c("adl_count", "iadl_count")) {
            k <- as.numeric(unlist(count_knots[count_knots$cohort == cc & count_knots$component == nm,
                c("k1", "k2", "k3")], use.names = FALSE))
            dd[[paste0(nm, "_nl")]] <- rcs3(dd[[nm]], k)
        }
        dd$recent_gap_c <- dd$recent_gap - median(dd$recent_gap)
        dd$remote_gap_c <- dd$remote_gap - median(dd$remote_gap)
        keep <- c("subject_id", "wave", "interval_start_age", "interval_end_age", "interval_event", "recent",
            "remote", "H_A", "D_A", "adl_count", "adl_count_nl", "iadl_count", "iadl_count_nl", "srh",
            "sex_baseline", "education_z", "entry_calendar_year_c", "recent_gap_c", "remote_gap_c", clinical)
        sp <- survSplit(Surv(interval_start_age, interval_end_age, interval_event) ~ ., data = dd[, keep],
            cut = c(65, 75, 85), episode = "age_episode")
        sp$age_band <- bands[sp$age_episode]
        age_flow[[cc]] <- sp %>% group_by(age_band) %>% summarise(persons = n_distinct(subject_id), intervals = n(),
            deaths = sum(interval_event), .groups = "drop") %>% mutate(cohort = cc)
        for (lev in 2:5) sp[[paste0("srh", lev)]] <- as.numeric(sp$srh == lev)
        base <- character()
        for (nm in c("H_A", "D_A", "adl_count", "adl_count_nl", "iadl_count", "iadl_count_nl", paste0("srh",
            2:5))) for (bb in bands) {
            nn <- paste(nm, bb, sep = "__")
            sp[[nn]] <- ifelse(sp$age_band == bb, sp[[nm]], 0)
            base <- c(base, nn)
        }
        sp$sex_numeric <- as.numeric(factor(sp$sex_baseline)) - 1
        base <- c(base, "sex_numeric", "education_z", "entry_calendar_year_c", "recent_gap_c", "remote_gap_c",
            clinical)
        rec <- paste("recent", bands, sep = "__")
        rem <- paste("remote", bands, sep = "__")
        for (hh in c("recent", "remote")) for (bb in bands) sp[[paste(hh, bb, sep = "__")]] <- ifelse(sp$age_band ==
            bb, sp[[hh]], 0)
        allcols <- c(base, rec, rem)
        x <- as.matrix(sp[, allcols])
        sdx <- apply(x, 2, sd)
        constant <- allcols[!is.finite(sdx) | sdx < 1e-10]
        variable <- setdiff(allcols, constant)
        x <- scale(as.matrix(sp[, variable]), center = TRUE, scale = TRUE)
        q <- qr(x, tol = 1e-09)
        retained <- variable[sort(q$pivot[seq_len(q$rank)])]
        removed <- setdiff(allcols, retained)
        removed_rows[[cc]] <- data.frame(cohort = rep(cc, length(removed)), term = removed, reason = as.character(ifelse(removed %in%
            constant, "constant", "outcome_free_linear_alias")))
        identifiable <- all(c(rec, rem) %in% retained)
        for (mm in c("recent_only", "recent_plus_remote")) {
            key <- paste(cc, mm, sep = "_")
            vars <- setdiff(retained, if (mm == "recent_only")
                rem
            else character())
            if (!identifiable) {
                statuses[[key]] <- data.frame(cohort = cc, model = mm, success = FALSE, n = nrow(dd),
                  persons = n_distinct(dd$subject_id), deaths = sum(dd$interval_event), reason = "At least one age-specific history is constant/aliased; specification retained as not estimable")
                next
            }
            form <- as.formula(paste("Surv(interval_start_age,interval_end_age,interval_event)~", paste(vars,
                collapse = "+")))
            warns <- character()
            fit <- withCallingHandlers(tryCatch(coxph(form, data = sp, ties = "efron", id = subject_id,
                robust = TRUE, control = coxph.control(iter.max = 50), na.action = na.fail, model = FALSE,
                x = FALSE, y = FALSE), error = function(e) e), warning = function(w) {
                warns <<- c(warns, conditionMessage(w))
                invokeRestart("muffleWarning")
            })
            success <- !inherits(fit, "error") && all(is.finite(coef(fit))) && all(is.finite(vcov(fit))) &&
                !any(grepl("converg|infinite|singular", warns, ignore.case = TRUE))
            reason <- if (inherits(fit, "error"))
                conditionMessage(fit)
            else paste(warns, collapse = " | ")
            statuses[[key]] <- data.frame(cohort = cc, model = mm, success, n = nrow(dd), persons = n_distinct(dd$subject_id),
                deaths = sum(dd$interval_event), reason)
            if (!success)
                next
            b <- coef(fit)
            V <- vcov(fit)
            terms <- if (mm == "recent_only")
                rec
            else c(rec, rem)
            se <- sqrt(diag(V)[terms])
            p <- 2 * pnorm(-abs(b[terms] / se))
            ee <- data.frame(cohort = cc, model = mm, history = sub("__.*", "", terms), age_band = sub(".*__",
                "", terms), beta = unname(b[terms]), se = unname(se), HR = exp(unname(b[terms])), ci_low = exp(unname(b[terms]) -
                1.96 * se), ci_high = exp(unname(b[terms]) + 1.96 * se), p = unname(p))
            ee$p_holm_four_age_bands <- NA_real_
            for (hh in unique(ee$history)) ee$p_holm_four_age_bands[ee$history == hh] <- p.adjust(ee$p[ee$history ==
                hh], "holm")
            estimates[[key]] <- ee
            if (mm == "recent_plus_remote") {
                z <- b[rem]
                S <- V[rem, rem, drop = FALSE]
                valid_test <- qr(S)$rank == length(rem)
                W <- if (valid_test)
                  as.numeric(crossprod(z, solve(S, z)))
                else NA_real_
                joint_tests[[cc]] <- data.frame(cohort = cc, test = "all_four_remote_history_coefficients_zero",
                  df = 4L, Wald = W, p = if (valid_test)
                    pchisq(W, 4, lower.tail = FALSE)
                  else NA_real_)
                rr <- cor(dd$recent, dd$remote)
                diagnostics[[cc]] <- data.frame(cohort = cc, recent_remote_correlation = rr, pair_only_VIF = if (is.finite(rr) &&
                  abs(rr) < 1)
                  1 / (1 - rr^2)
                else Inf, recent_gap_p25 = quantile(dd$recent_gap, 0.25), recent_gap_median = median(dd$recent_gap),
                  recent_gap_p75 = quantile(dd$recent_gap, 0.75), remote_mean_age_p25 = quantile(dd$remote_gap,
                    0.25), remote_mean_age_median = median(dd$remote_gap), remote_mean_age_p75 = quantile(dd$remote_gap,
                    0.75), full_design_condition_number = kappa(x, exact = FALSE), interpretation = "Row-level correlation/pair VIF are descriptive and do not replace risk-set information or full coefficient uncertainty")
            }
            saveRDS(list(formula = deparse(form), coefficients = b, robust_vcov = V, iterations = fit$iter,
                n = nrow(dd), events = sum(dd$interval_event)), file.path(out, paste0("model_summary_",
                key, ".rds")))
        }
        write(bind_rows(statuses), "02_model_status.csv")
    }
    write(bind_rows(age_flow), "01_sample_by_attained_age.csv")
    write(bind_rows(removed_rows), "01_constant_or_aliased_terms.csv")
    write(bind_rows(diagnostics), "02_history_time_and_collinearity.csv")
    write(bind_rows(estimates), "03_recent_remote_history_estimates.csv")
    tt <- bind_rows(joint_tests)
    if (nrow(tt)) {
        tt$role <- ifelse(tt$cohort == "ELSA", "annual_date_sensitivity", "primary_mortality")
        tt$p_BH_three_main_cohorts <- NA_real_
        take <- tt$cohort %in% c("HRS", "MHAS", "SHARE")
        if (sum(take) == 3)
            tt$p_BH_three_main_cohorts[take] <- p.adjust(tt$p[take], "BH")
        write(tt, "03_remote_history_joint_tests.csv")
    }
    integrity <- data.frame(input = names(paths), before = hash_before, after = unname(tools::md5sum(paths)))
    integrity$unchanged <- integrity$before == integrity$after
    write(integrity, "04_inputs_unchanged.csv")
    stopifnot(all(integrity$unchanged))
    writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
    ss <- bind_rows(statuses)
    paired <- ss %>% group_by(cohort) %>% summarise(models = n(), same_intervals = n_distinct(n) == 1,
        same_person_count = n_distinct(persons) == 1, same_event_count = n_distinct(deaths) == 1, .groups = "drop")
    write(paired, "04_paired_model_sample_checks.csv")
    stopifnot(all(paired$models == 2), all(paired$same_intervals), all(paired$same_person_count), all(paired$same_event_count))
    writeLines("Completed.", file.path(out, "RECENT_EARLIER_MODELS_FINISHED.txt"))
    if (nrow(tt))
        NULL
})
