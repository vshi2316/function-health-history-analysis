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
    pkgs <- c("data.table", "dplyr", "survival")
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing))
        stop("Install packages first: ", paste(missing, collapse = ", "))
    suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(survival)
    })
    data_root <- config$data_root
    clinical_dir <- file.path(config$result_root, "mortality_clinical")
    input_paths <- c(clinical_data = file.path(clinical_dir, "audited_current_clinical_input.rds"))
    if (any(!file.exists(input_paths)))
        stop("Missing current-component clinical inputs.")
    B <- 1000L
    seed <- 20261211L
    out_dir <- file.path(config$result_root, "mortality_absolute_risk")
    dir.create(out_dir, recursive = TRUE)
    write_csv <- function(x, nm) fwrite(as.data.frame(x), file.path(out_dir, nm), na = "")
    md5_before <- unname(tools::md5sum(input_paths))
    write_csv(data.frame(input = names(input_paths), path = unname(input_paths), md5 = md5_before), "00_input_lineage.csv")
    dat <- as.data.frame(readRDS(input_paths[["clinical_data"]]))
    need <- c("cohort", "subject_id", "wave", "prior_n", "interval_start_age", "interval_end_age", "interval_event",
        "X_F", "H_F", "D_F", "H_A", "D_A", "sex_baseline", "education_z", "calendar_year_c", "gap_years",
        "adl_count", "iadl_count", "srh", "hypertension", "diabetes", "stroke", "current_smoking")
    if (any(!need %in% names(dat)))
        stop("Missing clinical input fields: ", paste(setdiff(need, names(dat)), collapse = ", "))
    endpoints <- dat %>% group_by(cohort, subject_id) %>% summarise(endpoint_age = max(interval_end_age),
        endpoint_event = any(interval_event), event_rows = sum(interval_event), event_age = if (any(interval_event))
            max(interval_end_age[as.logical(interval_event)])
        else NA_real_, .groups = "drop")
    if (any(endpoints$event_rows > 1 | (is.finite(endpoints$event_age) & abs(endpoints$event_age - endpoints$endpoint_age) >
        1e-08)))
        stop("Nonterminal or repeated death events in source data.")
    lm <- dat %>% filter(interval_start_age >= 50, prior_n >= 1) %>% group_by(cohort, subject_id) %>%
        slice_min(interval_start_age, n = 1, with_ties = FALSE) %>% ungroup() %>% left_join(endpoints,
        by = c("cohort", "subject_id")) %>% mutate(followup = endpoint_age - interval_start_age, time5 = pmin(followup,
        5), event5 = as.integer(endpoint_event & followup <= 5), observed5 = event5 == 1L | followup >=
        5)
    if (any(lm$followup <= 0) || anyDuplicated(lm[c("cohort", "subject_id")]))
        stop("Invalid one-person landmark construction.")
    age_flow <- bind_rows(lapply(c("50_le_age_le_64", "50_le_age_lt_65", "64_lt_age_lt_65_added"), function(rule) {
        take <- switch(rule, `50_le_age_le_64` = lm$interval_start_age <= 64, `50_le_age_lt_65` = lm$interval_start_age <
            65, `64_lt_age_lt_65_added` = lm$interval_start_age > 64 & lm$interval_start_age < 65)
        lm[take, ] %>% group_by(cohort) %>% summarise(participants = n(), deaths5 = sum(event5), censored_before5 = sum(!observed5),
            median_followup = median(followup), .groups = "drop") %>% mutate(age_rule = rule)
    }))
    write_csv(age_flow, "01_age_boundary_and_events.csv")
    lm <- as.data.frame(lm[lm$interval_start_age < 65, ])
    required_finite <- c("time5", "event5", "interval_start_age", "H_F", "X_F", "H_A", "D_A", "sex_baseline",
        "education_z", "calendar_year_c", "gap_years")
    if (any(!is.finite(as.matrix(lm[, required_finite]))))
        stop("Nonfinite original landmark covariates.")
    if (max(abs(lm$X_F - lm$H_F - lm$D_F)) > 1e-08)
        stop("X=H+D failed.")
    lm$current_complete <- is.finite(lm$adl_count) & is.finite(lm$iadl_count) & is.finite(lm$srh)
    clinical_names <- c("hypertension", "diabetes", "stroke", "current_smoking")
    lm$clinical_complete4 <- rowSums(is.finite(as.matrix(lm[, clinical_names]))) == length(clinical_names)
    if (any(lm$current_complete & !lm$srh %in% 1:5))
        stop("Unexpected SRH codes.")
    saveRDS(lm, file.path(out_dir, "age50_under65_landmarks.rds"))
    rm(dat, endpoints)
    invisible(gc())
    rcs3 <- function(x, k) (pmax(x - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(x - k[2], 0)^3 +
        (k[2] - k[1]) / (k[3] - k[2]) * pmax(x - k[3], 0)^3) / (k[3] - k[1])^2
    count_spec <- function(x) {
        x <- x[is.finite(x)]
        pos <- x[x > 0]
        if (!length(pos))
            return(list(type = "constant", k = rep(NA_real_, 3)))
        k <- c(0, unname(quantile(pos, c(0.5, 0.9))))
        if (k[3] <= k[2])
            k[3] <- max(pos)
        list(type = if (all(diff(k) > 0)) "rcs3" else "linear", k = k)
    }
    covered <- function(h, h_low, h_high) {
        if (length(h) < 30 || !is.finite(h_low) || h_high <= h_low)
            return(FALSE)
        q <- unname(quantile(h, c(0.05, 0.95)))
        h_low >= q[1] - 1e-08 && h_high <= q[2] + 1e-08 && sum(abs(h - h_low) <= 0.25) >= 20 && sum(abs(h -
            h_high) <= 0.25) >= 20
    }
    fit_model <- function(d, formula, point = FALSE) {
        warnings <- character()
        fit <- withCallingHandlers(tryCatch(coxph(formula, data = d, ties = "efron", model = TRUE, x = point,
            y = TRUE, na.action = na.fail, control = coxph.control(iter.max = 50)), error = function(e) e),
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            })
        ok <- !inherits(fit, "error") && all(is.finite(coef(fit))) && all(is.finite(vcov(fit))) && !any(grepl("converg|infinite|singular",
            warnings, ignore.case = TRUE))
        list(ok = ok, fit = fit, warnings = paste(warnings, collapse = " | "), error = if (inherits(fit,
            "error")) conditionMessage(fit) else "")
    }
    risk_pair <- function(fit, target, h_low, h_high) {
        bh <- basehaz(fit, centered = FALSE)
        j <- which(bh$time <= 5)
        if (!length(j) || !nrow(target))
            stop("Risk estimate lacks a supported target or baseline hazard.")
        h0 <- tail(bh$hazard[j], 1)
        lp0 <- as.numeric(predict(fit, newdata = target, type = "lp", reference = "zero")) - unname(coef(fit)["H_F"]) *
            target$H_F
        r_low <- mean(-expm1(-h0 * exp(lp0 + coef(fit)["H_F"] * h_low)))
        r_high <- mean(-expm1(-h0 * exp(lp0 + coef(fit)["H_F"] * h_high)))
        c(risk_low = r_low, risk_high = r_high, risk_difference_per1000 = 1000 * (r_high - r_low))
    }
    models <- c("score_all", "score_current_complete", "components_current_complete", "components_clinical_base",
        "components_clinical_adjusted")
    cohorts <- c("HRS", "MHAS", "SHARE", "ELSA")
    point_rows <- list()
    status_rows <- list()
    boot_rows <- list()
    support_rows <- list()
    reference_rows <- list()
    knot_rows <- list()
    sample_rows <- list()
    ph_rows <- list()
    formula_rows <- list()
    validation_rows <- list()
    pair_rows <- list()
    for (cc in cohorts) {
        d <- lm[lm$cohort == cc, ]
        d$row_id <- seq_len(nrow(d))
        qx <- unname(quantile(d$X_F, c(0.25, 0.5, 0.75)))
        central <- d$X_F >= qx[1] & d$X_F <= qx[3]
        hh <- unname(quantile(d$H_F[central], c(0.25, 0.75)))
        breaks <- unique(unname(quantile(d$X_F[central], seq(0, 1, length.out = 6))))
        if (length(breaks) < 2)
            stop("Central current-score range is constant: ", cc)
        d$x_stratum <- as.integer(cut(d$X_F, breaks = breaks, include.lowest = TRUE))
        d$current_profile <- paste(d$adl_count, d$iadl_count, d$srh, sep = ":")
        age_k <- unname(quantile(d$interval_start_age, c(0.1, 0.5, 0.9)))
        x_k <- unname(quantile(d$X_F, c(0.1, 0.5, 0.9)))
        if (any(diff(age_k) <= 0) || any(diff(x_k) <= 0))
            stop("Tied age/current-score knots: ", cc)
        d$age_c <- d$interval_start_age - 60
        d$age_nl <- rcs3(d$interval_start_age, age_k)
        d$X_nl <- rcs3(d$X_F, x_k)
        d$sex_f <- factor(d$sex_baseline)
        d$gap_c <- d$gap_years - median(d$gap_years)
        d$year_c <- d$calendar_year_c
        component_terms <- character()
        for (nm in c("adl_count", "iadl_count")) {
            ks <- count_spec(d[[nm]][d$current_complete])
            knot_rows[[paste(cc, nm)]] <- data.frame(cohort = cc, variable = nm, type = ks$type, k1 = ks$k[1],
                k2 = ks$k[2], k3 = ks$k[3])
            if (ks$type != "constant")
                component_terms <- c(component_terms, nm)
            if (ks$type == "rcs3") {
                d[[paste0(nm, "_nl")]] <- rcs3(d[[nm]], ks$k)
                component_terms <- c(component_terms, paste0(nm, "_nl"))
            }
        }
        for (level in 2:5) d[[paste0("srh", level)]] <- as.numeric(d$srh == level)
        component_terms <- c(component_terms, paste0("srh", 2:5))
        for (nm in c("age", "X_F")) {
            k <- if (nm == "age")
                age_k
            else x_k
            knot_rows[[paste(cc, nm)]] <- data.frame(cohort = cc, variable = nm, type = "rcs3", k1 = k[1],
                k2 = k[2], k3 = k[3])
        }
        reference_rows[[cc]] <- data.frame(cohort = cc, X_p25 = qx[1], X_median = qx[2], X_p75 = qx[3],
            H_low = hh[1], H_high = hh[2], X_strata = length(breaks) - 1L, central_n = sum(central),
            D_low_at_Xmedian = qx[2] - hh[1], D_high_at_Xmedian = qx[2] - hh[2])
        settings <- list()
        for (mm in models) {
            sample <- switch(mm, score_all = rep(TRUE, nrow(d)), score_current_complete = d$current_complete,
                components_current_complete = d$current_complete, components_clinical_base = d$current_complete &
                  d$clinical_complete4, components_clinical_adjusted = d$current_complete & d$clinical_complete4)
            strata <- sort(unique(d$x_stratum[central & sample & !is.na(d$x_stratum)]))
            supported <- integer()
            for (ss in strata) {
                h <- d$H_F[sample & central & d$x_stratum %in% ss]
                good <- covered(h, hh[1], hh[2])
                if (good)
                  supported <- c(supported, ss)
                qs <- unname(quantile(h, c(0.05, 0.95)))
                support_rows[[paste(cc, mm, "X", ss)]] <- data.frame(cohort = cc, model = mm, support_dimension = "current_score_interval",
                  stratum = as.character(ss), X_low = breaks[ss], X_high = breaks[ss + 1], n = length(h),
                  H_p05 = qs[1], H_p95 = qs[2], near_H_low = sum(abs(h - hh[1]) <= 0.25), near_H_high = sum(abs(h -
                    hh[2]) <= 0.25), supported = good)
            }
            target <- sample & central & d$x_stratum %in% supported
            if (mm != "score_all") {
                profiles <- unique(d$current_profile[sample & central])
                supported_profiles <- character()
                for (pp in profiles) {
                  keep <- sample & central & d$current_profile == pp
                  h <- d$H_F[keep]
                  good <- covered(h, hh[1], hh[2])
                  if (good)
                    supported_profiles <- c(supported_profiles, pp)
                  qs <- unname(quantile(h, c(0.05, 0.95)))
                  support_rows[[paste(cc, mm, "profile", pp)]] <- data.frame(cohort = cc, model = mm,
                    support_dimension = "exact_current_ADL_IADL_SRH", stratum = pp, X_low = min(d$X_F[keep]),
                    X_high = max(d$X_F[keep]), n = length(h), H_p05 = qs[1], H_p95 = qs[2], near_H_low = sum(abs(h -
                      hh[1]) <= 0.25), near_H_high = sum(abs(h - hh[2]) <= 0.25), supported = good)
                }
                target <- target & d$current_profile %in% supported_profiles
            }
            fixed <- sample & abs(d$X_F - qx[2]) <= 1e-08
            fixed_ok <- grepl("^score", mm) && covered(d$H_F[fixed], hh[1], hh[2])
            nuisance <- c("age_c", "age_nl", "sex_f", "education_z", "year_c", "H_A", "D_A", "gap_c")
            current_terms <- if (grepl("^score", mm))
                c("X_F", "X_nl")
            else component_terms
            terms <- c("H_F", current_terms, nuisance, if (mm == "components_clinical_adjusted") clinical_names)
            form <- as.formula(paste("Surv(time5,event5)~", paste(terms, collapse = "+")))
            settings[[mm]] <- list(sample = sample, target = target, fixed = fixed, fixed_ok = fixed_ok,
                formula = form)
            formula_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, formula = paste(deparse(form),
                collapse = " "))
            sample_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, participants = sum(sample),
                deaths5 = sum(d$event5[sample]), censored_before5 = sum(!d$observed5[sample]), target_n = sum(target),
                target_fraction = sum(target) / sum(sample), fixed_X_n = sum(fixed), fixed_X_supported = fixed_ok)
            ans <- fit_model(d[sample, ], form, point = TRUE)
            status_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, success = ans$ok, warnings = ans$warnings,
                error = ans$error)
            write_csv(bind_rows(status_rows), "02_model_status.csv")
            if (!ans$ok)
                next
            fit <- ans$fit
            saveRDS(list(coefficients = coef(fit), vcov = vcov(fit), baseline_hazard = basehaz(fit, centered = FALSE),
                formula = paste(deparse(form), collapse = " "), n = sum(sample), events5 = sum(d$event5[sample])),
                file.path(out_dir, paste0("model_summary_", cc, "_", mm, ".rds")))
            zz <- tryCatch(cox.zph(fit), error = function(e) e)
            if (!inherits(zz, "error"))
                ph_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, term = rownames(zz$table),
                  as.data.frame(zz$table), row.names = NULL)
            for (estimand in c("standardized_current_profiles", "fixed_median_X")) {
                isfixed <- estimand == "fixed_median_X"
                if (isfixed && !grepl("^score", mm))
                  next
                supported_target <- if (isfixed)
                  fixed_ok
                else sum(target) > 0
                t <- d[if (isfixed)
                  fixed
                else target, ]
                if (isfixed && nrow(t)) {
                  t$X_F <- qx[2]
                  t$X_nl <- rcs3(t$X_F, x_k)
                  t$D_F <- t$X_F - t$H_F
                }
                rr <- if (supported_target)
                  risk_pair(fit, t, hh[1], hh[2])
                else setNames(rep(NA_real_, 3), c("risk_low", "risk_high", "risk_difference_per1000"))
                point_rows[[paste(cc, mm, estimand)]] <- data.frame(cohort = cc, model = mm, estimand,
                  target_n = if (supported_target)
                    nrow(t)
                  else 0, supported = supported_target, H_low = hh[1], H_high = hh[2], t(rr))
                if (supported_target && !isfixed) {
                  one <- t[1, , drop = FALSE]
                  one$H_F <- hh[1]
                  one$D_F <- one$X_F - one$H_F
                  bh <- basehaz(fit, centered = FALSE)
                  h0 <- tail(bh$hazard[bh$time <= 5], 1)
                  manual <- -expm1(-h0 * exp(as.numeric(predict(fit, one, type = "lp", reference = "zero"))))
                  official <- 1 - as.numeric(summary(survfit(fit, newdata = one), times = 5, extend = TRUE)$surv)[1]
                  validation_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, manual_risk = manual,
                    survival_package_risk = official, absolute_error = abs(manual - official))
                  if (!is.finite(official) || abs(manual - official) > 1e-07)
                    stop("Absolute-risk calculation verification failed.")
                }
            }
            rm(fit, ans)
            invisible(gc())
        }
        for (pair in list(c("score_current_complete", "components_current_complete"), c("components_clinical_base",
            "components_clinical_adjusted"))) {
            pair_rows[[paste(cc, pair[1])]] <- data.frame(cohort = cc, pair = paste(pair, collapse = " vs "),
                same_sample = identical(settings[[pair[1]]]$sample, settings[[pair[2]]]$sample), same_standardization_target = identical(settings[[pair[1]]]$target,
                  settings[[pair[2]]]$target))
        }
        write_csv(bind_rows(point_rows), "02_point_risks.csv")
        write_csv(bind_rows(sample_rows), "01_model_samples_and_targets.csv")
        write_csv(bind_rows(support_rows), "01_empirical_support.csv")
        set.seed(seed + match(cc, cohorts))
        for (b in seq_len(B)) {
            ix <- sample.int(nrow(d), nrow(d), replace = TRUE)
            bd <- d[ix, , drop = FALSE]
            for (mm in models) {
                s <- settings[[mm]]
                train <- bd[s$sample[ix], , drop = FALSE]
                ans <- fit_model(train, s$formula)
                for (estimand in c("standardized_current_profiles", "fixed_median_X")) {
                  isfixed <- estimand == "fixed_median_X"
                  if (isfixed && !grepl("^score", mm))
                    next
                  eligible <- if (isfixed)
                    s$fixed_ok
                  else any(s$target)
                  if (!eligible)
                    next
                  t <- bd[if (isfixed)
                    s$fixed[ix]
                  else s$target[ix], , drop = FALSE]
                  if (isfixed && nrow(t)) {
                    t$X_F <- qx[2]
                    t$X_nl <- rcs3(t$X_F, x_k)
                    t$D_F <- t$X_F - t$H_F
                  }
                  rr <- if (ans$ok && nrow(t))
                    tryCatch(risk_pair(ans$fit, t, hh[1], hh[2]), error = function(e) e)
                  else NULL
                  valid <- !is.null(rr) && !inherits(rr, "error") && all(is.finite(rr))
                  reason <- if (inherits(rr, "error"))
                    conditionMessage(rr)
                  else if (!ans$ok)
                    paste(ans$error, ans$warnings)
                  else if (!nrow(t))
                    "Empty resampled target"
                  else ""
                  if (!valid)
                    rr <- setNames(rep(NA_real_, 3), c("risk_low", "risk_high", "risk_difference_per1000"))
                  boot_rows[[paste(cc, b, mm, estimand)]] <- data.frame(cohort = cc, replicate = b, model = mm,
                    estimand, valid, target_n = nrow(t), t(rr), reason)
                }
            }
            if (b %% 25 == 0 || b == B) {
                write_csv(bind_rows(boot_rows), "03_bootstrap_draws.csv")
                invisible(gc())
            }
        }
    }
    points <- bind_rows(point_rows)
    boots <- bind_rows(boot_rows)
    results <- bind_rows(lapply(seq_len(nrow(points)), function(i) {
        r <- points[i, ]
        bb <- boots[boots$cohort == r$cohort & boots$model == r$model & boots$estimand == r$estimand &
            boots$valid, ]
        enough <- r$supported && nrow(bb) >= max(200, ceiling(0.9 * B))
        for (metric in c("risk_low", "risk_high", "risk_difference_per1000")) {
            ci <- if (enough)
                unname(quantile(bb[[metric]], c(0.025, 0.975)))
            else c(NA_real_, NA_real_)
            r[[paste0(metric, "_ci_low")]] <- ci[1]
            r[[paste0(metric, "_ci_high")]] <- ci[2]
        }
        r$bootstrap_requested <- B
        r$bootstrap_valid <- nrow(bb)
        r$bootstrap_valid_fraction <- nrow(bb) / B
        r$status <- if (!r$supported)
            "unsupported_history_contrast"
        else if (!enough)
            "bootstrap_CI_not_established"
        else "estimated"
        r
    }))
    write_csv(results, "04_conditional_five_year_risks.csv")
    write_csv(results %>% filter(estimand == "standardized_current_profiles"), "04_standardized_risks_primary.csv")
    write_csv(results %>% filter(estimand == "fixed_median_X"), "04_fixed_current_score_secondary.csv")
    write_csv(bind_rows(knot_rows), "01_fixed_knots.csv")
    write_csv(bind_rows(reference_rows), "01_reference_contrasts.csv")
    write_csv(bind_rows(formula_rows), "02_model_formulas.csv")
    write_csv(bind_rows(ph_rows), "02_PH_diagnostics.csv")
    write_csv(bind_rows(validation_rows), "02_absolute_risk_calculation_checks.csv")
    pairs <- bind_rows(pair_rows)
    write_csv(pairs, "02_matched_person_and_target_checks.csv")
    if (!all(pairs$same_sample & pairs$same_standardization_target))
        stop("Paired model samples/targets differ.")
    md5_after <- unname(tools::md5sum(input_paths))
    integrity <- data.frame(input = names(input_paths), before = md5_before, after = md5_after, unchanged = md5_before ==
        md5_after)
    write_csv(integrity, "04_inputs_unchanged.csv")
    if (!all(integrity$unchanged))
        stop("An input changed during the run.")
    writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"), useBytes = TRUE)
    marker <- "ABSOLUTE_RISK_COMPLETE.txt"
    writeLines("Completed.", file.path(out_dir, marker), useBytes = TRUE)
})
