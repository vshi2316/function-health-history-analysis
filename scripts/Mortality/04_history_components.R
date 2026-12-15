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
    input_paths <- c(dynamic = file.path(config$result_root, "mortality_nonlinearity/audited_dynamic_input.rds"),
        qualifying = file.path(config$result_root, "mortality_nonlinearity/qualifying_joint_visits.rds"),
        longitudinal = config$longitudinal, domain = config$domain)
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
    out_dir <- file.path(config$result_root, "mortality_components")
    dir.create(out_dir, recursive = TRUE)
    write_csv <- function(x, name) data.table::fwrite(as.data.frame(x), file.path(out_dir, name), na = "")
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
    dat <- readRDS(input_paths[["dynamic"]])
    v <- readRDS(input_paths[["qualifying"]])
    long0 <- as.data.frame(readRDS(input_paths[["longitudinal"]]))
    domain_path <- config$domain
    if (!file.exists(domain_path))
        stop("Missing original component reference: ", domain_path)
    domain_md5_before <- unname(tools::md5sum(domain_path))
    domain <- as.data.frame(readRDS(domain_path))
    component_parameters <- domain %>% group_by(cohort) %>% summarise(adl_mean = mean(adl_count, na.rm = TRUE),
        adl_sd = sd(adl_count, na.rm = TRUE), iadl_mean = mean(iadl_count, na.rm = TRUE), iadl_sd = sd(iadl_count,
            na.rm = TRUE), srh_mean = mean(self_rated_health, na.rm = TRUE), srh_sd = sd(self_rated_health,
            na.rm = TRUE), .groups = "drop")
    write_csv(component_parameters, "04_original_component_standardization.csv")
    ll <- long0 %>% select(cohort, adl_count, iadl_count, self_rated_health, functional_score_v1) %>%
        left_join(component_parameters, by = "cohort")
    ll$reconstructed <- rowMeans(cbind((ll$adl_count - ll$adl_mean) / ll$adl_sd, (ll$iadl_count - ll$iadl_mean) / ll$iadl_sd,
        (ll$self_rated_health - ll$srh_mean) / ll$srh_sd), na.rm = TRUE)
    scale_check <- ll %>% group_by(cohort) %>% summarise(rows = n(), compared = sum(is.finite(functional_score_v1) &
        is.finite(reconstructed)), max_error = max(abs(functional_score_v1 - reconstructed), na.rm = TRUE),
        .groups = "drop")
    write_csv(scale_check, "04_original_score_reconstruction.csv")
    if (any(!is.finite(scale_check$max_error) | scale_check$max_error > 1e-08))
        stop("Original component scaling was not reproduced; do not fit alternative scores.")
    rm(ll, domain, long0)
    invisible(gc())
    v <- v %>% left_join(component_parameters, by = "cohort") %>% mutate(activity_raw = ifelse(is.finite(adl_count) &
        is.finite(iadl_count), ((adl_count - adl_mean) / adl_sd + (iadl_count - iadl_mean) / iadl_sd) / 2,
        NA_real_))
    if (any(is.finite(v$srh) & !(v$srh %in% 1:5)))
        stop("Unexpected SRH levels; inspect coding.")
    alt_scale <- v %>% group_by(cohort, subject_id) %>% slice_head(n = 1) %>% ungroup() %>% group_by(cohort) %>%
        summarise(activity_entry_mean = mean(activity_raw, na.rm = TRUE), activity_entry_sd = sd(activity_raw,
            na.rm = TRUE), srh_entry_mean = mean(srh, na.rm = TRUE), srh_entry_sd = sd(srh, na.rm = TRUE),
            activity_entry_n = sum(is.finite(activity_raw)), srh_entry_n = sum(is.finite(srh)), .groups = "drop")
    if (any(alt_scale$activity_entry_sd <= 0 | alt_scale$srh_entry_sd <= 0))
        stop("Degenerate alternative score.")
    write_csv(alt_scale, "04_alternative_entry_scaling.csv")
    v <- v %>% left_join(alt_scale, by = "cohort") %>% group_by(cohort, subject_id) %>% arrange(interview_date,
        wave, .by_group = TRUE) %>% mutate(activity_complete = is.finite(activity_raw), srh_complete = is.finite(srh),
        all_activity_through_current = cumall(activity_complete), all_components_through_current = cumall(activity_complete &
            srh_complete), H_activity_raw = lag(cumsum(ifelse(activity_complete, activity_raw, 0))) / pmax(prior_n_check,
            1), H_srh_raw = lag(cumsum(ifelse(srh_complete, srh, 0))) / pmax(prior_n_check, 1), X_activity = (activity_raw -
            activity_entry_mean) / activity_entry_sd, H_activity = (H_activity_raw - activity_entry_mean) / activity_entry_sd,
        H_srh = (H_srh_raw - srh_entry_mean) / srh_entry_sd) %>% ungroup()
    extra <- v %>% select(cohort, subject_id, wave, X_activity, H_activity, H_srh, all_activity_through_current,
        all_components_through_current)
    if (anyDuplicated(extra[c("cohort", "subject_id", "wave")]))
        stop("Duplicated alternative-history keys.")
    dat <- dat %>% left_join(extra, by = c("cohort", "subject_id", "wave"))
    if (anyNA(dat$all_activity_through_current) || anyNA(dat$all_components_through_current))
        stop("Incomplete join of alternative histories.")
    availability <- bind_rows(lapply(c("original", "complete_activity_history", "complete_all_components_history"),
        function(ss) {
            d <- switch(ss, original = dat, complete_activity_history = dat[dat$all_activity_through_current,
                ], complete_all_components_history = dat[dat$all_components_through_current, ])
            d %>% group_by(cohort) %>% summarise(intervals = n(), subjects = n_distinct(subject_id),
                deaths = sum(interval_event), intervals_under65 = sum(interval_start_age < 65), .groups = "drop") %>%
                mutate(sample = ss)
        }))
    write_csv(availability, "04_component_sample_flow.csv")
    write_csv(v %>% group_by(cohort) %>% summarise(qualifying_visits = n(), missing_activity = sum(!activity_complete),
        missing_srh = sum(!srh_complete), .groups = "drop"), "04_history_component_availability.csv")
    rm(v, extra)
    invisible(gc())
    saveRDS(dat, file.path(out_dir, "audited_component_input.rds"))
    choose_knots <- function(x) {
        x <- x[is.finite(x)]
        k <- unname(quantile(x, c(0.1, 0.5, 0.9)))
        rule <- "p10_p50_p90"
        if (any(diff(k) <= 0)) {
            floor_value <- min(x)
            pos <- x[x > floor_value]
            if (!length(pos))
                stop("No positive activity-score variation.")
            k <- c(floor_value, unname(quantile(pos, c(0.5, 0.9))))
            rule <- "floor_positive_p50_positive_p90"
        }
        if (any(diff(k) <= 0))
            stop("Insufficient distinct scores for the predefined spline rule.")
        list(k = k, rule = rule)
    }
    knot_rows <- list()
    for (cc in fit_cohorts) {
        dd <- dat[dat$cohort == cc, ]
        for (score in c("original", "activity")) {
            xx <- if (score == "original")
                dd$X_F
            else dd$X_activity[dd$all_activity_through_current]
            kk <- choose_knots(xx)
            knot_rows[[paste(cc, score)]] <- data.frame(cohort = cc, score, knot_rule = kk$rule, k1 = kk$k[1],
                k2 = kk$k[2], k3 = kk$k[3], floor_fraction = mean(xx == min(xx)))
        }
    }
    knots2 <- bind_rows(knot_rows)
    write_csv(knots2, "05_score_knots.csv")
    variants2 <- c("original_activity_sample", "activity_no_srh", "original_complete_sample", "activity_complete_sample",
        "activity_and_srh")
    all_est2 <- list()
    all_tests2 <- list()
    all_status2 <- list()
    sample_keys <- list()
    wald2 <- function(fit, terms, difference = FALSE) {
        b <- coef(fit)
        V <- vcov(fit)
        ix <- match(terms, names(b))
        if (anyNA(ix))
            stop("Missing Wald terms.")
        L <- diag(length(b))[ix, , drop = FALSE]
        if (difference)
            L <- L[-1, , drop = FALSE] - matrix(L[1, ], nrow(L) - 1L, ncol(L), byrow = TRUE)
        z <- as.vector(L %*% b)
        S <- L %*% V %*% t(L)
        if (qr(S)$rank != nrow(S))
            return(c(statistic = NA_real_, df = nrow(S), p = NA_real_))
        W <- as.numeric(crossprod(z, solve(S, z)))
        c(statistic = W, df = length(z), p = pchisq(W, length(z), lower.tail = FALSE))
    }
    for (cc in fit_cohorts) {
        dd <- as.data.frame(dat[dat$cohort == cc, ])
        dd$gap_c <- dd$gap_years - median(dd$gap_years)
        for (variant in variants2) {
            activity_sample <- variant %in% c("original_activity_sample", "activity_no_srh")
            d <- dd[if (activity_sample)
                dd$all_activity_through_current
            else dd$all_components_through_current, ]
            original <- grepl("^original", variant)
            d$X_model <- if (original)
                d$X_F
            else d$X_activity
            d$H_model <- if (original)
                d$H_F
            else d$H_activity
            kr <- knots2[knots2$cohort == cc & knots2$score == if (original)
                "original"
            else "activity", ]
            kk <- as.numeric(unlist(kr[, c("k1", "k2", "k3")], use.names = FALSE))
            d$X_nl <- rcs3(d$X_model, kk)
            cols <- c("subject_id", "interval_start_age", "interval_end_age", "interval_event", "H_A",
                "D_A", "X_model", "X_nl", "H_model", "gap_c", "sex_baseline", "education_z", "entry_calendar_year_c",
                "srh", "H_srh")
            sp <- survSplit(Surv(interval_start_age, interval_end_age, interval_event) ~ ., data = d[,
                cols], cut = c(65, 75, 85), episode = "age_episode")
            sp$age_band <- band_levels[sp$age_episode]
            sp$sex_f <- factor(sp$sex_baseline)
            components <- c("H_A", "D_A", "X_model", "X_nl", "H_model")
            if (variant == "activity_and_srh") {
                for (level in 2:5) sp[[paste0("current_srh", level)]] <- as.numeric(sp$srh == level)
                components <- c(components, paste0("current_srh", 2:5), "H_srh")
            }
            model_terms <- character()
            for (cmp in components) for (bb in band_levels) {
                nm <- paste(cmp, bb, sep = "__")
                sp[[nm]] <- ifelse(sp$age_band == bb, sp[[cmp]], 0)
                model_terms <- c(model_terms, nm)
            }
            model_terms <- c(model_terms, "sex_f", "education_z", "entry_calendar_year_c", "gap_c")
            form <- as.formula(paste("Surv(interval_start_age,interval_end_age,interval_event)~", paste(model_terms,
                collapse = "+")))
            warnings_seen <- character()
            fit <- withCallingHandlers(tryCatch(coxph(form, data = sp, ties = "efron", id = subject_id,
                robust = TRUE, model = FALSE, x = FALSE, y = FALSE, na.action = na.fail), error = function(e) e),
                warning = function(w) {
                  warnings_seen <<- c(warnings_seen, conditionMessage(w))
                  invokeRestart("muffleWarning")
                })
            success <- !inherits(fit, "error") && all(is.finite(coef(fit))) && all(is.finite(vcov(fit)))
            converged <- success && !any(grepl("converg|infinite|singular", warnings_seen, ignore.case = TRUE))
            key <- paste(cc, variant, sep = "_")
            all_status2[[key]] <- data.frame(cohort = cc, variant, success, converged, subjects = length(unique(d$subject_id)),
                intervals = nrow(d), deaths = sum(d$interval_event), warnings = paste(warnings_seen,
                  collapse = " | "), error = if (inherits(fit, "error"))
                  conditionMessage(fit)
                else "")
            write_csv(bind_rows(all_status2), "05_model_status.csv")
            sample_keys[[key]] <- paste(d$subject_id, d$wave, d$interval_start_age, d$interval_end_age,
                sep = "|")
            if (!converged)
                next
            hist_vars <- c(H_model = if (original) "original_composite" else "activity_no_srh")
            if (variant == "activity_and_srh")
                hist_vars <- c(hist_vars, H_srh = "srh")
            erows <- list()
            trows <- list()
            for (hv in names(hist_vars)) {
                tn <- paste(hv, band_levels, sep = "__")
                ix <- match(tn, names(coef(fit)))
                b <- unname(coef(fit)[ix])
                se <- sqrt(diag(vcov(fit))[ix])
                p <- 2 * pnorm(-abs(b / se))
                erows[[hv]] <- data.frame(cohort = cc, variant, history = unname(hist_vars[[hv]]), age_band = band_levels,
                  beta = b, se, conditional_history_HR = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b +
                    1.96 * se), p, p_holm_four_age_bands = p.adjust(p, "holm"))
                for (test in c("history_global", "history_age_heterogeneity")) {
                  zz <- wald2(fit, tn, test == "history_age_heterogeneity")
                  trows[[paste(hv, test)]] <- data.frame(cohort = cc, variant, history = unname(hist_vars[[hv]]),
                    test, t(zz))
                }
            }
            all_est2[[key]] <- bind_rows(erows)
            all_tests2[[key]] <- bind_rows(trows)
            saveRDS(list(cohort = cc, variant = variant, formula = deparse(form), coefficients = coef(fit),
                robust_vcov = vcov(fit), loglik = fit$loglik, iterations = fit$iter), file.path(out_dir,
                paste0("model_summary_", key, ".rds")))
            rm(fit, sp)
            invisible(gc())
        }
    }
    est2 <- bind_rows(all_est2)
    tests2 <- bind_rows(all_tests2) %>% group_by(variant, history, test) %>% mutate(p_BH_four_cohorts = p.adjust(p,
        "BH")) %>% ungroup()
    write_csv(est2, "05_conditional_history_estimates.csv")
    write_csv(tests2, "05_robust_wald_tests.csv")
    paired_check <- bind_rows(lapply(fit_cohorts, function(cc) {
        getkey <- function(nm) sample_keys[[paste(cc, nm, sep = "_")]]
        data.frame(cohort = cc, comparison = c("activity_sample_original_vs_no_srh", "complete_sample_all_three_models"),
            identical_intervals = c(identical(getkey("original_activity_sample"), getkey("activity_no_srh")),
                identical(getkey("original_complete_sample"), getkey("activity_complete_sample")) &&
                  identical(getkey("activity_complete_sample"), getkey("activity_and_srh"))))
    }))
    write_csv(paired_check, "05_matched_risk_interval_verification.csv")
    if (!all(paired_check$identical_intervals))
        stop("Paired models used different intervals.")
    write_csv(est2 %>% filter(age_band == "lt65"), "06_under65_all_models.csv")
    final_md5 <- unname(tools::md5sum(input_paths))
    unchanged2 <- data.frame(input = names(input_paths), before = input_md5_before, after = final_md5,
        unchanged = input_md5_before == final_md5)
    unchanged2 <- bind_rows(unchanged2, data.frame(input = "original_component_reference", before = domain_md5_before,
        after = unname(tools::md5sum(domain_path)), unchanged = domain_md5_before == unname(tools::md5sum(domain_path))))
    write_csv(unchanged2, "06_original_inputs_unchanged.csv")
    writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"), useBytes = TRUE)
    if (!all(unchanged2$unchanged))
        stop("An original input changed.")
    status2 <- bind_rows(all_status2)
    if (nrow(status2) != 20 || !all(status2$converged))
        stop("At least one planned model failed; retain all results and inspect 05_model_status.csv.")
    writeLines("Completed.", file.path(out_dir, "COMPONENT_HISTORY_COMPLETE.txt"), useBytes = TRUE)
})
