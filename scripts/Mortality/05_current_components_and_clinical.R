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
    packages <- c("data.table", "dplyr", "survival", "haven")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing))
        stop("Install packages before running: ", paste(missing, collapse = ", "))
    suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(survival)
    })
    data_root <- config$data_root
    component_dir <- file.path(config$result_root, "mortality_components")
    out_dir <- file.path(config$result_root, "mortality_clinical")
    dir.create(out_dir, recursive = TRUE)
    write_csv <- function(x, nm) fwrite(as.data.frame(x), file.path(out_dir, nm), na = "")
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
    rcs3 <- function(x, k) (pmax(x - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(x - k[2], 0)^3 +
        (k[2] - k[1]) / (k[3] - k[2]) * pmax(x - k[3], 0)^3) / (k[3] - k[1])^2
    activity_knots <- function(x) {
        pos <- x[is.finite(x) & x > 0]
        k <- c(0, unname(quantile(pos, c(0.5, 0.9))))
        if (any(diff(k) <= 0))
            stop("Prespecified count spline rule has tied knots. Inspect the score distribution.")
        k
    }
    fit_cohorts <- c("HRS", "MHAS", "SHARE", "ELSA")
    bands <- c("lt65", "65_74", "75_84", "ge85")
    clinical_names <- c("hypertension", "diabetes", "stroke", "current_smoking")
    raw_paths <- config$raw_files[c("HRS", "MHAS", "SHARE", "ELSA")]
    long_path <- config$longitudinal
    share_easy_path <- config$raw_files[["SHARE_easy"]]
    inputs <- c(audited_components = file.path(component_dir, "audited_component_input.rds"), component_estimates = file.path(component_dir,
        "05_conditional_history_estimates.csv"), component_knots = file.path(component_dir, "05_score_knots.csv"),
        longitudinal = long_path, raw_paths, SHARE_easy = share_easy_path)
    if (any(!file.exists(inputs)))
        stop("Missing inputs: ", paste(inputs[!file.exists(inputs)], collapse = "; "))
    md5_before <- unname(tools::md5sum(inputs))
    write_csv(data.frame(input = names(inputs), path = unname(inputs), md5 = md5_before), "00_input_lineage.csv")
    dat <- as.data.frame(readRDS(inputs[["audited_components"]]))
    if (anyDuplicated(dat[c("cohort", "subject_id", "wave")]))
        stop("Repeated dynamic interval keys.")
    keymap <- as.data.frame(readRDS(long_path)) %>% transmute(cohort = as.character(cohort), subject_id = as.character(subject_id),
        wave = as.numeric(wave), id_norm = normalize_id(id))
    if (anyDuplicated(keymap[c("cohort", "subject_id", "wave")]))
        stop("Repeated longitudinal keys.")
    dat <- dat %>% left_join(keymap, by = c("cohort", "subject_id", "wave"))
    if (anyNA(dat$id_norm))
        stop("Missing source identifiers for dynamic intervals.")
    rm(keymap)
    invisible(gc())
    all_clinical <- list()
    field_rows <- list()
    for (cc in fit_cohorts) {
        p <- raw_paths[[cc]]
        header <- haven::read_dta(p, n_max = 0)
        id_fields <- switch(cc, HRS = "hhidpn", MHAS = c("rahhidnp", "unhhidnp"), SHARE = "mergeid",
            ELSA = "idauniq")
        waves <- sort(unique(dat$wave[dat$cohort == cc]))
        field_map <- expand.grid(wave = waves, covariate = clinical_names, stringsAsFactors = FALSE)
        suffix <- c(hypertension = "hibpe", diabetes = "diabe", stroke = "stroke", current_smoking = "smoken")
        field_map$field <- paste0("r", field_map$wave, suffix[field_map$covariate])
        field_map$available <- field_map$field %in% names(header)
        field_map$cohort <- cc
        field_map$source_file <- p
        field_map$label <- vapply(field_map$field, function(nm) {
            if (!nm %in% names(header))
                return("")
            z <- attr(header[[nm]], "label")
            if (is.null(z))
                ""
            else z
        }, character(1))
        field_map$labelled_values <- vapply(field_map$field, function(nm) {
            if (!nm %in% names(header))
                return("")
            z <- attr(header[[nm]], "labels")
            if (is.null(z))
                ""
            else paste(paste(names(z), z, sep = "="), collapse = " | ")
        }, character(1))
        field_rows[[cc]] <- field_map
        if (!all(id_fields %in% names(header)))
            stop("Missing identifier field for ", cc)
        selected <- unique(c(id_fields, field_map$field[field_map$available]))
        raw <- haven::read_dta(p, col_select = dplyr::all_of(selected))
        source_id <- as.character(raw[[id_fields[1]]])
        if (length(id_fields) > 1)
            source_id <- dplyr::coalesce(source_id, as.character(raw[[id_fields[2]]]))
        source_id <- normalize_id(source_id)
        if (anyDuplicated(source_id[!is.na(source_id)]))
            stop("Duplicate normalized raw identifiers: ", cc)
        all_clinical[[cc]] <- bind_rows(lapply(waves, function(w) {
            z <- data.frame(cohort = cc, id_norm = source_id, wave = w)
            for (nm in clinical_names) {
                f <- paste0("r", w, suffix[[nm]])
                x <- if (f %in% names(raw))
                  as.numeric(raw[[f]])
                else rep(NA_real_, nrow(raw))
                x[!is.finite(x) | !x %in% c(0, 1)] <- NA_real_
                z[[nm]] <- x
            }
            z
        }))
        rm(raw, header)
        invisible(gc())
    }
    easy <- haven::read_dta(share_easy_path, col_select = dplyr::all_of(c("mergeid", "wave", "smoking")))
    easy_label <- attr(easy$smoking, "label")
    easy_values <- attr(easy$smoking, "labels")
    easy <- easy %>% transmute(id_norm = normalize_id(mergeid), wave = as.numeric(wave), easy_smoking = dplyr::case_when(as.numeric(smoking) ==
        1 ~ 1, as.numeric(smoking) == 5 ~ 0, TRUE ~ NA_real_))
    if (anyDuplicated(easy[c("id_norm", "wave")]))
        stop("Duplicated easySHARE visit keys.")
    all_clinical[["SHARE"]] <- all_clinical[["SHARE"]] %>% rename(gateway_current_smoking = current_smoking) %>%
        left_join(easy, by = c("id_norm", "wave")) %>% mutate(current_smoking = easy_smoking) %>% select(-easy_smoking)
    compare_share <- dat %>% filter(cohort == "SHARE") %>% select(id_norm, wave) %>% left_join(all_clinical[["SHARE"]] %>%
        select(id_norm, wave, current_smoking, gateway_current_smoking), by = c("id_norm", "wave")) %>%
        group_by(wave) %>% summarise(intervals = n(), easy_valid = sum(is.finite(current_smoking)), gateway_valid = sum(is.finite(gateway_current_smoking)),
        overlap = sum(is.finite(current_smoking) & is.finite(gateway_current_smoking)), conflicts = sum(current_smoking !=
            gateway_current_smoking, na.rm = TRUE), .groups = "drop")
    write_csv(compare_share, "01_SHARE_smoking_source_comparison.csv")
    f <- field_rows[["SHARE"]]
    j <- f$covariate == "current_smoking"
    f$field[j] <- "smoking"
    f$source_file[j] <- share_easy_path
    f$available[j] <- TRUE
    f$label[j] <- if (is.null(easy_label))
        ""
    else easy_label
    f$labelled_values[j] <- if (is.null(easy_values))
        ""
    else paste(paste(names(easy_values), easy_values, sep = "="), collapse = " | ")
    field_rows[["SHARE"]] <- f
    rm(easy, compare_share)
    invisible(gc())
    write_csv(bind_rows(field_rows), "01_clinical_source_fields_and_labels.csv")
    clinical <- bind_rows(all_clinical)
    if (anyDuplicated(clinical[c("cohort", "id_norm", "wave")]))
        stop("Duplicate clinical visit keys.")
    clinical$clinical_visit_matched <- TRUE
    dat <- dat %>% left_join(clinical, by = c("cohort", "id_norm", "wave"))
    rm(clinical, all_clinical)
    invisible(gc())
    dat$clinical_complete <- apply(as.matrix(dat[, clinical_names]), 1, function(x) all(is.finite(x)))
    write_csv(dat %>% filter(cohort %in% fit_cohorts) %>% group_by(cohort, wave) %>% summarise(intervals = n(),
        source_visit_matched = sum(clinical_visit_matched %in% TRUE), across(all_of(clinical_names),
            ~ sum(is.finite(.x)), .names = "{.col}_observed"), clinical_complete = sum(clinical_complete),
        .groups = "drop"), "01_clinical_availability_by_wave.csv")
    component_dat <- dat[dat$cohort %in% fit_cohorts & dat$all_components_through_current, ]
    if (any(!is.finite(component_dat$adl_count) | !is.finite(component_dat$iadl_count) | !is.finite(component_dat$srh)))
        stop("Incomplete current components in the selected sample.")
    if (any(!component_dat$srh %in% 1:5))
        stop("Unexpected SRH categories.")
    sample_flow <- bind_rows(lapply(c("all_dynamic", "complete_component_history", "clinical_complete"),
        function(ss) {
            d <- switch(ss, all_dynamic = dat[dat$cohort %in% fit_cohorts, ], complete_component_history = component_dat,
                clinical_complete = component_dat[component_dat$clinical_complete, ])
            d %>% group_by(cohort) %>% summarise(intervals = n(), subjects = n_distinct(subject_id),
                deaths = sum(interval_event), under65_intervals = sum(interval_start_age < 65), .groups = "drop") %>%
                mutate(sample = ss)
        }))
    write_csv(sample_flow, "01_sample_flow.csv")
    knots_original <- as.data.frame(fread(inputs[["component_knots"]])) %>% filter(score == "original")
    count_knots <- bind_rows(lapply(fit_cohorts, function(cc) {
        d <- component_dat[component_dat$cohort == cc, ]
        bind_rows(lapply(c("adl_count", "iadl_count"), function(nm) {
            k <- activity_knots(d[[nm]])
            data.frame(cohort = cc, component = nm, k1 = k[1], k2 = k[2], k3 = k[3], floor_fraction = mean(d[[nm]] ==
                0), maximum = max(d[[nm]]))
        }))
    }))
    write_csv(count_knots, "01_current_count_knots.csv")
    saveRDS(dat, file.path(out_dir, "audited_current_clinical_input.rds"))
    wald <- function(fit, term_names, difference = FALSE) {
        b <- coef(fit)
        V <- vcov(fit)
        ix <- match(term_names, names(b))
        if (anyNA(ix))
            stop("Missing history contrast terms.")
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
    variants <- c("score_component_sample", "components_component_sample", "score_clinical_sample", "components_clinical_sample",
        "score_clinical_adjusted", "components_clinical_adjusted")
    estimates <- list()
    tests <- list()
    statuses <- list()
    keys <- list()
    for (cc in fit_cohorts) {
        d_all <- dat[dat$cohort == cc, ]
        d_all$gap_c <- d_all$gap_years - median(d_all$gap_years)
        ko <- as.numeric(unlist(knots_original[knots_original$cohort == cc, c("k1", "k2", "k3")], use.names = FALSE))
        d_all$X_nl <- rcs3(d_all$X_F, ko)
        for (nm in c("adl_count", "iadl_count")) {
            k <- as.numeric(unlist(count_knots[count_knots$cohort == cc & count_knots$component == nm,
                c("k1", "k2", "k3")], use.names = FALSE))
            d_all[[paste0(nm, "_nl")]] <- rcs3(d_all[[nm]], k)
        }
        for (variant in variants) {
            take <- d_all$all_components_through_current
            if (grepl("clinical", variant))
                take <- take & d_all$clinical_complete
            d <- d_all[take, ]
            cols <- c("subject_id", "wave", "interval_start_age", "interval_end_age", "interval_event",
                "X_F", "X_nl", "H_F", "H_A", "D_A", "adl_count", "adl_count_nl", "iadl_count", "iadl_count_nl",
                "srh", "gap_c", "sex_baseline", "education_z", "entry_calendar_year_c")
            if (grepl("adjusted", variant))
                cols <- c(cols, clinical_names)
            sp <- survSplit(Surv(interval_start_age, interval_end_age, interval_event) ~ ., data = d[,
                cols], cut = c(65, 75, 85), episode = "age_episode")
            sp$age_band <- bands[sp$age_episode]
            sp$sex_f <- factor(sp$sex_baseline)
            cmp <- c("H_F", "H_A", "D_A")
            if (grepl("^score", variant))
                cmp <- c(cmp, "X_F", "X_nl")
            else {
                for (level in 2:5) sp[[paste0("srh", level)]] <- as.numeric(sp$srh == level)
                cmp <- c(cmp, "adl_count", "adl_count_nl", "iadl_count", "iadl_count_nl", paste0("srh",
                  2:5))
            }
            model_terms <- character()
            for (cmp_name in cmp) for (bb in bands) {
                nm <- paste(cmp_name, bb, sep = "__")
                sp[[nm]] <- ifelse(sp$age_band == bb, sp[[cmp_name]], 0)
                model_terms <- c(model_terms, nm)
            }
            model_terms <- c(model_terms, "sex_f", "education_z", "entry_calendar_year_c", "gap_c")
            if (grepl("adjusted", variant))
                model_terms <- c(model_terms, clinical_names)
            form <- as.formula(paste("Surv(interval_start_age,interval_end_age,interval_event)~", paste(model_terms,
                collapse = "+")))
            warns <- character()
            fit <- withCallingHandlers(tryCatch(coxph(form, data = sp, ties = "efron", id = subject_id,
                robust = TRUE, model = FALSE, x = FALSE, y = FALSE, na.action = na.fail), error = function(e) e),
                warning = function(w) {
                  warns <<- c(warns, conditionMessage(w))
                  invokeRestart("muffleWarning")
                })
            success <- !inherits(fit, "error") && all(is.finite(coef(fit))) && all(is.finite(vcov(fit)))
            converged <- success && !any(grepl("converg|infinite|singular", warns, ignore.case = TRUE))
            key <- paste(cc, variant, sep = "_")
            statuses[[key]] <- data.frame(cohort = cc, variant, success, converged, subjects = n_distinct(d$subject_id),
                intervals = nrow(d), deaths = sum(d$interval_event), warnings = paste(warns, collapse = " | "),
                error = if (inherits(fit, "error"))
                  conditionMessage(fit)
                else "")
            write_csv(bind_rows(statuses), "02_model_status.csv")
            keys[[key]] <- paste(d$subject_id, d$wave, d$interval_start_age, d$interval_end_age, sep = "|")
            if (!converged)
                next
            tn <- paste("H_F", bands, sep = "__")
            ix <- match(tn, names(coef(fit)))
            b <- unname(coef(fit)[ix])
            se <- sqrt(diag(vcov(fit))[ix])
            p <- 2 * pnorm(-abs(b / se))
            estimates[[key]] <- data.frame(cohort = cc, variant, age_band = bands, beta = b, se, conditional_history_HR = exp(b),
                ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se), p, p_holm_four_age_bands = p.adjust(p,
                  "holm"))
            tests[[key]] <- bind_rows(lapply(c("history_global", "history_age_heterogeneity"), function(nm) data.frame(cohort = cc,
                variant, test = nm, t(wald(fit, tn, nm == "history_age_heterogeneity")))))
            saveRDS(list(cohort = cc, variant = variant, formula = deparse(form), coefficients = coef(fit),
                robust_vcov = vcov(fit), iterations = fit$iter, loglik = fit$loglik), file.path(out_dir,
                paste0("model_summary_", key, ".rds")))
            rm(fit, sp)
            invisible(gc())
        }
    }
    est <- bind_rows(estimates)
    tt <- bind_rows(tests) %>% group_by(variant, test) %>% mutate(p_BH_four_cohorts = p.adjust(p, "BH")) %>%
        ungroup()
    write_csv(est, "02_conditional_history_estimates.csv")
    write_csv(tt, "02_robust_wald_tests.csv")
    matched <- bind_rows(lapply(fit_cohorts, function(cc) {
        getkey <- function(v) keys[[paste(cc, v, sep = "_")]]
        data.frame(cohort = cc, comparison = c("component_sample_pair", "clinical_sample_four_models"),
            identical_intervals = c(identical(getkey(variants[1]), getkey(variants[2])), all(vapply(variants[4:6],
                function(v) identical(getkey(variants[3]), getkey(v)), logical(1)))))
    }))
    write_csv(matched, "03_matched_risk_intervals.csv")
    original <- as.data.frame(fread(inputs[["component_estimates"]])) %>% filter(variant == "original_complete_sample") %>%
        select(cohort, age_band, reference_beta = beta, reference_se = se)
    replicate_check <- est %>% filter(variant == "score_component_sample") %>% inner_join(original, by = c("cohort",
        "age_band")) %>% mutate(beta_error = abs(beta - reference_beta), se_error = abs(se - reference_se))
    write_csv(replicate_check, "03_component_model_replication.csv")
    write_csv(est %>% filter(age_band == "lt65"), "03_under65_all_models.csv")
    md5_after <- unname(tools::md5sum(inputs))
    integrity <- data.frame(input = names(inputs), before = md5_before, after = md5_after, unchanged = md5_before ==
        md5_after)
    write_csv(integrity, "03_original_inputs_unchanged.csv")
    writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"), useBytes = TRUE)
    if (!all(integrity$unchanged) || !all(matched$identical_intervals))
        stop("Input integrity or matched-risk-set check failed.")
    if (nrow(replicate_check) != 16 || any(replicate_check$beta_error > 1e-06 | replicate_check$se_error >
        1e-06))
        stop("Complete-sample component model replication failed.")
    if (nrow(bind_rows(statuses)) != 24 || !all(bind_rows(statuses)$converged))
        stop("Some planned fits failed; inspect 02_model_status.csv. No completion marker written.")
    writeLines("Completed.", file.path(out_dir, "CLINICAL_MODELS_COMPLETE.txt"), useBytes = TRUE)
})
