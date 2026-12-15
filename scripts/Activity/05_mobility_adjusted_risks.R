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
    if (!requireNamespace("data.table", quietly = TRUE))
        stop("Install data.table first.")
    suppressPackageStartupMessages(library(data.table))
    followup_dir <- file.path(config$result_root, "activity_followup_and_mobility")
    activity_model_dir <- file.path(config$result_root, "activity_models")
    inputs <- c(landmarks = file.path(followup_dir, "activity_landmarks_and_followup.rds"), basis = file.path(activity_model_dir,
        "01_current_component_basis.csv"), history_reference = file.path(activity_model_dir, "01_history_reference_values.csv"),
        replication = file.path(followup_dir, "01_landmark_reconstruction.csv"), followup_integrity = file.path(followup_dir,
            "11_original_inputs_unchanged.csv"), completion = file.path(followup_dir, "FOLLOWUP_MOBILITY_COMPLETE.txt"))
    if (any(!file.exists(inputs)))
        stop("Missing input: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
    hashes_before <- unname(tools::md5sum(inputs))
    rep5 <- fread(inputs[["replication"]])
    if (any(!rep5$reference_counts_match) || any(as.matrix(rep5[, .(observation_mismatches, outcome_mismatches,
        vital_mismatches)]) != 0) || any(!fread(inputs[["followup_integrity"]])$unchanged))
        stop("Follow-up reconstruction failed.")
    B <- 1000L
    out <- file.path(config$result_root, "activity_mobility_models")
    dir.create(out)
    write_csv <- function(x, name) fwrite(x, file.path(out, name), na = "")
    write_csv(data.table(input = names(inputs), path = unname(inputs), md5 = hashes_before), "00_input_lineage.csv")
    rcs3 <- function(x, k) {
        if (length(k) != 3L || any(!is.finite(k)) || any(diff(k) <= 0))
            stop("Invalid reference spline knots.")
        (pmax(x - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(x - k[2], 0)^3 + (k[2] - k[1]) / (k[3] -
            k[2]) * pmax(x - k[3], 0)^3) / (k[3] - k[1])^2
    }
    fit_logit <- function(X, y, w = rep(1, length(y))) {
        fail <- function(reason) list(ok = FALSE, reason = reason)
        if (!length(y) || length(unique(y)) != 2L)
            return(fail("No binary outcome variation"))
        if (any(!is.finite(X)) || any(!is.finite(w) | w <= 0))
            return(fail("Nonfinite design or invalid weights"))
        q <- qr(X, tol = 1e-09)
        keep <- sort(q$pivot[seq_len(q$rank)])
        lost <- setdiff(seq_len(ncol(X)), keep)
        dependency <- if (length(lost))
            qr.coef(qr(X[, keep, drop = FALSE]), X[, lost, drop = FALSE])
        else NULL
        warnings <- character()
        f <- withCallingHandlers(tryCatch(glm.fit(X[, keep, drop = FALSE], y, weights = w, family = quasibinomial(),
            control = glm.control(maxit = 50)), error = function(e) e), warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
        if (inherits(f, "error"))
            return(fail(conditionMessage(f)))
        if (!isTRUE(f$converged) || f$rank != length(keep) || any(!is.finite(f$coefficients)) || any(grepl("converg|0 or 1|infinite",
            warnings, ignore.case = TRUE)))
            return(fail(paste(c("Unstable or nonconverged logistic fit", warnings), collapse = " | ")))
        beta <- setNames(rep(0, ncol(X)), colnames(X))
        beta[keep] <- f$coefficients
        list(ok = TRUE, reason = "", fit = f, beta = beta, keep = keep, lost = lost, dependency = dependency)
    }
    estimable <- function(X, f) {
        if (!isTRUE(f$ok) || !nrow(X))
            return(FALSE)
        !length(f$lost) || max(abs(X[, f$lost, drop = FALSE] - X[, f$keep, drop = FALSE] %*% f$dependency)) <
            1e-07
    }
    make_matrix <- function(d, vars, train) {
        X <- cbind(`(Intercept)` = 1, as.matrix(d[, ..vars]))
        scales <- apply(X[train, , drop = FALSE], 2, sd)
        scales[1] <- 1
        scales[!is.finite(scales) | scales < 1e-10] <- 1
        list(X = sweep(X, 2, scales, "/"), scales = scales, terms = vars)
    }
    build_context <- function(d, basis, refs) {
        cc <- as.character(d$cohort[1])
        original_n <- nrow(d)
        needed <- c("subject_id", "age", "sex_baseline", "education_z", "year_c", "gap_years", "gap_planned",
            "H_A", "D_A", "H_F", "adl_count", "iadl_count", "srh", "hypertension", "diabetes", "stroke",
            "current_smoking", "mob_walking", "mob_chair_rise", "mob_several_flights", "component_complete",
            "clinical_complete4", "mobility_complete", "observed", "y", "first_vital_state")
        if (!all(needed %in% names(d)))
            stop("Missing follow-up fields: ", paste(setdiff(needed, names(d)), collapse = ", "))
        if (anyDuplicated(d$subject_id))
            stop("More than one landmark per participant: ", cc)
        d <- copy(d)
        d[, `:=`(age_c = age - 60, sex_f = as.numeric(factor(sex_baseline)) - 1, gap_recent_c = gap_years -
            median(gap_years, na.rm = TRUE), gap_planned_c = gap_planned - median(gap_planned, na.rm = TRUE))]
        age_basis <- basis[cohort == cc & variable == "age"]
        if (nrow(age_basis) != 1L)
            stop("Missing reference age basis: ", cc)
        d[, `:=`(age_nl, rcs3(age, unlist(age_basis[, .(k1, k2, k3)], use.names = FALSE)))]
        current <- character()
        for (nm in c("adl_count", "iadl_count")) {
            z <- basis[cohort == cc & variable == nm]
            if (nrow(z) != 1L)
                stop("Missing reference component basis: ", cc, " ", nm)
            if (z$type != "constant")
                current <- c(current, nm)
            if (z$type == "rcs3") {
                nl <- paste0(nm, "_nl")
                set(d, j = nl, value = rcs3(d[[nm]], unlist(z[, .(k1, k2, k3)], use.names = FALSE)))
                current <- c(current, nl)
            }
        }
        for (lv in sort(unique(d$srh[is.finite(d$srh)]))[-1L]) {
            nm <- paste0("srh", lv)
            set(d, j = nm, value = as.numeric(d$srh == lv))
            current <- c(current, nm)
        }
        clinical <- c("hypertension", "diabetes", "stroke", "current_smoking")
        mobility <- c("mob_walking", "mob_chair_rise", "mob_several_flights")
        nuisance <- c("H_A", "D_A", "age_c", "age_nl", "sex_f", "education_z", "year_c", "gap_recent_c",
            "gap_planned_c")
        core <- unique(c(current, nuisance, clinical))
        all_vars <- unique(c(core, mobility, "H_F", "adl_count", "iadl_count", "srh"))
        baseline_complete <- d$component_complete %in% TRUE & d$clinical_complete4 %in% TRUE & d$mobility_complete %in%
            TRUE
        finite <- rowSums(!is.finite(as.matrix(d[, ..all_vars]))) == 0
        selected <- baseline_complete & finite
        d <- d[selected]
        if (!nrow(d))
            stop("No complete baseline records: ", cc)
        if (any(!d$srh %in% 1:5) || any(!as.matrix(d[, c(clinical, mobility), with = FALSE]) %in% 0:1))
            stop("Unexpected current category codes: ", cc)
        observed_fit <- d$observed %in% TRUE & d$first_vital_state == "observed_alive"
        survivor <- d$first_vital_state %in% c("observed_alive", "alive_unobserved")
        if (any(!d$y[observed_fit] %in% 0:1))
            stop("Observed outcomes are not 0/1: ", cc)
        train <- which(observed_fit)
        if (length(train) < 2L)
            stop("Insufficient observed records: ", cc)
        ref <- refs[cohort == cc & history == "H_F"]
        if (nrow(ref) != 1L)
            stop("Missing reference history contrast: ", cc)
        lo <- ref$low
        hi <- ref$high
        d[, `:=`(support_cell, paste(adl_count, iadl_count, srh, mob_walking, mob_chair_rise, mob_several_flights,
            sep = ":"))]
        support <- d[which(observed_fit), {
            h <- H_F
            q <- as.numeric(quantile(h, c(0.05, 0.95)))
            near_lo <- sum(abs(h - lo) <= 0.25)
            near_hi <- sum(abs(h - hi) <= 0.25)
            list(N = .N, H_p05 = q[1], H_p95 = q[2], near_low = near_lo, near_high = near_hi, supported = is.finite(lo) &&
                is.finite(hi) && hi > lo && .N >= 30L && lo >= q[1] - 1e-08 && hi <= q[2] + 1e-08 &&
                near_lo >= 20L && near_hi >= 20L)
        }, by = support_cell]
        support[, `:=`(cohort = cc, history_low = lo, history_high = hi)]
        supported <- d$support_cell %in% support[supported == TRUE, support_cell]
        M0 <- make_matrix(d, c(core, mobility), train)
        M1 <- M0
        hscale <- sd(d$H_F[train])
        if (!is.finite(hscale) || hscale < 1e-10)
            hscale <- 1
        M1$X <- cbind(M0$X, H_F = d$H_F / hscale)
        M1$scales <- c(M0$scales, H_F = hscale)
        M1$terms <- c(M0$terms, "H_F")
        specs <- list(Mref = make_matrix(d, c(core, "H_F"), train), M0 = M0, M1 = M1)
        OX <- make_matrix(d, c(core, mobility, "H_F"), which(survivor))$X
        flow <- data.table(cohort = cc, original_landmarks = original_n, baseline_components_clinical_mobility_complete = sum(baseline_complete),
            model_baseline_N = nrow(d), missing_other_model_covariates = sum(baseline_complete & !finite),
            observed_N = sum(observed_fit), observed_events = sum(d$y[observed_fit]), confirmed_survivor_N = sum(survivor),
            confirmed_survivor_unobserved_N = sum(survivor & !observed_fit), death_excluded_from_observation_weighting = sum(d$first_vital_state ==
                "death_before_assessment"), unknown_vital_excluded_from_observation_weighting = sum(d$first_vital_state ==
                "vital_status_unknown"), supported_observed_target_N = sum(supported & observed_fit),
            supported_survivor_target_N = sum(supported & survivor), history_low = lo, history_high = hi)
        list(cohort = cc, d = d, observed = observed_fit, survivor = survivor, specs = specs, OX = OX,
            low = lo, high = hi, target_observed = supported & observed_fit, target_survivor = supported &
                survivor, flow = flow, support = support)
    }
    observation_weights <- function(ctx, ix) {
        pool <- ix[ctx$survivor[ix]]
        seen <- ctx$observed[pool]
        if (!length(pool) || !any(seen))
            return(list(ok = FALSE, reason = "No observed confirmed survivors"))
        if (all(seen)) {
            prob <- rep(1, length(pool))
            fit <- NULL
        }
        else {
            fit <- fit_logit(ctx$OX[pool, , drop = FALSE], as.integer(seen))
            if (!fit$ok)
                return(list(ok = FALSE, reason = paste("Observation model:", fit$reason)))
            prob <- plogis(drop(ctx$OX[pool, , drop = FALSE] %*% fit$beta))
        }
        if (any(!is.finite(prob) | prob <= 0))
            return(list(ok = FALSE, reason = "Nonpositive observation probability"))
        w <- mean(seen) / prob[seen]
        list(ok = TRUE, reason = "", train = pool[seen], weights = w, diagnostic = data.table(cohort = ctx$cohort,
            survivor_N = length(pool), observed_N = sum(seen), probability_min = min(prob), probability_p01 = as.numeric(quantile(prob,
                0.01)), probability_median = median(prob), probability_max = max(prob), weight_min = min(w),
            weight_p99 = as.numeric(quantile(w, 0.99)), weight_max = max(w), effective_observed_N = sum(w)^2 / sum(w^2),
            all_survivors_observed = all(seen)))
    }
    estimate_bundle <- function(ctx, ix, weighted = FALSE, point = FALSE) {
        train <- ix[ctx$observed[ix]]
        w <- rep(1, length(train))
        wd <- NULL
        if (weighted) {
            wd <- observation_weights(ctx, ix)
            if (wd$ok) {
                if (!identical(train, wd$train))
                  stop("Unweighted/IPOW observed persons differ.")
                w <- wd$weights
            }
        }
        roles <- if (point)
            c("Mref", "M0", "M1")
        else c("Mref", "M1")
        fits <- list()
        statuses <- list()
        for (role in roles) {
            s <- ctx$specs[[role]]
            f <- if (weighted && !wd$ok)
                list(ok = FALSE, reason = wd$reason)
            else fit_logit(s$X[train, , drop = FALSE], ctx$d$y[train], w)
            fits[[role]] <- f
            if (point)
                statuses[[role]] <- data.table(cohort = ctx$cohort, fit_type = if (weighted)
                  "IPOW"
                else "unweighted", model = role, N = length(train), events = sum(ctx$d$y[train]), requested_columns = ncol(s$X),
                  fitted_rank = if (f$ok)
                    f$fit$rank
                  else NA_integer_, success = f$ok, reason = f$reason, removed_rank_dependencies = if (f$ok)
                    paste(colnames(s$X)[f$lost], collapse = " | ")
                  else "")
        }
        rows <- list()
        targets <- if (weighted)
            "survivor_IPOW"
        else c("observed_complete", "survivor_unweighted")
        for (role in c("Mref", "M1")) {
            s <- ctx$specs[[role]]
            f <- fits[[role]]
            hpos <- match("H_F", colnames(s$X))
            unit <- matrix(0, 1, ncol(s$X))
            unit[1, hpos] <- 1
            beta_ok <- f$ok && estimable(unit, f)
            beta <- if (beta_ok)
                f$beta[["H_F"]] / s$scales[["H_F"]]
            else NA_real_
            for (analysis in targets) {
                target <- if (analysis == "observed_complete")
                  ctx$target_observed
                else ctx$target_survivor
                ti <- ix[target[ix]]
                risk_ok <- FALSE
                risk_low <- risk_high <- rd <- NA_real_
                if (f$ok && length(ti)) {
                  xl <- xh <- s$X[ti, , drop = FALSE]
                  xl[, hpos] <- ctx$low / s$scales[["H_F"]]
                  xh[, hpos] <- ctx$high / s$scales[["H_F"]]
                  risk_ok <- estimable(xl, f) && estimable(xh, f)
                  if (risk_ok) {
                    risk_low <- mean(plogis(drop(xl %*% f$beta)))
                    risk_high <- mean(plogis(drop(xh %*% f$beta)))
                    rd <- 1000 * (risk_high - risk_low)
                  }
                }
                rows[[paste(role, analysis)]] <- data.table(cohort = ctx$cohort, model = role, analysis = analysis,
                  N = length(train), events = sum(ctx$d$y[train]), target_N = length(ti), history_low = ctx$low,
                  history_high = ctx$high, beta = beta, beta_valid = beta_ok, risk_valid = risk_ok, risk_low = risk_low,
                  risk_high = risk_high, risk_difference_per1000 = rd, reason = if (!f$ok)
                    f$reason
                  else if (!beta_ok)
                    "History coefficient is not estimable"
                  else if (!length(ti))
                    "No supported target profiles"
                  else if (!risk_ok)
                    "Counterfactual profiles are not estimable"
                  else "")
            }
        }
        test <- NULL
        if (point && !weighted) {
            a <- fits$M0
            b <- fits$M1
            df <- if (a$ok && b$ok)
                b$fit$rank - a$fit$rank
            else NA_integer_
            statistic <- if (isTRUE(df == 1L))
                max(0, a$fit$deviance - b$fit$deviance)
            else NA_real_
            test <- data.table(cohort = ctx$cohort, comparison = "M0_vs_M1_add_H_F", N = length(train),
                events = sum(ctx$d$y[train]), added_df = df, LR_chisq = statistic, p_raw = if (is.finite(statistic))
                  pchisq(statistic, 1, lower.tail = FALSE)
                else NA_real_, same_persons = TRUE, nested_design = identical(ctx$specs$M0$X, ctx$specs$M1$X[,
                  colnames(ctx$specs$M0$X), drop = FALSE]))
        }
        list(rows = rbindlist(rows), statuses = rbindlist(statuses, fill = TRUE), test = test, weights = if (!is.null(wd) &&
            wd$ok) wd$diagnostic else if (weighted && point) data.table(cohort = ctx$cohort, reason = wd$reason) else NULL,
            fits = if (point) fits else NULL)
    }
    data <- as.data.table(readRDS(inputs[["landmarks"]]))
    basis <- fread(inputs[["basis"]])
    refs <- fread(inputs[["history_reference"]])
    cohorts <- c("HRS", "MHAS", "SHARE", "ELSA", "CHARLS")
    if (!setequal(unique(data$cohort), cohorts))
        stop("Unexpected cohort set.")
    if (nrow(data) != sum(rep5$N))
        stop("Reconstructed landmark count changed.")
    points <- boots <- statuses <- flows <- supports <- weight_rows <- tests <- designs <- checks <- list()
    for (cc in cohorts) {
        ctx <- build_context(data[cohort == cc], basis, refs)
        flows[[cc]] <- ctx$flow
        supports[[cc]] <- ctx$support
        for (role in names(ctx$specs)) {
            s <- ctx$specs[[role]]
            designs[[paste(cc, role)]] <- data.table(cohort = cc, model = role, column = colnames(s$X),
                fixed_scale = unname(s$scales))
        }
        n <- nrow(ctx$d)
        for (weighted in c(FALSE, TRUE)) {
            key <- paste(cc, weighted)
            a <- estimate_bundle(ctx, seq_len(n), weighted, point = TRUE)
            points[[key]] <- a$rows
            statuses[[key]] <- a$statuses
            if (!is.null(a$test))
                tests[[cc]] <- a$test
            if (!is.null(a$weights))
                weight_rows[[cc]] <- a$weights
            checks[[key]] <- data.table(cohort = cc, fit_type = if (weighted)
                "IPOW"
            else "unweighted", same_persons_Mref_M0_M1 = uniqueN(a$statuses$N) == 1L && uniqueN(a$statuses$events) ==
                1L, same_supported_target_Mref_M1 = all(a$rows[, uniqueN(target_N), by = analysis]$V1 ==
                1L))
            for (role in names(a$fits)) {
                f <- a$fits[[role]]
                if (f$ok)
                  saveRDS(list(coefficients_scaled = f$beta, scales = ctx$specs[[role]]$scales, rank = f$fit$rank,
                    removed_columns = colnames(ctx$specs[[role]]$X)[f$lost], N = sum(ctx$observed), events = sum(ctx$d$y[ctx$observed]),
                    history_low = ctx$low, history_high = ctx$high), file.path(out, paste0("model_summary_",
                    cc, "_", role, if (weighted)
                      "_IPOW.rds"
                    else "_unweighted.rds")))
            }
        }
        write_csv(rbindlist(flows), "01_selection_flow.csv")
        write_csv(rbindlist(supports), "01_support_by_current_profile.csv")
        write_csv(rbindlist(designs), "01_design_columns.csv")
        write_csv(rbindlist(statuses), "02_model_status.csv")
        write_csv(rbindlist(points), "02_point_estimates.csv")
        write_csv(rbindlist(weight_rows, fill = TRUE), "02_observation_weights.csv")
        write_csv(rbindlist(tests), "02_nested_tests.csv")
        set.seed(20261214L + match(cc, cohorts))
        cohort_boots <- vector("list", B)
        for (bb in seq_len(B)) {
            ix <- sample.int(n, n, replace = TRUE)
            u <- estimate_bundle(ctx, ix, weighted = FALSE)$rows
            w <- estimate_bundle(ctx, ix, weighted = TRUE)$rows
            z <- rbindlist(list(u, w))
            z[, `:=`(replicate, bb)]
            cohort_boots[[bb]] <- z
            if (bb %% 50L == 0L || bb == B) {
                fwrite(rbindlist(cohort_boots[seq_len(bb)]), file.path(out, paste0("03_bootstrap_", cc,
                  ".csv")), na = "")
            }
        }
        boots[[cc]] <- rbindlist(cohort_boots)
        rm(ctx, cohort_boots)
        invisible(gc())
    }
    point_table <- rbindlist(points)
    boot_table <- rbindlist(boots)
    results <- rbindlist(lapply(seq_len(nrow(point_table)), function(i) {
        r <- copy(point_table[i])
        z <- boot_table[cohort == r$cohort & model == r$model & analysis == r$analysis]
        nb <- sum(z$beta_valid %in% TRUE & is.finite(z$beta))
        nr <- sum(z$risk_valid %in% TRUE & is.finite(z$risk_difference_per1000))
        good_b <- isTRUE(r$beta_valid) && nb >= max(200L, ceiling(0.9 * B))
        good_r <- isTRUE(r$risk_valid) && nr >= max(200L, ceiling(0.9 * B))
        bq <- if (good_b)
            as.numeric(quantile(z$beta[z$beta_valid %in% TRUE], c(0.025, 0.975)))
        else c(NA_real_, NA_real_)
        r[, `:=`(bootstrap_B = B, beta_valid_draws = nb, risk_valid_draws = nr, beta_ci_low = bq[1],
            beta_ci_high = bq[2], OR = exp(beta), OR_low = exp(bq[1]), OR_high = exp(bq[2]), OR_P75_vs_P25 = exp(beta *
                (history_high - history_low)), OR_P75_vs_P25_low = exp(bq[1] * (history_high - history_low)),
            OR_P75_vs_P25_high = exp(bq[2] * (history_high - history_low)))]
        for (nm in c("risk_low", "risk_high", "risk_difference_per1000")) {
            q <- if (good_r)
                as.numeric(quantile(z[[nm]][z$risk_valid %in% TRUE], c(0.025, 0.975)))
            else c(NA_real_, NA_real_)
            r[, `:=`((paste0(nm, "_ci_low")), q[1])]
            r[, `:=`((paste0(nm, "_ci_high")), q[2])]
        }
        r[, `:=`(coefficient_status = if (!beta_valid)
            "not_estimable"
        else if (!good_b)
            "bootstrap_CI_not_established"
        else "estimated", risk_status = if (!risk_valid)
            "unsupported_or_not_estimable"
        else if (!good_r)
            "bootstrap_CI_not_established"
        else "estimated")]
        r
    }), fill = TRUE)
    primary_tests <- rbindlist(tests)
    primary_tests[, `:=`(p_BH_five_cohorts, NA_real_)]
    valid_p <- which(is.finite(primary_tests$p_raw))
    primary_tests[valid_p, `:=`(p_BH_five_cohorts, p.adjust(p_raw, method = "BH", n = length(cohorts)))]
    matched <- rbindlist(checks)
    if (any(!matched$same_persons_Mref_M0_M1 | !matched$same_supported_target_Mref_M1) || any(!primary_tests$same_persons |
        !primary_tests$nested_design))
        stop("Matched comparison checks failed.")
    write_csv(results, "04_conditional_risks.csv")
    write_csv(results[analysis %in% c("observed_complete", "survivor_IPOW"), .(cohort, model, analysis,
        N, events, beta, beta_ci_low, beta_ci_high, OR, OR_low, OR_high, OR_P75_vs_P25, OR_P75_vs_P25_low,
        OR_P75_vs_P25_high, beta_valid_draws, bootstrap_B, coefficient_status)], "04_history_coefficients.csv")
    write_csv(primary_tests, "04_increment_tests.csv")
    write_csv(boot_table[beta_valid == FALSE | risk_valid == FALSE, .N, by = .(cohort, model, analysis,
        reason)], "03_bootstrap_failure_summary.csv")
    write_csv(matched, "05_matched_sample_and_target_checks.csv")
    hashes_after <- unname(tools::md5sum(inputs))
    integrity <- data.table(input = names(inputs), path = unname(inputs), md5_before = hashes_before,
        md5_after = hashes_after, unchanged = hashes_before == hashes_after)
    write_csv(integrity, "06_inputs_unchanged.csv")
    if (any(!integrity$unchanged))
        stop("An input changed during execution.")
    writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
    writeLines("Completed.", file.path(out, "MOBILITY_MODELS_COMPLETE.txt"))
})
