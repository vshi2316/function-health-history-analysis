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
    suppressPackageStartupMessages(library(data.table))
    run <- file.path(config$result_root, "activity_landmarks")
    B <- 1000L
    which_cohorts <- c("HRS", "MHAS", "SHARE", "ELSA", "CHARLS")
    out <- file.path(config$result_root, "activity_models")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    write <- function(x, nm) fwrite(x, file.path(out, nm), na = "")
    d0 <- as.data.table(readRDS(file.path(run, "activity_landmarks.rds")))
    man <- readRDS(file.path(run, "input_manifest.rds"))
    md5_before <- unname(tools::md5sum(man$paths))
    stopifnot(identical(md5_before, man$md5))
    write(data.frame(input = names(man$paths), path = unname(man$paths), md5 = md5_before), "00_input_lineage.csv")
    rcs3 <- function(x, k) (pmax(x - k[1], 0)^3 - (k[3] - k[1]) / (k[3] - k[2]) * pmax(x - k[2], 0)^3 +
        (k[2] - k[1]) / (k[3] - k[2]) * pmax(x - k[3], 0)^3) / (k[3] - k[1])^2
    fit_glm <- function(x, y, w = rep(1, length(y))) {
        qx <- qr(x, tol = 1e-09)
        keep <- sort(qx$pivot[seq_len(qx$rank)])
        lost <- setdiff(seq_len(ncol(x)), keep)
        dependency <- if (length(lost))
            qr.coef(qr(x[, keep, drop = FALSE]), x[, lost, drop = FALSE])
        else NULL
        warns <- character()
        fit <- withCallingHandlers(tryCatch(glm.fit(x = x[, keep, drop = FALSE], y = y, weights = w,
            family = quasibinomial(), control = glm.control(maxit = 50)), error = function(e) e), warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
        ok <- !inherits(fit, "error") && isTRUE(fit$converged) && fit$rank == length(keep) && all(is.finite(fit$coefficients)) &&
            !any(grepl("converg|0 or 1|infinite", warns, ignore.case = TRUE))
        if (ok) {
            bc <- setNames(rep(0, ncol(x)), colnames(x))
            bc[keep] <- fit$coefficients
            fit$coefficients <- bc
        }
        list(ok = ok, fit = fit, keep = keep, lost = lost, dependency = dependency, reason = if (inherits(fit,
            "error")) conditionMessage(fit) else if (!ok) paste(c(warns, if (!fit$converged) "Not converged",
            if (fit$rank < length(keep)) "Numerical rank failure"), collapse = " | ") else "")
    }
    estimable <- function(x, fit) !length(fit$lost) || max(abs(x[, fit$lost, drop = FALSE] - x[, fit$keep,
        drop = FALSE] %*% fit$dependency)) < 1e-07
    covered <- function(h, lo, hi, radius = 0.25) {
        h <- h[is.finite(h)]
        length(h) >= 30 && is.finite(lo) && is.finite(hi) && hi > lo && lo >= quantile(h, 0.05) - 1e-08 &&
            hi <= quantile(h, 0.95) + 1e-08 && sum(abs(h - lo) <= radius) >= 20 && sum(abs(h - hi) <=
            radius) >= 20
    }
    point_rows <- list()
    coef_rows <- list()
    status_rows <- list()
    flow_rows <- list()
    support_rows <- list()
    boot_rows <- list()
    weight_rows <- list()
    basis_rows <- list()
    pair_rows <- list()
    reference_rows <- list()
    validate_rows <- list()
    cohorts <- which_cohorts
    model_names <- c("legacy_linear_score", "score_spline", "score_component_sample", "current_components",
        "clinical_base", "clinical_adjusted", "native_ADL_zero", "components_history_sample", "activity_SRH_components",
        "native_history_components", "survivor_clinical_unweighted", "IPOW_components_raw", "IPOW_clinical_raw",
        "IPOW_clinical_trim", "composite_score", "composite_clinical")
    for (cc in cohorts) {
        d <- copy(d0[cohort == cc])
        n <- nrow(d)
        d[, `:=`(row_id, seq_len(.N))]
        hq <- as.numeric(quantile(d$H_F, c(0.25, 0.75)))
        d[, `:=`(age_c = age - 60, sex_f = as.numeric(factor(sex_baseline)) - 1, gap_recent_c = gap_years -
            median(gap_years), gap_planned_c = gap_planned - median(gap_planned))]
        agek <- as.numeric(quantile(d$age, c(0.1, 0.5, 0.9)))
        xk <- as.numeric(quantile(d$X_F, c(0.1, 0.5, 0.9)))
        d[, `:=`(age_nl, rcs3(age, agek))]
        if (any(diff(xk) <= 1e-08)) {
            ux <- sort(unique(round(d$X_F, 8)))
            xk <- ux[pmax(1, round(c(0.1, 0.5, 0.9) * (length(ux) - 1)) + 1)]
        }
        if (any(diff(xk) <= 0))
            stop("Insufficient distinct current scores: ", cc)
        d[, `:=`(X_nl, rcs3(X_F, xk))]
        basis_rows[[paste(cc, "age")]] <- data.frame(cohort = cc, variable = "age", type = "rcs3", k1 = agek[1],
            k2 = agek[2], k3 = agek[3])
        basis_rows[[paste(cc, "X_F")]] <- data.frame(cohort = cc, variable = "X_F", type = "rcs3", k1 = xk[1],
            k2 = xk[2], k3 = xk[3])
        current <- character()
        for (nm in c("adl_count", "iadl_count")) {
            x <- d[[nm]]
            pos <- x[is.finite(x) & x > 0]
            ks <- if (length(pos))
                c(0, as.numeric(quantile(pos, c(0.5, 0.9))))
            else rep(NA_real_, 3)
            if (length(pos) && ks[3] <= ks[2])
                ks[3] <- max(pos)
            tp <- if (length(unique(x[is.finite(x)])) < 2)
                "constant"
            else if (all(is.finite(ks)) && all(diff(ks) > 0))
                "rcs3"
            else "linear"
            if (tp != "constant")
                current <- c(current, nm)
            if (tp == "rcs3") {
                nn <- paste0(nm, "_nl")
                d[, `:=`((nn), rcs3(get(nm), ks))]
                current <- c(current, nn)
            }
            basis_rows[[paste(cc, nm)]] <- data.frame(cohort = cc, variable = nm, type = tp, k1 = ks[1],
                k2 = ks[2], k3 = ks[3])
        }
        for (level in sort(unique(d$srh[is.finite(d$srh)]))[-1]) {
            nm <- paste0("srh", level)
            d[, `:=`((nm), as.numeric(srh == level))]
            current <- c(current, nm)
        }
        nuisance <- c("H_A", "D_A", "age_c", "age_nl", "sex_f", "education_z", "year_c", "gap_recent_c",
            "gap_planned_c")
        clinical <- c("hypertension", "diabetes", "stroke", "current_smoking")
        observed <- d$observed & !d$timing_conflict
        ccomplete <- d$component_complete
        prefix <- ccomplete & d$history_complete & d$all_components_through_current
        clinic <- ccomplete & d$clinical_complete4
        component_history <- c("H_ADL", "H_IADL", "H_SRH")
        for (nm in c("H_ADL", "H_IADL", "H_SRH", "H_activity", "H_srh", "H_F")) {
            vals <- d[[nm]][is.finite(d[[nm]])]
            q <- if (length(vals))
                as.numeric(quantile(vals, c(0.25, 0.75)))
            else c(NA, NA)
            reference_rows[[paste(cc, nm)]] <- data.frame(cohort = cc, history = nm, n = length(vals),
                SD = sd(vals), low = q[1], high = q[2], tied = !is.finite(q[1]) || q[1] >= q[2])
        }
        obs_full <- d$survivor_confirmed & ccomplete
        obs_clin <- obs_full & d$clinical_complete4
        specs <- list()
        for (mm in model_names) {
            weighted <- grepl("^IPOW", mm)
            survivor_target <- weighted || mm == "survivor_clinical_unweighted"
            iscomp <- grepl("^composite", mm)
            sample <- switch(mm, legacy_linear_score = observed, score_spline = observed, score_component_sample = observed &
                ccomplete, current_components = observed & ccomplete, clinical_base = observed & clinic,
                clinical_adjusted = observed & clinic, native_ADL_zero = observed & clinic & is.finite(d$adl_count) &
                  d$adl_count == 0, components_history_sample = observed & prefix, activity_SRH_components = observed &
                  prefix, native_history_components = observed & prefix, survivor_clinical_unweighted = observed &
                  obs_clin, IPOW_components_raw = observed & obs_full, IPOW_clinical_raw = observed &
                  obs_clin, IPOW_clinical_trim = observed & obs_clin, composite_score = !is.na(d$composite_y),
                composite_clinical = !is.na(d$composite_y) & clinic)
            history <- switch(mm, activity_SRH_components = c("H_activity", "H_srh"), native_history_components = component_history,
                "H_F")
            cur <- if (mm == "legacy_linear_score")
                "X_F"
            else if (mm %in% c("score_spline", "score_component_sample", "composite_score"))
                c("X_F", "X_nl")
            else current
            addclin <- mm %in% c("clinical_adjusted", "native_ADL_zero", "survivor_clinical_unweighted",
                "IPOW_clinical_raw", "IPOW_clinical_trim", "composite_clinical")
            vars <- unique(c(history, cur, nuisance, if (addclin) clinical))
            variable <- vapply(vars, function(nm) sd(d[[nm]][sample & is.finite(d[[nm]])]) > 1e-10, logical(1))
            removed <- vars[!variable]
            vars <- vars[variable]
            X <- cbind(`(Intercept)` = 1, as.matrix(d[, ..vars]))
            X[!is.finite(X)] <- NA_real_
            scales <- apply(X[sample, , drop = FALSE], 2, sd)
            scales[1] <- 1
            X <- sweep(X, 2, scales, "/")
            qr0 <- qr(X[sample, , drop = FALSE], tol = 1e-09)
            keepcols <- sort(qr0$pivot[seq_len(qr0$rank)])
            aliased <- setdiff(colnames(X), colnames(X)[keepcols])
            if (length(aliased))
                removed <- c(removed, paste0("aliased:", aliased))
            X <- X[, keepcols, drop = FALSE]
            scales <- scales[keepcols]
            yy <- if (iscomp)
                d$composite_y
            else d$y
            ss <- which(sample)
            good <- length(ss) > 0 && all(is.finite(X[ss, , drop = FALSE])) && all(yy[ss] %in% 0:1)
            opool <- if (mm == "IPOW_components_raw")
                which(obs_full)
            else if (survivor_target)
                which(obs_clin)
            else integer()
            OX <- NULL
            if (weighted) {
                ovars <- unique(c("H_F", current, nuisance, if (mm != "IPOW_components_raw") clinical))
                ovars <- ovars[vapply(ovars, function(nm) length(unique(d[[nm]][opool])) > 1, logical(1))]
                OX <- cbind(`(Intercept)` = 1, as.matrix(d[, ..ovars]))
                osc <- apply(OX[opool, , drop = FALSE], 2, sd)
                osc[1] <- 1
                osc[osc < 1e-10] <- 1
                OX <- sweep(OX, 2, osc, "/")
                oq <- qr(OX[opool, , drop = FALSE], tol = 1e-09)
                OX <- OX[, sort(oq$pivot[seq_len(oq$rank)]), drop = FALSE]
            }
            comp_support <- !mm %in% c("legacy_linear_score", "score_spline", "composite_score")
            target <- rep(FALSE, n)
            contrasts <- if (length(history))
                history
            else character()
            contrast_specs <- list()
            for (hh in contrasts) {
                q <- if (hh == "H_F")
                  hq
                else as.numeric(quantile(d[[hh]][is.finite(d[[hh]])], c(0.25, 0.75)))
                groups <- if (comp_support)
                  d$current_profile
                else {
                  br <- unique(as.numeric(quantile(d$X_F, seq(0, 1, length.out = 6))))
                  as.character(cut(d$X_F, breaks = br, include.lowest = TRUE))
                }
                if (hh != "H_F")
                  for (other in setdiff(history, hh)) {
                    ux <- unique(as.numeric(quantile(d[[other]][is.finite(d[[other]])], c(0, 0.25, 0.5,
                      0.75, 1))))
                    cells <- if (length(ux) > 1)
                      as.character(cut(d[[other]], breaks = ux, include.lowest = TRUE))
                    else "constant"
                    groups <- paste(groups, cells, sep = "|")
                  }
                tar <- rep(FALSE, n)
                radius <- if (hh == "H_F")
                  0.25
                else 0.25 * sd(d[[hh]][is.finite(d[[hh]])])
                for (gg in unique(groups[sample])) {
                  keep <- sample & groups %in% gg
                  h <- d[[hh]][keep]
                  yes <- covered(h, q[1], q[2], radius)
                  support_rows[[paste(cc, mm, hh, gg)]] <- data.frame(cohort = cc, model = mm, history = hh,
                    current_and_other_history_cell = gg, n = sum(keep), H_low = q[1], H_high = q[2],
                    supported = yes)
                  if (yes)
                    tar <- tar | if (survivor_target)
                      (seq_len(n) %in% opool & groups %in% gg)
                    else keep
                }
                contrast_specs[[hh]] <- list(low = q[1], high = q[2], target = tar, supported = any(tar) &&
                  hh %in% colnames(X))
            }
            specs[[mm]] <- list(X = X, scales = scales, y = yy, sample = sample, ss = ss, contrasts = contrast_specs,
                weighted = weighted, OX = OX, opool = opool, trim = mm == "IPOW_clinical_trim", valid = good,
                history = history, removed = removed)
            flow_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, n = sum(sample), events = sum(yy[sample],
                na.rm = TRUE), parameters = ncol(X), removed_constants = paste(removed, collapse = " | "),
                formula = paste("outcome ~", paste(vars, collapse = " + ")))
        }
        getweights <- function(s, ix, record = FALSE) {
            full <- ix[ix %in% s$opool]
            ans <- fit_glm(s$OX[full, , drop = FALSE], as.numeric(d$observed[full]))
            if (!ans$ok || !estimable(s$OX[full, , drop = FALSE], ans))
                return(list(ok = FALSE, reason = paste("Observation model:", ans$reason)))
            prob <- plogis(drop(s$OX[full, , drop = FALSE] %*% ans$fit$coefficients))
            if (any(!is.finite(prob) | prob <= 0))
                return(list(ok = FALSE, reason = "Nonpositive observation probability"))
            seen <- d$observed[full]
            weights <- mean(seen) / prob[seen]
            quant <- as.numeric(quantile(weights, c(0.01, 0.99)))
            final <- if (s$trim)
                pmin(pmax(weights, quant[1]), quant[2])
            else weights
            if (record)
                return(list(ok = TRUE, indices = full[seen], weights = final, diag = data.frame(survivor_n = length(full),
                  observed_n = sum(seen), p_min = min(prob), p_p01 = quantile(prob, 0.01), p_median = median(prob),
                  p_p99 = quantile(prob, 0.99), p_max = max(prob), weight_min = min(weights), weight_p01 = quant[1],
                  weight_p99 = quant[2], weight_max = max(weights), effective_n = sum(final)^2 / sum(final^2),
                  fraction_truncated = if (s$trim) mean(weights < quant[1] | weights > quant[2]) else 0)))
            list(ok = TRUE, indices = full[seen], weights = final)
        }
        estimate <- function(s, ix, record = FALSE) {
            train <- ix[s$sample[ix]]
            weights <- rep(1, length(train))
            wd <- NULL
            if (s$weighted) {
                wd <- getweights(s, ix, record)
                if (!wd$ok)
                  return(list(ok = FALSE, reason = wd$reason))
                train <- wd$indices
                weights <- wd$weights
            }
            if (!s$valid || length(unique(s$y[train])) < 2)
                return(list(ok = FALSE, reason = "Insufficient complete covariates or outcome variation"))
            fit <- fit_glm(s$X[train, , drop = FALSE], s$y[train], weights)
            if (!fit$ok)
                return(list(ok = FALSE, reason = fit$reason))
            b <- fit$fit$coefficients
            rs <- list()
            for (hh in names(s$contrasts)) {
                z <- s$contrasts[[hh]]
                ti <- ix[z$target[ix]]
                rr <- c(risk_low = NA_real_, risk_high = NA_real_, risk_difference_per1000 = NA_real_)
                xxlo <- s$X[ti, , drop = FALSE]
                xxhi <- xxlo
                if (hh %in% colnames(xxlo)) {
                  xxlo[, hh] <- z$low / s$scales[[hh]]
                  xxhi[, hh] <- z$high / s$scales[[hh]]
                }
                is_supported <- z$supported && length(ti) > 0 && estimable(xxlo, fit) && estimable(xxhi,
                  fit)
                if (is_supported) {
                  raw_b <- b[[hh]] / s$scales[[hh]]
                  lp <- drop(s$X[ti, , drop = FALSE] %*% b) - raw_b * d[[hh]][ti]
                  rr[1] <- mean(plogis(lp + raw_b * z$low))
                  rr[2] <- mean(plogis(lp + raw_b * z$high))
                  rr[3] <- 1000 * (rr[2] - rr[1])
                }
                rs[[hh]] <- data.frame(history = hh, low = z$low, high = z$high, target_n = length(ti),
                  supported = is_supported, t(rr))
            }
            hist <- intersect(s$history, names(b))
            hb <- b[hist] / s$scales[hist]
            for (hh in hist) {
                unit <- matrix(0, 1, ncol(s$X))
                unit[1, match(hh, colnames(s$X))] <- 1
                if (!estimable(unit, fit))
                  hb[[hh]] <- NA_real_
            }
            list(ok = TRUE, reason = "", fit = if (record) fit$fit else NULL, beta = hb, risks = rbindlist(rs),
                weight = wd)
        }
        for (mm in model_names) {
            s <- specs[[mm]]
            a <- estimate(s, seq_len(n), TRUE)
            status_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, success = a$ok, reason = a$reason)
            if (a$ok) {
                pp <- copy(a$risks)
                pp[, `:=`(cohort = cc, model = mm)]
                point_rows[[paste(cc, mm)]] <- pp
                for (hh in s$history) coef_rows[[paste(cc, mm, hh)]] <- data.frame(cohort = cc, model = mm,
                  history = hh, beta = if (hh %in% names(a$beta))
                    a$beta[[hh]]
                  else NA_real_, estimable = hh %in% names(a$beta) && is.finite(a$beta[[hh]]))
                if (s$weighted) {
                  dd <- a$weight$diag
                  dd$cohort <- cc
                  dd$model <- mm
                  weight_rows[[paste(cc, mm)]] <- dd
                }
                saveRDS(list(coefficients_scaled = a$fit$coefficients, column_scales = s$scales, model = mm,
                  n = sum(s$sample), removed = s$removed), file.path(out, paste0("model_summary_", cc,
                  "_", mm, ".rds")))
                if (nrow(pp) && any(pp$supported)) {
                  h <- pp$history[which(pp$supported)[1]]
                  z <- s$contrasts[[h]]
                  ti <- which(z$target)[1]
                  xx <- s$X[ti, , drop = FALSE]
                  xx[, h] <- z$low / s$scales[[h]]
                  p <- plogis(drop(xx %*% a$fit$coefficients))
                  ref <- plogis(drop(s$X[ti, , drop = FALSE] %*% a$fit$coefficients) + a$fit$coefficients[[h]] / s$scales[[h]] *
                    (z$low - d[[h]][ti]))
                  validate_rows[[paste(cc, mm)]] <- data.frame(cohort = cc, model = mm, error = abs(p -
                    ref))
                  stopifnot(abs(p - ref) < 1e-10)
                }
            }
        }
        for (pp in list(c("score_component_sample", "current_components"), c("clinical_base", "clinical_adjusted"),
            c("components_history_sample", "activity_SRH_components"), c("survivor_clinical_unweighted",
                "IPOW_clinical_raw"))) {
            s1 <- specs[[pp[1]]]
            s2 <- specs[[pp[2]]]
            pair_rows[[paste(cc, pp[1])]] <- data.frame(cohort = cc, pair = paste(pp, collapse = " vs "),
                same_persons = identical(s1$sample, s2$sample), same_target = if (pp[1] == "components_history_sample")
                  NA
                else identical(s1$contrasts$H_F$target, s2$contrasts$H_F$target))
        }
        write(rbindlist(status_rows, fill = TRUE), "02_model_status.csv")
        write(rbindlist(point_rows, fill = TRUE), "02_point_risks.csv")
        write(rbindlist(flow_rows), "01_model_samples.csv")
        write(rbindlist(weight_rows, fill = TRUE), "02_observation_weights.csv")
        write(rbindlist(support_rows, fill = TRUE), "01_empirical_support.csv")
        set.seed(20261211 + match(cc, c("HRS", "MHAS", "SHARE", "ELSA", "CHARLS")))
        for (bb in seq_len(B)) {
            ix <- sample.int(n, n, replace = TRUE)
            for (mm in model_names) {
                s <- specs[[mm]]
                if (!status_rows[[paste(cc, mm)]]$success)
                  next
                a <- estimate(s, ix)
                if (!a$ok) {
                  boot_rows[[paste(cc, bb, mm, "failed")]] <- data.frame(cohort = cc, replicate = bb,
                    model = mm, history = NA_character_, valid = FALSE, reason = a$reason)
                }
                else for (hh in s$history) {
                  rr <- a$risks[history == hh]
                  boot_rows[[paste(cc, bb, mm, hh)]] <- data.frame(cohort = cc, replicate = bb, model = mm,
                    history = hh, valid = hh %in% names(a$beta) && is.finite(a$beta[[hh]]), beta = if (hh %in%
                      names(a$beta))
                      a$beta[[hh]]
                    else NA_real_, risk_valid = nrow(rr) > 0 && isTRUE(rr$supported) && all(is.finite(as.matrix(rr[,
                      .(risk_low, risk_high, risk_difference_per1000)]))), risk_low = if (nrow(rr))
                      rr$risk_low
                    else NA_real_, risk_high = if (nrow(rr))
                      rr$risk_high
                    else NA_real_, risk_difference_per1000 = if (nrow(rr))
                      rr$risk_difference_per1000
                    else NA_real_, reason = "")
                }
            }
            if (bb %% 25 == 0 || bb == B) {
                write(rbindlist(boot_rows, fill = TRUE), "03_bootstrap_draws.csv")
                invisible(gc())
            }
        }
    }
    points <- rbindlist(point_rows, fill = TRUE)
    betas <- rbindlist(coef_rows, fill = TRUE)
    boots <- rbindlist(boot_rows, fill = TRUE)
    {
        results <- rbindlist(lapply(seq_len(nrow(points)), function(i) {
            r <- points[i]
            z <- boots[cohort == r$cohort & model == r$model & history == r$history & risk_valid %in%
                TRUE]
            enough <- nrow(z) >= max(200, ceiling(0.9 * B))
            for (nm in c("risk_low", "risk_high", "risk_difference_per1000")) {
                q <- if (enough)
                  quantile(z[[nm]], c(0.025, 0.975))
                else c(NA, NA)
                r[, `:=`((paste0(nm, "_ci_low")), q[1])]
                r[, `:=`((paste0(nm, "_ci_high")), q[2])]
            }
            r[, `:=`(bootstrap_B = B, bootstrap_valid = nrow(z), status = if (!supported)
                "unsupported_or_tied_history_contrast"
            else if (!enough)
                "bootstrap_CI_not_established"
            else "estimated")]
            r
        }), fill = TRUE)
        coef_results <- rbindlist(lapply(seq_len(nrow(betas)), function(i) {
            r <- betas[i]
            z <- boots[cohort == r$cohort & model == r$model & history == r$history & valid %in% TRUE]
            enough <- nrow(z) >= max(200, ceiling(0.9 * B))
            q <- if (enough)
                quantile(z$beta, c(0.025, 0.975))
            else c(NA, NA)
            r[, `:=`(OR = exp(beta), OR_low = exp(q[1]), OR_high = exp(q[2]), bootstrap_B = B, bootstrap_valid = nrow(z),
                status = if (!estimable)
                  "constant_history_not_estimable"
                else if (enough)
                  "estimated"
                else "bootstrap_CI_not_established")]
            r
        }), fill = TRUE)
        write(results, "04_conditional_risks.csv")
        write(coef_results, "04_history_coefficients.csv")
    }
    write(rbindlist(reference_rows), "01_history_reference_values.csv")
    write(rbindlist(basis_rows), "01_current_component_basis.csv")
    write(rbindlist(pair_rows), "02_matched_person_and_target_checks.csv")
    stopifnot(all(rbindlist(pair_rows)$same_persons), all(rbindlist(pair_rows)$same_target %in% c(TRUE,
        NA)))
    write(rbindlist(validate_rows), "02_risk_calculation_checks.csv")
    write(rbindlist(status_rows), "02_model_status.csv")
    integrity <- data.frame(input = names(man$paths), before = md5_before, after = unname(tools::md5sum(man$paths)))
    integrity$unchanged <- integrity$before == integrity$after
    write(integrity, "04_inputs_unchanged.csv")
    stopifnot(all(integrity$unchanged))
    writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
    marker <- "ACTIVITY_MODELS_COMPLETE.txt"
    writeLines("Completed.", file.path(out, marker))
})
