if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
options(stringsAsFactors = FALSE, warn = 1)
candidate_path <- config$candidate
candidate_gate_path <- file.path(dirname(config$candidate), "dynamic_candidate_gates.csv")
candidate_lock_path <- file.path(dirname(config$candidate), "dynamic_candidate_lock.txt")
out_dir <- dirname(config$linear_contrasts)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
required_inputs <- c(candidate_path, candidate_gate_path, candidate_lock_path)
if (any(!file.exists(required_inputs))) {
    stop("Missing candidate input, feasibility gates or candidate lock.")
}
pkgs <- c("survival", "dplyr", "tidyr", "purrr", "readr", "tibble")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install before running: ", paste(miss, collapse = ", "))
suppressPackageStartupMessages({
    library(survival)
    library(dplyr)
    library(tidyr)
    library(purrr)
    library(readr)
    library(tibble)
})
main_cohorts <- c("HRS", "MHAS", "SHARE")
fit_cohorts <- c(main_cohorts, "ELSA")
band_levels <- c("lt65", "65_74", "75_84", "ge85")
band_labels <- c("<65", "65-74", "75-84", ">=85")
components <- c("H_A", "D_A", "H_F", "D_F")
band_terms <- as.vector(outer(components, band_levels, paste, sep = "__"))
g <- read_csv(candidate_gate_path, show_col_types = FALSE)
if (!all(g$pass %in% TRUE)) stop("The dynamic-candidate feasibility gates are not all passed.")
dat <- readRDS(candidate_path)
needed <- c("cohort", "cohort_role", "subject_id", "interval_start_age", "interval_end_age", "interval_event",
    "H_A", "D_A", "H_F", "D_F", "prior_n", "sex_baseline", "education_z", "calendar_year_c")
if (!all(needed %in% names(dat))) stop("Candidate is missing: ", paste(setdiff(needed, names(dat)), collapse = ", "))
dat <- dat %>% mutate(cohort = as.character(cohort), subject_id = as.character(subject_id), interval_event = as.logical(interval_event)) %>%
    group_by(cohort, subject_id) %>% arrange(interval_start_age, .by_group = TRUE) %>% mutate(entry_calendar_year_c = first(calendar_year_c)) %>%
    ungroup()
if (anyDuplicated(dat %>% select(cohort, subject_id, interval_start_age))) stop("Duplicate candidate interval starts.")
if (!all(main_cohorts %in% dat$cohort)) stop("A main cohort is absent.")
charls_support <- dat %>% filter(cohort == "CHARLS") %>% summarise(subjects = n_distinct(subject_id),
    intervals = n(), deaths = sum(interval_event))
write_csv(charls_support, file.path(out_dir, "CHARLS_support_only.csv"), na = "")
prepare_cohort <- function(d) {
    x <- d
    x <- x %>% select(cohort, subject_id, interval_start_age, interval_end_age, interval_event, H_A,
        D_A, H_F, D_F, sex_baseline, education_z, entry_calendar_year_c)
    if (!nrow(x))
        return(x)
    sp <- survSplit(Surv(interval_start_age, interval_end_age, interval_event) ~ ., data = x, cut = c(65,
        75, 85), episode = "age_episode") %>% mutate(age_band = factor(case_when(interval_start_age <
        65 ~ "lt65", interval_start_age < 75 ~ "65_74", interval_start_age < 85 ~ "75_84", TRUE ~ "ge85"),
        levels = band_levels), sex_f = factor(sex_baseline))
    for (cmp in components) for (b in band_levels) {
        nm <- paste(cmp, b, sep = "__")
        sp[[nm]] <- ifelse(sp$age_band == b, sp[[cmp]], 0)
    }
    sp
}
rhs_primary <- paste(c(band_terms, "sex_f", "education_z", "entry_calendar_year_c"), collapse = " + ")
fit_cohort <- function(cohort_name) {
    d <- dat %>% filter(cohort == cohort_name)
    sp <- prepare_cohort(d)
    form <- as.formula(paste("Surv(interval_start_age, interval_end_age, interval_event) ~", rhs_primary))
    fit <- tryCatch(coxph(form, data = sp, ties = "efron", id = subject_id, robust = TRUE, model = FALSE,
        x = FALSE, y = FALSE), error = function(e) e)
    ok <- !inherits(fit, "error") && !is.null(fit$coefficients) && all(is.finite(coef(fit))) && all(is.finite(diag(vcov(fit))))
    list(status = tibble(cohort = cohort_name, variant = "primary", success = ok, subjects = n_distinct(sp$subject_id),
        rows = nrow(sp), deaths = sum(sp$interval_event), error = if (inherits(fit, "error")) conditionMessage(fit) else if (!ok) "nonfinite_or_nonconverged" else ""),
        fit = if (ok) fit else NULL)
}
fits <- setNames(lapply(fit_cohorts, fit_cohort), fit_cohorts)
status <- bind_rows(lapply(fits, `[[`, "status"))
write_csv(status, file.path(out_dir, "model_status.csv"), na = "")
if (nrow(status) != 4 || !all(status$success)) stop("A time-updated mortality model failed. Inspect model_status.csv.")
estimates <- imap_dfr(fits, function(result, cohort) {
    b <- coef(result$fit)
    se <- sqrt(diag(vcov(result$fit)))
    tibble(cohort = cohort, variant = "primary", term = names(b), beta = unname(b), se = unname(se),
        hr = exp(beta), ci_low = exp(beta - 1.96 * se), ci_high = exp(beta + 1.96 * se), z = beta / se,
        p = 2 * pnorm(abs(z), lower.tail = FALSE))
})
write_csv(estimates, file.path(out_dir, "all_cohort_estimates.csv"), na = "")
contrast_one <- function(cohort, domain, age_band) {
    fit <- fits[[cohort]]$fit
    nm <- names(coef(fit))
    h <- paste0("H_", domain, "__", age_band)
    d <- paste0("D_", domain, "__", age_band)
    L <- rep(0, length(nm))
    names(L) <- nm
    L[h] <- 1
    L[d] <- -1
    beta <- sum(L * coef(fit))
    se <- sqrt(as.numeric(t(L) %*% vcov(fit) %*% L))
    tibble(cohort = cohort, domain = domain, age_band = age_band, contrast = "history_minus_deviation",
        beta = beta, se = se, ratio_of_HRs = exp(beta), ci_low = exp(beta - 1.96 * se), ci_high = exp(beta +
            1.96 * se), p = 2 * pnorm(abs(beta / se), lower.tail = FALSE))
}
contrasts <- crossing(cohort = fit_cohorts, domain = c("A", "F"), age_band = band_levels) %>% pmap_dfr(contrast_one)
write_csv(contrasts, file.path(out_dir, "history_vs_deviation_contrasts.csv"), na = "")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
