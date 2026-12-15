if (!exists("config", inherits = TRUE)) {
    source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile))
        ""
    else as.character(frame$ofile)[1], "")
    source_file <- tail(source_files[nzchar(source_files)], 1)
    project_dir <- normalizePath(file.path(dirname(source_file), "../.."), winslash = "/", mustWork = TRUE)
    sys.source(file.path(project_dir, "config/config.R"), envir = environment())
}
local({
    options(stringsAsFactors = FALSE)
    suppressPackageStartupMessages({
        library(haven)
        library(dplyr)
        library(purrr)
        library(readr)
        library(tibble)
    })
    out_dir <- file.path(config$pipeline, "analysis_ready_core", "ready_v3_core4")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    schema_names <- c("cohort", "source_file", "source_type", "id", "wave", "year", "country", "age",
        "sex", "education_years", "education_level", "depression_score", "loneliness_score", "adl_count",
        "iadl_count", "adl_any", "iadl_any", "self_rated_health", "death_year", "death_month", "death_flag")
    make_na <- function(n, mode = c("numeric", "character")) {
        mode <- match.arg(mode)
        if (mode == "character")
            rep(NA_character_, n)
        else rep(NA_real_, n)
    }
    safe_pull <- function(df, nm, type = c("numeric", "character")) {
        type <- match.arg(type)
        if (!nm %in% names(df))
            return(make_na(nrow(df), type))
        x <- df[[nm]]
        if (inherits(x, "labelled"))
            x <- haven::zap_labels(x)
        if (type == "character")
            return(as.character(x))
        suppressWarnings(as.numeric(x))
    }
    safe_pull_any <- function(df, nms, type = c("numeric", "character")) {
        type <- match.arg(type)
        present <- intersect(nms, names(df))
        if (length(present) == 0)
            return(make_na(nrow(df), type))
        out <- safe_pull(df, present[[1]], type)
        if (length(present) > 1) {
            for (nm in present[-1]) out <- dplyr::coalesce(out, safe_pull(df, nm, type))
        }
        out
    }
    na_codes_to_na <- function(x, extra = c(-1, -4, -9, -10, -11, -12, -13, -14, -15, -16, -17, -18,
        88, 99, 999, 9999)) {
        x <- suppressWarnings(as.numeric(x))
        x[x %in% extra] <- NA_real_
        x
    }
    derive_binary_any <- function(x) {
        x <- na_codes_to_na(x)
        ifelse(is.na(x), NA_real_, ifelse(x > 0, 1, 0))
    }
    finalize_long <- function(df) {
        df %>% mutate(across(where(is.numeric), ~ if (cur_column() %in% c("age", "age_baseline")) {
            ifelse(.x %in% c(88, 99), as.numeric(.x), na_codes_to_na(.x))
        }
        else na_codes_to_na(.x)), adl_any = derive_binary_any(adl_count), iadl_any = derive_binary_any(iadl_count)) %>%
            select(all_of(schema_names)) %>% distinct()
    }
    build_dictionary <- function(df, cohort_name) {
        tibble(cohort = cohort_name, analysis_name = names(df), non_missing_n = map_int(df, ~ sum(!is.na(.x))),
            class = map_chr(df, ~ paste(class(.x), collapse = ";")), observed_values = map_chr(df, ~ {
                vals <- unique(.x[!is.na(.x)])
                if (length(vals) == 0)
                  return("")
                paste(head(as.character(vals), 3), collapse = " | ")
            }))
    }
    build_share_long_v3 <- function() {
        path <- config$raw_files[["SHARE_easy"]]
        x <- read_dta(path)
        tibble(cohort = "SHARE", source_file = path, source_type = "easyshare_long", id = safe_pull(x,
            "mergeid", "character"), wave = safe_pull(x, "wave"), year = safe_pull_any(x, c("int_year")),
            country = safe_pull_any(x, c("country"), "character"), age = safe_pull_any(x, c("age")),
            sex = safe_pull_any(x, c("female")), education_years = safe_pull_any(x, c("eduyears_mod")),
            education_level = safe_pull_any(x, c("isced1997_r")), depression_score = safe_pull_any(x,
                c("eurod")), loneliness_score = make_na(nrow(x)), adl_count = safe_pull_any(x, c("adlwa",
                "adla")), iadl_count = safe_pull_any(x, c("iadlza", "iadla")), self_rated_health = safe_pull_any(x,
                c("sphus")), death_year = make_na(nrow(x)), death_month = make_na(nrow(x)), death_flag = make_na(nrow(x))) %>%
            finalize_long()
    }
    build_mhas_long_v3 <- function() {
        path <- config$raw_files[["MHAS"]]
        x <- read_dta(path)
        waves <- 1:6
        years <- c(`1` = 2001, `2` = 2003, `3` = 2012, `4` = 2015, `5` = 2018, `6` = 2021)
        bind_rows(lapply(waves, function(w) {
            tibble(cohort = "MHAS", source_file = path, source_type = "gateway_harmonized_wide", id = safe_pull_any(x,
                c("rahhidnp", "unhhidnp"), "character"), wave = w, year = safe_pull_any(x, c(paste0("r",
                w, "iwy"))), country = rep("Mexico", nrow(x)), age = safe_pull_any(x, c(paste0("r", w,
                "agey"))), sex = safe_pull_any(x, c("ragender")), education_years = safe_pull_any(x,
                c("raedyrs")), education_level = safe_pull_any(x, c("raeducl", "raedisced")), depression_score = safe_pull_any(x,
                c(paste0("r", w, "depres"))), loneliness_score = make_na(nrow(x)), adl_count = safe_pull_any(x,
                c(paste0("r", w, "adltot6"), paste0("r", w, "adlfive"), paste0("r", w, "adla"))), iadl_count = safe_pull_any(x,
                c(paste0("r", w, "iadlfour"))), self_rated_health = safe_pull_any(x, c(paste0("r", w,
                "shlt"))), death_year = safe_pull_any(x, c("radyear")), death_month = safe_pull_any(x,
                c("radmonth")), death_flag = safe_pull_any(x, c("radyear")))
        })) %>% mutate(year = ifelse(is.na(year), unname(years[as.character(wave)]), year)) %>% finalize_long()
    }
    build_charls_long_v3 <- function() {
        path <- config$raw_files[["CHARLS"]]
        x <- read_dta(path)
        waves <- 1:4
        years <- c(`1` = 2011, `2` = 2013, `3` = 2015, `4` = 2018)
        bind_rows(lapply(waves, function(w) {
            tibble(cohort = "CHARLS", source_file = path, source_type = "gateway_harmonized_wide", id = safe_pull_any(x,
                c("ID"), "character"), wave = w, year = safe_pull_any(x, c(paste0("r", w, "iwy"))), country = rep("China",
                nrow(x)), age = safe_pull_any(x, c(paste0("r", w, "agey"))), sex = safe_pull_any(x, c("ragender")),
                education_years = safe_pull_any(x, c("raedyrs")), education_level = safe_pull_any(x,
                  c("raeducl")), depression_score = safe_pull_any(x, c(paste0("r", w, "cesd10"), paste0("r",
                  w, "depresl"))), loneliness_score = safe_pull_any(x, c(paste0("r", w, "flonel"))),
                adl_count = safe_pull_any(x, c(paste0("r", w, "adlwa"), paste0("r", w, "adlfive"))),
                iadl_count = safe_pull_any(x, c(paste0("r", w, "iadlza"))), self_rated_health = safe_pull_any(x,
                  c(paste0("r", w, "shlt"))), death_year = safe_pull_any(x, c("radyear")), death_month = safe_pull_any(x,
                  c("radmonth")), death_flag = safe_pull_any(x, c("radyear")))
        })) %>% mutate(year = ifelse(is.na(year), unname(years[as.character(wave)]), year)) %>% finalize_long()
    }
    build_elsa_long_v3 <- function() {
        path <- config$raw_files[["ELSA"]]
        x <- read_dta(path)
        waves <- 1:10
        years <- c(`1` = 2002, `2` = 2004, `3` = 2006, `4` = 2008, `5` = 2010, `6` = 2012, `7` = 2014,
            `8` = 2016, `9` = 2018, `10` = 2021)
        bind_rows(lapply(waves, function(w) {
            tibble(cohort = "ELSA", source_file = path, source_type = "gateway_harmonized_wide", id = safe_pull_any(x,
                c("idauniq"), "character"), wave = w, year = safe_pull_any(x, c(paste0("r", w, "iwy"))),
                country = rep("England", nrow(x)), age = safe_pull_any(x, c(paste0("r", w, "agey"))),
                sex = safe_pull_any(x, c("ragender")), education_years = safe_pull_any(x, c("raedyrs")),
                education_level = safe_pull_any(x, c("raeducl")), depression_score = safe_pull_any(x,
                  c(paste0("r", w, "cesd"), paste0("r", w, "depres"))), loneliness_score = safe_pull_any(x,
                  c(paste0("r", w, "lonely"), paste0("r", w, "lonela"))), adl_count = safe_pull_any(x,
                  c(paste0("r", w, "adlwa"), paste0("r", w, "adlfive"))), iadl_count = safe_pull_any(x,
                  c(paste0("r", w, "iadlfour"), paste0("r", w, "iadla"))), self_rated_health = safe_pull_any(x,
                  c(paste0("r", w, "shlt"))), death_year = make_na(nrow(x)), death_month = make_na(nrow(x)),
                death_flag = make_na(nrow(x)))
        })) %>% mutate(year = ifelse(is.na(year), unname(years[as.character(wave)]), year)) %>% finalize_long()
    }
    builders <- list(SHARE = build_share_long_v3, MHAS = build_mhas_long_v3, ELSA = build_elsa_long_v3,
        CHARLS = build_charls_long_v3)
    analysis_ready <- list()
    dictionary_parts <- list()
    for (nm in names(builders)) {
        dat <- builders[[nm]]()
        analysis_ready[[nm]] <- dat
        dictionary_parts[[nm]] <- build_dictionary(dat, nm)
        saveRDS(dat, file.path(out_dir, paste0(tolower(nm), "_analysis_ready_long_v3_core4.rds")))
    }
    pooled_core4 <- bind_rows(analysis_ready) %>% mutate(cohort = factor(cohort, levels = c("ELSA", "SHARE",
        "CHARLS", "MHAS")), pooled_id = paste(cohort, id, wave, sep = "::")) %>% relocate(pooled_id,
        .before = id)
    dictionary <- bind_rows(dictionary_parts) %>% arrange(cohort, analysis_name)
    saveRDS(pooled_core4, file.path(out_dir, "pooled_core4_long_v3.rds"))
    write_csv(dictionary, file.path(out_dir, "variable_dictionary_long_v3_core4.csv"), na = "")
})
local({
    options(stringsAsFactors = FALSE)
    suppressPackageStartupMessages({
        library(haven)
        library(dplyr)
        library(purrr)
        library(readr)
        library(tibble)
    })
    out_dir <- file.path(config$pipeline, "analysis_ready_core", "ready_v3_hrs")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    schema_names <- c("cohort", "source_file", "source_type", "id", "wave", "year", "country", "age",
        "sex", "education_years", "education_level", "depression_score", "loneliness_score", "adl_count",
        "iadl_count", "adl_any", "iadl_any", "self_rated_health", "death_year", "death_month", "death_flag")
    make_na <- function(n, mode = c("numeric", "character")) {
        mode <- match.arg(mode)
        if (mode == "character")
            rep(NA_character_, n)
        else rep(NA_real_, n)
    }
    safe_pull <- function(df, nm, type = c("numeric", "character")) {
        type <- match.arg(type)
        if (!nm %in% names(df))
            return(make_na(nrow(df), type))
        x <- df[[nm]]
        if (inherits(x, "labelled"))
            x <- haven::zap_labels(x)
        if (type == "character")
            return(as.character(x))
        suppressWarnings(as.numeric(x))
    }
    na_codes_to_na <- function(x, extra = c(-1, -4, -9, -10, -11, -12, -13, -14, -15, -16, -17, -18,
        88, 99, 999, 9999)) {
        x <- suppressWarnings(as.numeric(x))
        x[x %in% extra] <- NA_real_
        x
    }
    derive_binary_any <- function(x) {
        x <- na_codes_to_na(x)
        ifelse(is.na(x), NA_real_, ifelse(x > 0, 1, 0))
    }
    finalize_long <- function(df) {
        df %>% mutate(across(where(is.numeric), ~ if (cur_column() %in% c("age", "age_baseline")) {
            ifelse(.x %in% c(88, 99), as.numeric(.x), na_codes_to_na(.x))
        }
        else na_codes_to_na(.x)), adl_any = derive_binary_any(adl_count), iadl_any = derive_binary_any(iadl_count)) %>%
            select(all_of(schema_names)) %>% distinct()
    }
    build_dictionary <- function(df, cohort_name) {
        tibble(cohort = cohort_name, analysis_name = names(df), non_missing_n = map_int(df, ~ sum(!is.na(.x))),
            class = map_chr(df, ~ paste(class(.x), collapse = ";")), observed_values = map_chr(df, ~ {
                vals <- unique(.x[!is.na(.x)])
                if (length(vals) == 0)
                  return("")
                paste(head(as.character(vals), 3), collapse = " | ")
            }))
    }
    hrs_h_path <- config$raw_files[["HRS_harmonized"]]
    rand_path <- config$raw_files[["HRS"]]
    h <- haven::read_dta(hrs_h_path)
    r <- haven::read_dta(rand_path)
    dedupe_on_hhidpn <- function(df) {
        df %>% mutate(hhidpn = as.character(hhidpn)) %>% distinct(hhidpn, .keep_all = TRUE)
    }
    r <- dedupe_on_hhidpn(r)
    h <- dedupe_on_hhidpn(h)
    r_join <- r %>% rename_with(~ paste0(.x, "__r"), -hhidpn)
    h_join <- h %>% rename_with(~ paste0(.x, "__h"), -hhidpn)
    base <- full_join(r_join, h_join, by = "hhidpn")
    waves <- 1:15
    years <- c(`1` = 1992, `2` = 1994, `3` = 1996, `4` = 1998, `5` = 2000, `6` = 2002, `7` = 2004, `8` = 2006,
        `9` = 2008, `10` = 2010, `11` = 2012, `12` = 2014, `13` = 2016, `14` = 2018, `15` = 2020)
    hrs_long <- bind_rows(lapply(waves, function(w) {
        tibble(cohort = "HRS", source_file = paste(rand_path, hrs_h_path, sep = " + "), source_type = "rand_wide + gateway_harmonized_wide",
            id = base$hhidpn, wave = w, year = unname(years[as.character(w)]), country = make_na(nrow(base),
                "character"), age = safe_pull(base, paste0("r", w, "agey_e__r")), sex = safe_pull(base,
                "ragender__r"), education_years = safe_pull(base, "raeduc__r"), education_level = safe_pull(base,
                "raeducl__h"), depression_score = safe_pull(base, paste0("r", w, "cesd__r")), loneliness_score = safe_pull(base,
                paste0("r", w, "ydlonely__h")), adl_count = safe_pull(base, paste0("r", w, "adltot6__h")),
            iadl_count = safe_pull(base, paste0("r", w, "iadltot_h__h")), self_rated_health = safe_pull(base,
                paste0("r", w, "shlt__r")), death_year = make_na(nrow(base)), death_month = make_na(nrow(base)),
            death_flag = make_na(nrow(base)))
    })) %>% finalize_long()
    saveRDS(hrs_long, file.path(out_dir, "hrs_analysis_ready_long_v3.rds"))
    write_csv(build_dictionary(hrs_long, "HRS"), file.path(out_dir, "variable_dictionary_long_v3_hrs.csv"),
        na = "")
})
