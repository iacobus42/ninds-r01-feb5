library(tidyverse)
library(fixest)

fixest::setFixest_nthreads(as.integer(Sys.getenv("NSLOTS")))

connect_to_duckdb <- function(path, read_only = TRUE, cores = 28, mem_limit = "512GB", temp_dir = "/nfsscratch/Users/jsimmeri/duckdb_tmp/") {
  if (!dir.exists(temp_dir)) {
    dir.create(temp_dir)
  }

  duckdb_con <- DBI::dbConnect(
    duckdb::duckdb(),
    path,
    read_only = read_only,
    bigint = "integer64"
  )

  DBI::dbExecute(duckdb_con, glue::glue("SET memory_limit = '{mem_limit}';"))
  DBI::dbExecute(duckdb_con, glue::glue("SET threads = {cores};"))
  DBI::dbExecute(duckdb_con, glue::glue("SET temp_directory = '{temp_dir}';"))
  DBI::dbExecute(duckdb_con, "SET max_temp_directory_size = '500GB';")
  DBI::dbExecute(duckdb_con, "SET preserve_insertion_order = false;")
  return(duckdb_con)
}

db_path <- "/Shared/lss_jsimmeri/data/pd-db/data.duckdb"

seed_path <- "~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/schrag_2022.csv"

fit_paths <- glue::glue(
  "/Shared/lss_jsimmeri/data/grants/2027/ninds-r01/aim1/loocv/"
)

# Construct List of Target, Tide Phecodes
seeds <- read_csv(
  seed_path,
  col_types = cols(
    phecode = col_character(),
    pd_any = col_number(),
    domain = col_character()
  ))

args <- commandArgs(trailingOnly = TRUE)
loocv_phecode <- args[[1]]

if (file.exists(glue::glue("{fit_paths}/{loocv_phecode}.rds"))) {
  q()
}

seeds_in <- seeds |> 
  filter(phecode != loocv_phecode) |>
  pull(phecode)
seeds_domain <- seeds |>
  filter(domain == domain[phecode == loocv_phecode]) |>
  filter(phecode != loocv_phecode) |>
  pull(phecode)

# Assemble Model Data
db <- connect_to_duckdb(db_path)

overall <- tbl(db, "aggregated_phecodes") |>
  filter(phecode %in% seeds_in) |>
  group_by(
    strata, case, relative_time_period
  ) |>
  summarize(
    n_events = sum(n_events),
    .groups = "drop"
  ) |>
  right_join(
    tbl(db, "pop_at_risk"),
    join_by("strata", "case", "relative_time_period" == "time_period")
  )

domain <- tbl(db, "aggregated_phecodes") |>
  filter(phecode %in% seeds_domain) |>
  group_by(
    strata, case, relative_time_period
  ) |>
  summarize(
    n_events = sum(n_events),
    .groups = "drop"
  ) |>
  right_join(
    tbl(db, "pop_at_risk"),
    join_by("strata", "case", "relative_time_period" == "time_period")
  )

tide <- tbl(db, "aggregated_phecodes") |>
  filter(!(phecode %in% local(seeds$phecode))) |>
  group_by(strata, case, relative_time_period) |>
  summarize(
    n_events = sum(n_events),
    .groups = "drop"
  ) |>
  right_join(
    tbl(db, "pop_at_risk"),
    join_by("strata", "case", "relative_time_period" == "time_period")
  ) 

overall_outcomes <- union_all(
  overall |>
    mutate(
      code_type = "target"
    ),
  tide |>
    mutate(
      code_type = "tide"
    )
)

domain_outcomes <- union_all(
  domain |>
    mutate(
      code_type = "target"
    ),
  tide |>
    mutate(
      code_type = "tide"
    )
)

demographics <- tbl(db, "cohort") |>
  mutate(
    dx_year = floor(index_date / 365.25) + 1970
  ) |>
  inner_join(
    tbl(db, "demographics"), "enrolid"
  ) |>
  mutate(
    age = dx_year - as.numeric(dobyr)
  ) |>
  select(strata, age, female) |>
  distinct()

overall_model_data <- overall_outcomes |>
  inner_join(demographics, "strata") |>
  mutate(age_at_t = floor(age + relative_time_period / 2)) |>
  select(strata, case, relative_time_period, code_type, n_events, days_at_risk, age_at_t, female) |>
  collect() |>
  mutate(
    n_events = replace_na(n_events, 0)
  ) |>
  mutate(
    interaction_term = code_type == "target" & case == TRUE
  )

domain_model_data <- domain_outcomes |>
  inner_join(demographics, "strata") |>
  mutate(age_at_t = floor(age + relative_time_period / 2)) |>
  select(strata, case, relative_time_period, code_type, n_events, days_at_risk, age_at_t, female) |>
  collect() |>
  mutate(
    n_events = replace_na(n_events, 0)
  ) |>
  mutate(
    interaction_term = code_type == "target" & case == TRUE
  )

DBI::dbDisconnect(db)

# Fit and Save Model
overall_model <- feglm(
  n_events ~ 
    i(relative_time_period, case, -20) + 
    i(relative_time_period, interaction_term, -20) | 
    code_type^case + code_type^relative_time_period + code_type^age_at_t + code_type^female,
  data = overall_model_data |> filter(relative_time_period >= -30),
  family = quasipoisson(),
  offset = ~ log(days_at_risk),
  vcov = ~ strata,
  lean = TRUE
)

domain_model <- feglm(
  n_events ~ 
    i(relative_time_period, case, -20) + 
    i(relative_time_period, interaction_term, -20) | 
    code_type^case + code_type^relative_time_period + code_type^age_at_t + code_type^female,
  data = domain_model_data |> filter(relative_time_period >= -30),
  family = quasipoisson(),
  offset = ~ log(days_at_risk),
  vcov = ~ strata,
  lean = TRUE
)

domain <- seeds$domain[seeds$phecode == loocv_phecode] 

results <- bind_rows(
  broom::tidy(overall_model) |>
    mutate(
      series = "pooled"
    ),
  broom::tidy(domain_model) |>
    mutate(
      series = "domain"
    )
) |>
  mutate(
    loocv = loocv_phecode,
    domain = domain
  ) |>
  select(loocv, domain, series, term, estimate, std.error)

write_rds(
  results,
  glue::glue("{fit_paths}/{loocv_phecode}.rds")
)
