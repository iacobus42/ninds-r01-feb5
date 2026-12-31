library(tidyverse)
library(fixest)

args <- commandArgs(trailingOnly = TRUE)
feature_index <- as.numeric(args[[1]])

features <- c(
  "anxiety", "psoriasis", "pain", "restless legs", "hypersomnia", 
  "fatigue", "neck pain", "hypotension", "smell and taste", "dermatophytosis", 
  "skin sensations", "constipation", "gait", "joint stiffness", 
  "memory", "tremor", "insomnia", "depression", "dizziness", "hearing loss", 
  "urinary", "circadian/other sleep", "sleep apnea", "visual disturbances", 
  "parasomnia", "seborrheic dermatitis", "sexual dysfunction"
)

target_feature <- features[feature_index]

print(feature_index)
print(target_feature)

fixest::setFixest_nthreads(as.integer(Sys.getenv("NSLOTS")))
fit_paths <- "/Shared/lss_jsimmeri/data/grants/2027/ninds-r01/aim1/schrag_fits/feature/"
loocv_path <- "/Shared/lss_jsimmeri/data/grants/2027/ninds-r01/aim1/loocv/feature/"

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
db <- connect_to_duckdb(db_path)

target_phecodes <- tbl(db, "schrag_features") |>
  filter(feature == target_feature)

target <- tbl(db, "aggregated_phecodes") |>
  semi_join(target_phecodes, "phecode") |>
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
  anti_join(
    tbl(db, "schrag_features"),
    "phecode"
  ) |>
  group_by(strata, case, relative_time_period) |>
  summarize(
    n_events = sum(n_events),
    .groups = "drop"
  ) |>
  right_join(
    tbl(db, "pop_at_risk"),
    join_by("strata", "case", "relative_time_period" == "time_period")
  ) 

outcomes <- union_all(
  target |>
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

model_data <- outcomes |>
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

model <- feglm(
  n_events ~ 
    i(relative_time_period, case, -20) + 
    i(relative_time_period, interaction_term, -20) | 
    code_type^case + code_type^relative_time_period + code_type^age_at_t + code_type^female,
  data = model_data |> filter(relative_time_period >= -30),
  family = quasipoisson(),
  offset = ~ log(days_at_risk),
  vcov = ~ strata,
  lean = TRUE
) |>
  broom::tidy()

target_file_name <- stringr::str_replace(target_feature, '\\/', ' ')
write_rds(
  model,
  glue::glue("{fit_paths}/{target_file_name}.rds")
)

# LOOCV for domain
loocv_target_phecodes <- tbl(db, "schrag_features") |>
  semi_join(
    target_phecodes, "domain"
  ) |>
  filter(feature != target_feature)

target <- tbl(db, "aggregated_phecodes") |>
  semi_join(loocv_target_phecodes, "phecode") |>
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

outcomes <- union_all(
  target |>
    mutate(
      code_type = "target"
    ),
  tide |>
    mutate(
      code_type = "tide"
    )
)

model_data <- outcomes |>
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

model <- feglm(
  n_events ~ 
    i(relative_time_period, case, -20) + 
    i(relative_time_period, interaction_term, -20) | 
    code_type^case + code_type^relative_time_period + code_type^age_at_t + code_type^female,
  data = model_data |> filter(relative_time_period >= -30),
  family = quasipoisson(),
  offset = ~ log(days_at_risk),
  vcov = ~ strata,
  lean = TRUE
) |>
  broom::tidy()

write_rds(
  model,
  glue::glue("{loocv_path}/{target_file_name}.rds")
)

DBI::dbDisconnect(db)
