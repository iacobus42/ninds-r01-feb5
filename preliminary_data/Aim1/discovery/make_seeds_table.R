library(tidyverse)

schrag_symptoms <- tribble(
  ~ domain,      ~ feature,         ~ prefix,
  "motor",       "gait",            "R26",
  "motor",       "neck pain",       "M54.2",
  "motor",       "shoulder pain",   "M25.51",
  "motor",       "joint stiffness", "M25.6",
  "motor",       "tremor",          c("G25.0", "G25.1", "G25.2", "R25.1"),
  "psychiatric", "anxiety",         c("F41.0", "F41.1", "F41.9"),
  "psychiatric", "depression",      c("F32", "F33"),
  "psychiatric", "memory",          c("F06.7", "R41.3", "R41.8", "G31.84"),
  "sensory",     "hearing loss",    c("H91.2", "H91.9"),
  "sensory",     "smell",           "R43.0",
  "sensory",     "skin sensation",  c("R20.0", "R20.1", "R20.2", "R20.3"),
  "sensory",     "visual",          "H53.1",
  "sensory",     "pain",            c("R52", "G89.2", "G89.4"),
  "sleep",       "restless legs",   "G25.81",
  "sleep",       "hypersomnia",     c("F51.1", "G47.1"),
  "sleep",       "insomnia",        c("F51.0", "G47.0"),
  "sleep",       "other sleep",     c("F51.8", "F51.9", "G47.2", "G47.9"),
  "sleep",       "parasomnia",      c("F51.3", "F51.4", "F51.5", "G47.8", "G47.5"),
  "sleep",       "sleep apnea",     "G47.3",
  "skin",        "dermatophytosis", "B35",
  "skin",        "psoriasis",       "L40",
  "skin",        "seborrheic",      "L21",
  "autonomic",   "constipation",    "K59.0",
  "autonomic",   "dizziness",       "R42",
  "autonomic",   "fatigue",         c("G93.3", "R53.8"),
  "autonomic",   "urinary",         c("N31", "N32.81", "N39.4", "R32", "R35.0", "R39.15"),
  "autonomic",   "hypotension",     c("I95", "R03.1"),
  "autonomic",   "sexual",          c("F52.0", "F52.1", "F52.2", "F52.8", "F52.9", "N52")
)

exclude <- stringr::str_replace(c("R41.82", "I95.3", "I95.81", "N52.3"), "\\.", "")
exclude_pattern <- str_c("^(", str_c(exclude, collapse = "|"), ")")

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

phecode_membership <- vector("list", nrow(schrag_symptoms))
for (i in 1:nrow(schrag_symptoms)) {
  domain <- schrag_symptoms$domain[[i]]
  feature <- schrag_symptoms$feature[[i]]
  codes <- schrag_symptoms$prefix[[i]]

  include_pattern <- str_c(
    str_c("^(", str_c(stringr::str_replace(codes, "\\.", ""), collapse = "|"), ")")
  )

  phecode_membership[[i]] <- tbl(db, "phecode_map") |>
    filter(icd_version == 10) |>
    filter(
      stringr::str_detect(dx, include_pattern),
      !stringr::str_detect(dx, exclude_pattern)
    ) |>
    collect() |>
    mutate(
      domain = domain,
      feature = feature
    )
}

phecode_membership <- phecode_membership |>
  bind_rows()

DBI::dbWriteTable(
  db,
  "schrag_symptom_phecodes",
  phecode_membership,
  temporary = TRUE,
  overwrite = TRUE
)

phecode_purity <- tbl(db, "outpatient_dx") |>
  semi_join(
    tbl(db, "cohort"),
    join_by(
      "enrolid",
      "date" < "index_date"
    ) 
  ) |>
  filter(icd_version == 10) |>
  select(enrolid, date, icd_version, dx) |>
  distinct() |>
  inner_join(
    tbl(db, "phecode_map"),
    join_by("icd_version", "dx")
  ) |>
  left_join(
    tbl(db, "schrag_symptom_phecodes"),
    join_by("phecode", "icd_version", "dx")
  ) |>
  mutate(
    domain = case_when(
      is.na(domain) ~ "none",
      .default = domain
    )
  ) |>
  group_by(phecode) |>
  count(domain) |>
  summarize(
    pct_any = sum(n[domain != "none"]) / sum(n) * 100,
    pct_motor = sum(n[domain == "motor"]) / sum(n) * 100,
    pct_psychiatric = sum(n[domain == "psychiatric"]) / sum(n) * 100,
    pct_sensory = sum(n[domain == "sensory"]) / sum(n) * 100,
    pct_sleep = sum(n[domain == "sleep"]) / sum(n) * 100,
    pct_skin = sum(n[domain == "skin"]) / sum(n) * 100,
    pct_autonomic = sum(n[domain == "autonomic"]) / sum(n) * 100
  ) |>
  mutate(
    pct_any = ifelse(is.na(pct_any), 0, as.numeric(pct_any)),
    pct_motor = ifelse(is.na(pct_motor), 0, as.numeric(pct_motor)),
    pct_psychiatric = ifelse(is.na(pct_psychiatric), 0, as.numeric(pct_psychiatric)),
    pct_sensory = ifelse(is.na(pct_sensory), 0, as.numeric(pct_sensory)),
    pct_sleep = ifelse(is.na(pct_sleep), 0, as.numeric(pct_sleep)),
    pct_skin = ifelse(is.na(pct_skin), 0, as.numeric(pct_skin)),
    pct_autonomic = ifelse(is.na(pct_autonomic), 0, as.numeric(pct_autonomic))
  ) |>
  collect()

phecode_purity |>
  filter(pct_any > 0) |>
  knitr::kable(digits = 1)

# take filters at 50% and 25% PD flagged
# assign the "majority" domain to that phecode
schrag_2022 <- phecode_purity |>
  filter(
    pct_any >= 25
  ) |>
  rename(pd_any = pct_any) |>
  pivot_longer(
    starts_with("pct"),
    names_to = "measure",
    values_to = "percent"
  ) |>
  group_by(phecode) |>
  filter(percent == max(percent)) |>
  ungroup() |>
  mutate(domain = stringr::str_replace(measure, "pct_", "")) |>
  select(phecode, pd_any, domain)

write_csv(
  schrag_2022,
  "~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/schrag_2022.csv"
)

write_csv(
  schrag_2022 |> filter(pd_any >= 50) |> select(phecode),
  "~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/schrag_2022_50pct_loocv.txt",
  col_names = FALSE
)

write_csv(
  schrag_2022 |> filter(pd_any >= 25) |> select(phecode),
  "~/grants/2027/ninds-r01-feb5/preliminary_data/Aim1/discovery/schrag_2022_25pct_loocv.txt",
  col_names = FALSE
)

DBI::dbDisconnect(db)
