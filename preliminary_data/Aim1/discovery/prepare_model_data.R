# Table of Contents
# 1. Develop Reference PD Series
# 2. Calculate IRRs for all phecodes
# 3. Show correlation between phecode and PD reference series
# 4. Find phecodes with elevated incidence during the pre-workout period
# 5. Develop filter using LOOCV using only strict seeds
# 6. Validate filter using expansion seeds
# 7. Inspect and select possible misattributions

# Parameters and Initalization
## Package Load
library(tidyverse)

## Paths
# Where to find the database for the cohort
db_path <- "/Shared/lss_jsimmeri/data/pd-db/data.duckdb"

# What are the seed conditions as flagged by LN
seed_path <- "~/projects/pd-db/R/analysis/neilson_phecodes.xlsx"

# Location of the feglm() fits for the by phecode model
fit_paths <- glue::glue(
  "/Shared/lss_jsimmeri/data/grants/2027/ninds-r01/aim1/phecode_fits/"
)

output_dir <- "/nfsscratch/Users/jsimmeri/pd-db/r01-a0/find_features/"
#"~/projects/pd-db/r01-a0/aim1/find_features/"

## Parameters
bin_width <- 180

# Functions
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

# Generate Model Data for Fitting
## Find Common Phecodes
db <- connect_to_duckdb(db_path, read_only = FALSE)

outpatient_phecodes <- tbl(db, "outpatient_dx") |>
  semi_join(
    tbl(
      db, "cohort"
    ),
    join_by(
      "enrolid",
      "date" >= "start_date",
      "date" < "index_date"
    ) 
  ) |>
  inner_join(
    tbl(db, "phecode_map"),
    join_by("icd_version", "dx")
  ) |>
  select(
    enrolid, date, phecode
  ) |>
  distinct()

inpatient_phecodes <- tbl(db, "inpatient_dx") |>
  semi_join(
    tbl(
      db, "cohort"
    ),
    join_by(
      "enrolid",
      "date" >= "start_date",
      "date" < "index_date"
    ) 
  ) |>
  inner_join(
    tbl(db, "phecode_map"),
    join_by("icd_version", "dx")
  ) |>
  select(
    enrolid, date, phecode
  ) |>
  distinct()

facilities_phecodes <- tbl(db, "facilities_dx") |>
  semi_join(
    tbl(
      db, "cohort"
    ),
    join_by(
      "enrolid",
      "date" >= "start_date",
      "date" < "index_date"
    ) 
  ) |>
  mutate(
    icd_verison = ifelse(icd_version == 9, 9, 10)
  ) |>
  inner_join(
    tbl(db, "phecode_map"),
    join_by("icd_version", "dx")
  ) |>
  select(
    enrolid, date, phecode
  ) |>
  distinct()

all_phecodes <- outpatient_phecodes |>
  union_all(inpatient_phecodes) |>
  union_all(facilities_phecodes) |>
  distinct() |>
  inner_join(
    tbl(db, "cohort") |>
      select(enrolid, case, strata, index_date),
    "enrolid"
  ) |>
  mutate(
    relative_date = date - index_date,
    relative_time_period = floor(relative_date / bin_width) 
  )

# get counts by time period for cases and controls
counts <- all_phecodes |>
  group_by(phecode, relative_time_period, case) |>
  summarize(
    n = as.numeric(n()),
    .groups = "drop"
  )

# threshold for inclusion:
# - At least 10 cases in both cases and controls
# - In every time period from -10 years to index
# - And occur in at least 1,000 unique people (pooling cases and controls)
populated <- counts |>
  filter(
    relative_time_period >= -2 * 10
  ) |>
  filter(
    n >= 10
  ) |>
  group_by(phecode, case) |>
  summarize(
    n_populated = as.numeric(n()),
  ) |>
  filter(n_populated == 20) |>
  group_by(phecode) |>
  filter(n() == 2) |>
  ungroup() |>
  select(phecode) |>
  distinct() |>
  collect()

with_1000_people <- all_phecodes |>
  group_by(phecode) |>
  summarize(n = count(distinct(enrolid))) |>
  filter(n >= 1000) |>
  select(phecode) |>
  collect() 

selected_phecodes <- populated |>
  inner_join(with_1000_people, "phecode")

seeds <- readxl::read_xlsx(seed_path) |>
  select(
    phecode, type = `Direct/Indirect/Not Associated`
  ) |>
  mutate(
    phecode_numeric = as.numeric(phecode)
  )

# need the delta update from Lee and Johnson for the 102 selected here but
# not in their first lists
selected_phecodes |>
  mutate(phecode = as.numeric(phecode)) |>
  anti_join(seeds, by = "phecode")

seeds |>
  anti_join(
    selected_phecodes |>
      mutate(phecode = as.numeric(phecode)),
    "phecode"
  )

# export seeds with the corrected "style"
phecodes_for_analysis <- seeds |>
  rename(phecode_num = phecode) |>
  inner_join(
    selected_phecodes |> 
      mutate(phecode_num = as.numeric(phecode)), 
    by = "phecode_num"
  ) |>
  select(phecode, type)

write_delim(
  phecodes_for_analysis |> select(phecode),
  "~/projects/pd-db/R/analysis/phecodes_for_analysis.txt",
  col_names = FALSE
)

write_delim(
  phecodes_for_analysis |> filter(type == "Direct") |> select(phecode),
  "~/projects/pd-db/R/analysis/seeds_only.txt",
  col_names = FALSE
)

write_csv(
  phecodes_for_analysis,
  "~/projects/pd-db/R/analysis/r01_seeds.csv"
)

# pre-compute phecode counts by strata, case, time, and code
aggregated_phecodes <- all_phecodes |>
  filter(phecode %in% local(phecodes_for_analysis$phecode)) |>
  group_by(strata, case, relative_time_period, phecode) |>
  summarize(
    n_events = as.numeric(n()),
    .groups = "drop"
  )

compute(
  aggregated_phecodes |> arrange(phecode),
  name = "aggregated_phecodes",
  temporary = FALSE,
  overwrite = TRUE
)

# calculate population at risk
pop_at_risk <- vector("list", 30)
for (i in 1:30) {
  bin_start <- -((i - 1) * 180 + 1)
  bin_end <- -(i * 180)
  pop_at_risk[[i]] <- tbl(db, "cohort") |>
    mutate(
      lookback = start_date - index_date
    ) |>
    select(
      strata, case, lookback
    ) |>
    filter(
      lookback <= bin_start
    ) |>
    mutate(
      days_in_bin = -1 * case_when(
        lookback <= bin_end ~ bin_end - bin_start - 1,
        lookback >= bin_end ~ lookback - bin_start - 1
      )
    ) |>
    group_by(strata, case) |>
    summarize(
      days_at_risk = sum(days_in_bin)
    ) |>
    collect() |>
    mutate(
      time_period = -i
    )
  print(i)
}

DBI::dbWriteTable(
  db,
  "pop_at_risk",
  pop_at_risk |> bind_rows() |> arrange(strata, case),
  temporary = FALSE,
  overwrite = TRUE
)

DBI::dbDisconnect(db)
