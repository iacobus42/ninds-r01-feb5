library(tidyverse)
library(bit64)
library(duckplyr)
library(Phecode)

# This script:
#   1. Updates the phecode mapping 
#   2. Exports the phecode mapping to the duckdb database
#   3. Identifies the top phecodes
#   4. Writes those phecodes to a file for ingestion by an array scheduling task

# Functions and Parameters 
db_path <- "/Shared/lss_jsimmeri/data/pd-db/data.duckdb"

connect_to_duckdb <- function(path, read_only = TRUE, cores = 28, mem_limit = "256GB") {
  duckdb_con <- DBI::dbConnect(
    duckdb::duckdb(),
    path,
    read_only = read_only,
    bigint = "integer64"
  )
  DBI::dbExecute(duckdb_con, glue::glue("SET memory_limit = '{mem_limit}';"))
  DBI::dbExecute(duckdb_con, glue::glue("SET threads = {cores};"))
  return(duckdb_con)
}

# Updating the phecode mapping
# This was actually somewhat challenging because of the new codes introduced by
# CMS in the FYs since the Phecode package's ICD-10 codes mapping. I used
# Claude to update these mappings. The CMS conversion files from the CMS 
# website are a little messy (not atomic cells, not tidy) but I used Claude 
# to clean that up and doing the mapping. It was done via a Python script which
# is now in the repo, along with documentation about where mappings where done
# and using what process. Most often the ICD-10-CM updates by CMS were adding
# sub-codes and that explains the overwhelming majority of matches.

icd_10_phecode <- read_csv("~/grants/2027/ninds-r01-feb5/preliminary_data/phecode_crosswalk/phecode_map_icd10cm.csv") |>
  select(phecode, icd_version, dx)

# the icd-9 phecodes are not updated since the Phecode package:

icd_9_phecode <- Phecode_map |>
  filter(vocabulary_id == "ICD9CM") |>
  select(phecode, dx = code) |>
  mutate(
    dx = stringr::str_replace(dx, "\\.", "")
  )

phecode_map <- bind_rows(
  icd_9_phecode |>
    mutate(icd_version = 9),
  icd_10_phecode |>
    mutate(icd_version = 10)
) |>
  mutate(
    top_level = !stringr::str_detect(phecode, "\\.")
  )

# Export the Phecode mapping to the database
db <- connect_to_duckdb(db_path, FALSE)

DBI::dbWriteTable(
  db,
  "phecode_map",
  phecode_map,
  temporary = FALSE,
  overwrite = TRUE
)

DBI::dbDisconnect(db)
