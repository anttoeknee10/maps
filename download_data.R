#!/usr/bin/env Rscript

# download_data.R
# This script downloads spatial and demographic data for the entire US at the Census Tract level,
# processes it state-by-state to identify dominant ancestry groups (optimizing size and memory),
# and combines the results into a single national dataset.
# Note: Aggregate catch-all categories (Other groups, Unclassified) are excluded before plurality calculation.
# It outputs both tract-level processed data (for static mapping) and county-level processed data (for interactive mapping).

# 1. Load Required Libraries
message("Loading libraries...")
library(tidycensus)
library(tidyverse)
library(sf)
library(tigris)
library(jsonlite)

# Set options to cache spatial downloads
options(tigris_use_cache = TRUE)
options(tigris_class = "sf")

# Check if Census API key is configured
if (identical(Sys.getenv("CENSUS_API_KEY"), "")) {
  stop("CENSUS_API_KEY is not set. Please set it using Sys.setenv(CENSUS_API_KEY = 'your_key') or in your ~/.Renviron file.")
}

# Create output directories
data_dir <- "data"
state_dir <- file.path(data_dir, "states")
if (!dir.exists(data_dir)) dir.create(data_dir)
if (!dir.exists(state_dir)) dir.create(state_dir)

# 2. Extract Ancestry Variable Labels from Local JSON
message("Extracting ancestry variables from local variables.json...")
if (!file.exists("variables.json")) {
  stop("variables.json not found in the current directory. Please make sure it was downloaded.")
}

vars_data <- read_json("variables.json")[[1]]
b04006_keys <- grep("^B04006_", names(vars_data), value = TRUE) |> grep("E$", x=_, value=TRUE)

# Clean labels and strip trailing 'E' to match tidycensus output format
vars_clean <- lapply(b04006_keys, function(k) {
  el <- vars_data[[k]]
  label_clean <- el$label |> 
    str_remove("^Estimate!!Total:!!") |> 
    str_replace_all("!!", " - ")
  
  if (label_clean == "" || label_clean == "Estimate") {
    label_clean <- "Total"
  }
  
  var_id <- str_remove(k, "E$")
  
  data.frame(
    variable = var_id,
    ancestry_label = label_clean,
    stringsAsFactors = FALSE
  )
}) |> bind_rows()

saveRDS(vars_clean, file.path(data_dir, "ancestry_vars.rds"))
message("Saved ancestry variables list to: ", file.path(data_dir, "ancestry_vars.rds"))

# 3. Define the List of States and Territories (50 States + DC + PR)
state_list <- c(state.abb, "DC", "PR")
total_states <- length(state_list)

message("Beginning state-by-state download and processing for ", total_states, " regions...")

# Helper function to download and process a single state
download_and_process_state <- function(state_code, idx) {
  output_tracts_path <- file.path(state_dir, paste0("processed_tracts_", state_code, ".rds"))
  output_counties_path <- file.path(state_dir, paste0("processed_counties_", state_code, ".rds"))
  
  # Check if already processed to allow resuming
  if (file.exists(output_tracts_path) && file.exists(output_counties_path)) {
    message(sprintf("[%2d/%2d] %s: Already processed. Skipping.", idx, total_states, state_code))
    return(TRUE)
  }
  
  message(sprintf("[%2d/%2d] %s: Fetching tract ancestry data...", idx, total_states, state_code))
  
  # Fetch ACS data with tract geometry
  # Wrap in tryCatch to handle potential Census API rate limits or network issues defensively
  state_raw <- tryCatch({
    get_acs(
      geography = "tract",
      state = state_code,
      table = "B04006",
      year = 2022,
      geometry = TRUE,
      cb = TRUE
    )
  }, error = function(e) {
    message("  ERROR downloading ", state_code, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(state_raw)) return(FALSE)
  
  # ----------------------------------------------------
  # TRACT-LEVEL PROCESSING
  # ----------------------------------------------------
  message("  Processing tract-level plurality ancestry...")
  
  # Extract total ancestry population
  totals_tract <- state_raw |> 
    st_drop_geometry() |> 
    filter(variable == "B04006_001") |> 
    select(GEOID, total_ancestry_pop = estimate)
  
  # Detailed records (explicitly excluding B04006_108 and B04006_109)
  detailed_tract <- state_raw |> 
    filter(!variable %in% c("B04006_001", "B04006_108", "B04006_109")) |> 
    left_join(vars_clean, by = "variable") |> 
    left_join(totals_tract, by = "GEOID")
  
  # Calculate top 3 list for the popups
  popups_tract <- detailed_tract |> 
    st_drop_geometry() |> 
    filter(!is.na(estimate) & estimate > 0 & total_ancestry_pop > 0) |> 
    mutate(pct = (estimate / total_ancestry_pop) * 100) |> 
    group_by(GEOID) |> 
    arrange(desc(estimate), .by_group = TRUE) |> 
    slice_head(n = 3) |> 
    summarize(
      top_3_html = paste0(
        "<ol style='margin: 0; padding-left: 15px;'>",
        paste0("<li><strong>", ancestry_label, "</strong>: ", round(pct, 1), "% (", scales::comma(estimate), ")</li>", collapse = ""),
        "</ol>"
      ),
      .groups = "drop"
    )
  
  # Identify dominant ancestry (1 row per tract, reducing memory by 109x)
  processed_tract <- detailed_tract |> 
    filter(!is.na(estimate) & total_ancestry_pop > 0) |> 
    group_by(GEOID) |> 
    slice_max(estimate, n = 1, with_ties = FALSE) |> 
    ungroup() |> 
    mutate(
      plurality_pct = (estimate / total_ancestry_pop) * 100,
      ancestry_label = if_else(estimate == 0, "None Reported", ancestry_label)
    ) |> 
    left_join(popups_tract, by = "GEOID") |> 
    mutate(
      top_3_html = replace_na(top_3_html, "No ancestry reported.")
    )
  
  saveRDS(processed_tract, output_tracts_path)
  
  # ----------------------------------------------------
  # COUNTY-LEVEL PROCESSING (For fast Leaflet mapping)
  # ----------------------------------------------------
  message("  Processing county-level plurality ancestry...")
  
  # Group detailed data by County FIPS (first 5 characters of Tract GEOID)
  county_totals <- state_raw |> 
    st_drop_geometry() |> 
    mutate(COUNTY_FIPS = substr(GEOID, 1, 5)) |> 
    filter(variable == "B04006_001") |> 
    group_by(COUNTY_FIPS) |> 
    summarize(total_ancestry_pop = sum(estimate, na.rm = TRUE), .groups = "drop")
  
  county_detailed <- state_raw |> 
    st_drop_geometry() |> 
    mutate(COUNTY_FIPS = substr(GEOID, 1, 5)) |> 
    filter(!variable %in% c("B04006_001", "B04006_108", "B04006_109")) |> 
    group_by(COUNTY_FIPS, variable) |> 
    summarize(estimate = sum(estimate, na.rm = TRUE), .groups = "drop") |> 
    left_join(vars_clean, by = "variable") |> 
    left_join(county_totals, by = "COUNTY_FIPS")
  
  # Calculate top 3 list for the county popups
  county_popups <- county_detailed |> 
    filter(!is.na(estimate) & estimate > 0 & total_ancestry_pop > 0) |> 
    mutate(pct = (estimate / total_ancestry_pop) * 100) |> 
    group_by(COUNTY_FIPS) |> 
    arrange(desc(estimate), .by_group = TRUE) |> 
    slice_head(n = 3) |> 
    summarize(
      top_3_html = paste0(
        "<ol style='margin: 0; padding-left: 15px;'>",
        paste0("<li><strong>", ancestry_label, "</strong>: ", round(pct, 1), "% (", scales::comma(estimate), ")</li>", collapse = ""),
        "</ol>"
      ),
      .groups = "drop"
    )
  
  # Identify dominant county ancestry
  processed_county <- county_detailed |> 
    filter(!is.na(estimate) & total_ancestry_pop > 0) |> 
    group_by(COUNTY_FIPS) |> 
    slice_max(estimate, n = 1, with_ties = FALSE) |> 
    ungroup() |> 
    mutate(
      plurality_pct = (estimate / total_ancestry_pop) * 100,
      ancestry_label = if_else(estimate == 0, "None Reported", ancestry_label)
    ) |> 
    left_join(county_popups, by = "COUNTY_FIPS") |> 
    mutate(
      top_3_html = replace_na(top_3_html, "No ancestry reported.")
    )
  
  saveRDS(processed_county, output_counties_path)
  
  message("  Saved processed data to: ", output_tracts_path, " and ", output_counties_path)
  return(TRUE)
}

# Run loop over all states
failed_states <- c()
for (i in seq_along(state_list)) {
  state_code <- state_list[i]
  success <- download_and_process_state(state_code, i)
  if (!success) {
    failed_states <- c(failed_states, state_code)
  }
}

# If any downloads failed, try one retry
if (length(failed_states) > 0) {
  message("\nRetrying failed downloads for: ", paste(failed_states, collapse = ", "))
  for (state_code in failed_states) {
    idx <- which(state_list == state_code)
    download_and_process_state(state_code, idx)
  }
}

# 4. Combine All Processed State Files (Tracts)
message("\nCombining processed state datasets (Tracts)...")
state_tract_files <- list.files(state_dir, pattern = "processed_tracts_.*\\.rds$", full.names = TRUE)

if (length(state_tract_files) == 0) {
  stop("No processed state tract files found. Cannot combine.")
}

combined_tracts <- lapply(state_tract_files, readRDS) |> 
  bind_rows() |> 
  as_tibble() |> 
  st_as_sf()

# Save final national dataset (Tracts)
national_tracts_file <- file.path(data_dir, "us_tracts_processed.rds")
saveRDS(combined_tracts, national_tracts_file)
message("Saved combined national tract ancestry dataset to: ", national_tracts_file)

# 5. Pull National County Outlines
message("\nDownloading national county outlines (CB outline)...")
us_counties <- counties(
  cb = TRUE, 
  resolution = "20m" # Use 1:20 million resolution for fast loading/rendering at national scale
)

# Filter for the 50 states + DC + PR
us_counties_filtered <- us_counties |> 
  filter(STATEFP %in% fips_codes$state_code)

counties_file <- file.path(data_dir, "us_counties.rds")
saveRDS(us_counties_filtered, counties_file)
message("Saved national county outlines to: ", counties_file)

# 6. Combine All Processed State Files (Counties) and Join with outlines
message("\nCombining processed state datasets (Counties)...")
state_county_files <- list.files(state_dir, pattern = "processed_counties_.*\\.rds$", full.names = TRUE)

if (length(state_county_files) == 0) {
  stop("No processed state county files found. Cannot combine.")
}

combined_counties_data <- lapply(state_county_files, readRDS) |> 
  bind_rows() |> 
  as_tibble()

# Join with county geometries (using GEOID in us_counties matching COUNTY_FIPS)
national_counties_processed <- us_counties_filtered |> 
  inner_join(combined_counties_data, by = c("GEOID" = "COUNTY_FIPS"))

counties_processed_file <- file.path(data_dir, "us_counties_processed.rds")
saveRDS(national_counties_processed, counties_processed_file)
message("Saved combined and joined national county ancestry dataset to: ", counties_processed_file)

message("\nAll US data downloaded, processed, and merged successfully!")
