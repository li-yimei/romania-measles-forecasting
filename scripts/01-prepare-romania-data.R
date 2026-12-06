# Load packages ----
library(readxl)
library(dplyr)
library(readr)
library(lubridate)


# Import WHO measles data ----
raw_measles_cases <- read_excel(
  "data_raw/404-table-web-epi-curve-data.xlsx",
  sheet = "WEB"
)

names(raw_measles_cases) <- names(raw_measles_cases) |>
  gsub("\n", " ", x = _) |>
  trimws() |>
  gsub("[^A-Za-z0-9]+", "_", x = _) |>
  gsub("_$", "", x = _)

romania_raw <- raw_measles_cases |>
  filter(ISO3 == "ROU")


# Save country-level extracts ----
write_csv(
  raw_measles_cases,
  "data_clean/who-measles-cases-all-countries.csv"
)

write_csv(
  romania_raw,
  "data_clean/who-measles-cases-romania.csv"
)


# Create regular monthly series ----
romania_monthly <- romania_raw |>
  mutate(
    Year = as.integer(Year),
    Month = as.integer(Month),
    date = as.Date(paste(Year, Month, "01", sep = "-")),
    measles_cases_raw = as.numeric(Measles_total)
  ) |>
  select(
    date,
    Year,
    Month,
    Country,
    ISO3,
    measles_cases_raw
  ) |>
  arrange(date)

all_months <- data.frame(
  date = seq(
    from = min(romania_monthly$date),
    to = max(romania_monthly$date),
    by = "month"
  )
)

# Join WHO rows to the complete monthly calendar; months without WHO rows are coded as 0 cases
romania_measles_monthly <- all_months |>
  left_join(romania_monthly, by = "date") |>
  mutate(
    year = year(date),
    month = month(date),
    month_name = month.abb[month],
    t = row_number(),
    country = "Romania",
    iso3 = "ROU",
    who_row_present = ifelse(is.na(measles_cases_raw), 0, 1),
    measles_cases = ifelse(is.na(measles_cases_raw), 0, measles_cases_raw),
    source_note = ifelse(
      who_row_present == 1,
      "WHO monthly row",
      "No WHO row; filled as 0 for regular monthly ts"
    )
  ) |>
  select(
    date,
    year,
    month,
    month_name,
    t,
    country,
    iso3,
    measles_cases,
    measles_cases_raw,
    who_row_present,
    source_note
  )

write_csv(
  romania_measles_monthly,
  "data_clean/romania-measles-monthly.csv"
)
