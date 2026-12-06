# Load packages ----
library(readr)
library(dplyr)
library(ggplot2)
library(lubridate)
library(scales)
library(readxl)
library(tidyr)
library(broom)


# Load data ----
romania <- read_csv(
  "data_clean/romania-measles-monthly.csv",
  show_col_types = FALSE
)

romania_main <- romania |>
  filter(year >= 2012, year <= 2024)


# Define APA plot theme ----
theme_apa_measles <- function(base_size = 12) {
  theme_minimal(base_size = base_size, base_family = "serif") +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey85", linewidth = 0.3),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.4),
      legend.title = element_blank(),
      legend.position = "bottom"
    )
}

# Plot case series ----
figure_1 <- ggplot(romania_main, aes(x = date, y = measles_cases)) +
  geom_line(color = "black", linewidth = 0.6) +
  scale_y_continuous(
    labels = comma,
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_x_date(
    date_breaks = "2 years",
    date_labels = "%Y"
  ) +
  labs(
    x = "Year",
    y = "Monthly measles cases"
  ) +
  theme_apa_measles()

ggsave(
  "plots/figure-01-monthly-measles-cases-romania.png",
  plot = figure_1,
  width = 7,
  height = 4.5,
  dpi = 300
)


# Calculate descriptive statistics ----
basic_stats <- romania_main |>
  summarise(
    observations = n(),
    start_date = min(date),
    end_date = max(date),
    mean_cases = mean(measles_cases),
    median_cases = median(measles_cases),
    sd_cases = sd(measles_cases),
    min_cases = min(measles_cases),
    max_cases = max(measles_cases),
    zero_months = sum(measles_cases == 0),
    zero_month_share = mean(measles_cases == 0)
)

write_csv(basic_stats, "outputs/basic-statistics.csv")


# Diagnose seasonality ----
measles_ts <- ts(
  romania_main$measles_cases,
  start = c(2012, 1),
  frequency = 12
)

acf_values <- acf(
  measles_ts,
  lag.max = 36,
  plot = FALSE
)

png(
  "plots/figure-02-acf-romania-measles.png",
  width = 2100,
  height = 1350,
  res = 300
)

plot(
  acf_values,
  main = "",
  xlab = "Lag",
  ylab = "Autocorrelation"
)

dev.off()


acf_table <- data.frame(
  lag = 0:36,
  acf = as.numeric(acf_values$acf)
)

write_csv(acf_table, "outputs/acf-values.csv")

monthly_pattern <- romania_main |>
  group_by(month, month_name) |>
  summarise(
    mean_cases = mean(measles_cases),
    median_cases = median(measles_cases),
    max_cases = max(measles_cases),
    .groups = "drop"
)

write_csv(monthly_pattern, "outputs/monthly-pattern.csv")

figure_3 <- ggplot(monthly_pattern, aes(x = month, y = mean_cases)) +
  geom_line(color = "black", linewidth = 0.6) +
  geom_point(color = "black", size = 2) +
  scale_x_continuous(
    breaks = 1:12,
    labels = month.abb
  ) +
  scale_y_continuous(labels = comma) +
  labs(
    x = "Month",
    y = "Mean monthly measles cases"
  ) +
  theme_apa_measles()

ggsave(
  "plots/figure-03-mean-cases-by-month.png",
  plot = figure_3,
  width = 7,
  height = 4.5,
  dpi = 300
)


# Decompose series ----
decomp_additive <- decompose(
  measles_ts,
  type = "additive"
)

png(
  "plots/figure-04-additive-decomposition-raw-cases.png",
  width = 2100,
  height = 1500,
  res = 300
)

plot(decomp_additive)

dev.off()



log_measles_ts <- log1p(measles_ts)

decomp_log <- decompose(
  log_measles_ts,
  type = "additive"
)

png(
  "plots/figure-05-log1p-multiplicative-like-decomposition.png",
  width = 2100,
  height = 1500,
  res = 300
)

plot(decomp_log)

dev.off()



# Compare decomposition alternatives ----
additive_fitted_cases <- as.numeric(decomp_additive$trend + decomp_additive$seasonal)
log_fitted_cases <- expm1(as.numeric(decomp_log$trend + decomp_log$seasonal))
actual_cases <- as.numeric(measles_ts)

decomp_comparison <- tibble(
  model = c(
    "Additive decomposition on raw cases",
    "Multiplicative-like decomposition on log(cases + 1)"
  ),
  residual_rmse_cases = c(
    sqrt(mean((actual_cases - additive_fitted_cases)^2, na.rm = TRUE)),
    sqrt(mean((actual_cases - log_fitted_cases)^2, na.rm = TRUE))
  )
)

write_csv(
  decomp_comparison,
  "outputs/decomposition-comparison.csv"
)


# Prepare vaccination coverage data ----
coverage_raw <- read_excel(
  "data_raw/coverage-data.xlsx",
  sheet = "Data"
)

romania_coverage <- coverage_raw |>
  filter(
    CODE == "ROU",
    ANTIGEN %in% c("MCV1", "MCV2"),
    COVERAGE_CATEGORY == "WUENIC",
    YEAR >= 2012,
    YEAR <= 2024
  ) |>
  transmute(
    year = as.integer(YEAR),
    antigen = ANTIGEN,
    coverage = as.numeric(COVERAGE)
  )

romania_coverage_wide <- romania_coverage |>
  tidyr::pivot_wider(
    names_from = antigen,
    values_from = coverage
  ) |>
  rename(
    MCV1_wuenic = MCV1,
    MCV2_wuenic = MCV2
  ) |>
  mutate(
    MCV1_gap = 95 - MCV1_wuenic,
    MCV2_gap = 95 - MCV2_wuenic
  )

model_romania <- romania_main |>
  left_join(romania_coverage_wide, by = "year") 

write_csv(model_romania, "data_clean/romania-model-monthly-2012-2024.csv")


# Model vaccination coverage relationship ----
external_model <- lm(
  log1p(measles_cases) ~ MCV2_gap,
  data = model_romania
)

external_model_trend_month <- lm(
  log1p(measles_cases) ~ MCV2_gap + t + factor(month),
  data = model_romania
)

# Plot external-variable relationship ----
figure_6_data <- model_romania |>
  group_by(year, MCV2_gap) |>
  summarise(
    mean_log_cases = mean(log1p(measles_cases)),
    annual_cases = sum(measles_cases),
    .groups = "drop"
  )

figure_6 <- ggplot(
  figure_6_data,
  aes(x = MCV2_gap, y = mean_log_cases)
) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "#4472C4",
    fill = "grey82",
    linewidth = 0.9
  ) +
  geom_point(
    color = "#ED7D31",
    size = 3
  ) +
  geom_text(
    aes(label = year),
    vjust = -0.85,
    size = 3,
    family = "serif"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 6)
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 6)
  ) +
  labs(
    x = "MCV2 coverage gap from 95%",
    y = "Mean logged monthly measles cases"
  ) +
  theme_minimal(base_size = 12, base_family = "serif") +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.4),
    legend.position = "none"
  )

ggsave(
  "plots/figure-06-mcv2-gap-logged-measles-association.png",
  plot = figure_6,
  width = 7,
  height = 4.5,
  dpi = 300
)


# Save model summaries ----
external_model_apa <- tidy(
  external_model_trend_month,
  conf.int = TRUE
) |>
  mutate(
    term = case_when(
      term == "(Intercept)" ~ "Intercept",
      term == "t" ~ "Time trend",
      term == "MCV2_gap" ~ "MCV2 coverage gap",
      grepl("factor\\(month\\)", term) ~ gsub("factor\\(month\\)", "Month ", term),
      TRUE ~ term
    ),
    b = round(estimate, 2),
    SE = round(std.error, 2),
    t = round(statistic, 2),
    p = ifelse(p.value < .001, "< .001", sprintf("%.3f", p.value)),
    CI_95 = paste0("[", round(conf.low, 2), ", ", round(conf.high, 2), "]")
  ) |>
  select(
    Predictor = term,
    b,
    SE,
    t,
    p,
    `95% CI` = CI_95
  )

write_csv(
  external_model_apa,
  "outputs/table-external-model-apa.csv"
)

external_model_fit_apa <- glance(external_model_trend_month) |>
  transmute(
    R2 = round(r.squared, 3),
    Adjusted_R2 = round(adj.r.squared, 3),
    F = round(statistic, 2),
    df1 = df,
    df2 = df.residual,
    p = ifelse(p.value < .001, "< .001", sprintf("%.3f", p.value)),
    AIC = round(AIC, 2),
    BIC = round(BIC, 2)
  )

write_csv(
  external_model_fit_apa,
  "outputs/table-external-model-fit-apa.csv"
)

capture.output(
  summary(external_model_trend_month),
  file = "outputs/external-variable-model-summary.txt"
)




