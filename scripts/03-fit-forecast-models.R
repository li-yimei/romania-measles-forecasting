# Load packages ----
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(forecast)
library(scales)
library(broom)
library(papaja)
library(grid)


# Load modeling data ----
romania_model <- read_csv(
  "data_clean/romania-model-monthly-2012-2024.csv",
  show_col_types = FALSE
)

romania_model <- romania_model |>
  mutate(
    date = as.Date(date),
    month_factor = factor(month, levels = 1:12, labels = month.abb)
  )

measles_ts <- ts(
  romania_model$measles_cases,
  start = c(2012, 1),
  frequency = 12
)


# Create train/test split ----
train_data <- romania_model |>
  filter(year <= 2022)

test_data <- romania_model |>
  filter(year >= 2023, year <= 2024)

train_ts <- ts(
  as.numeric(train_data$measles_cases),
  start = c(2012, 1),
  frequency = 12
)

test_ts <- ts(
  as.numeric(test_data$measles_cases),
  start = c(2023, 1),
  frequency = 12
)

h_test <- length(test_ts)


# Define error metric ----
rmse <- function(actual, predicted) {
  sqrt(mean((as.numeric(actual)-as.numeric(predicted))^2, na.rm = TRUE))
}


# Fit benchmark forecasting methods ----
forecast_snaive <- forecast::snaive(
  train_ts,
  h = h_test
)

pred_snaive <- as.numeric(forecast_snaive$mean)

rmse_snaive <- rmse(
  actual = test_ts,
  predicted = pred_snaive
)

forecast_rwd <- rwf(
  train_ts,
  h = h_test,
  drift = TRUE
)

pred_rwd <- pmax(
  as.numeric(forecast_rwd$mean),
  0
)

rmse_rwd <- rmse(
  actual = test_ts,
  predicted = pred_rwd
)

forecast_decomp <- stlf(
  log1p(train_ts),
  h = h_test,
  method = "ets",
  s.window = "periodic"
)

pred_decomp <- expm1(as.numeric(forecast_decomp$mean))

pred_decomp <- pmax(
  pred_decomp,
  0
)

rmse_decomp <- rmse(
  actual = test_ts,
  predicted = pred_decomp
)

fit_ets <- ets(
  log1p(train_ts)
)

forecast_ets <- forecast(
  fit_ets,
  h = h_test
)

pred_ets <- expm1(
  as.numeric(forecast_ets$mean)
)

pred_ets <- pmax(
  pred_ets,
  0
)

rmse_ets <- rmse(
  actual = test_ts,
  predicted = pred_ets
)

capture.output(
  summary(fit_ets),
  file = "outputs/ets-model-summary.txt"
)

fit_sarima <- auto.arima(
  log1p(train_ts),
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

forecast_sarima <- forecast(
  fit_sarima,
  h = h_test
)

pred_sarima <- expm1(
  as.numeric(forecast_sarima$mean)
)

pred_sarima <- pmax(
  pred_sarima,
  0
)

rmse_sarima <- rmse(
  actual = test_ts,
  predicted = pred_sarima
)

sarima_residual_test <- Box.test(
  residuals(fit_sarima),
  lag = 24,
  type = "Ljung-Box",
  fitdf = length(fit_sarima$coef)
)

capture.output(
  list(
    sarima_model = fit_sarima,
    sarima_summary = summary(fit_sarima),
    residual_white_noise_test = sarima_residual_test
  ),
  file = "outputs/sarima-model-and-residual-test.txt"
)


# Save required-method RMSE table ----
rmse_table_required <- data.frame(
  method = c(
    "Seasonal naive",
    "Random walk with drift",
    "Decomposition forecast",
    "Exponential smoothing",
    "SARIMA"
  ),
  rmse = c(
    rmse_snaive,
    rmse_rwd,
    rmse_decomp,
    rmse_ets,
    rmse_sarima
  )
) |>
  arrange(rmse)

write_csv(
  rmse_table_required,
  "outputs/rmse-required-methods.csv"
)


# Fit vaccination-adjusted hybrid method ----
hybrid_lm <- lm(
  log1p(measles_cases) ~ t + factor(month) + MCV2_gap,
  data = train_data
)

hybrid_residuals <- residuals(hybrid_lm)

hybrid_residual_ts <- ts(
  hybrid_residuals,
  start = c(2012, 1),
  frequency = 12
)

hybrid_residual_arima <- auto.arima(
  hybrid_residual_ts,
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

hybrid_lm_forecast <- predict(
  hybrid_lm,
  newdata = test_data
)

hybrid_residual_forecast <- forecast(
  hybrid_residual_arima,
  h = h_test
)

pred_hybrid_log <- hybrid_lm_forecast +
  as.numeric(hybrid_residual_forecast$mean)

pred_hybrid <- expm1(pred_hybrid_log)

pred_hybrid <- pmax(
  pred_hybrid,
  0
)

rmse_hybrid <- rmse(
  actual = test_ts,
  predicted = pred_hybrid
)

capture.output(
  list(
    hybrid_regression = summary(hybrid_lm),
    residual_arima = hybrid_residual_arima,
    residual_arima_summary = summary(hybrid_residual_arima)
  ),
  file = "outputs/hybrid-vaccination-model-summary.txt"
)


# Save all-method RMSE tables ----
rmse_table_all <- data.frame(
  method = c(
    "Seasonal naive",
    "Random walk with drift",
    "Decomposition forecast",
    "Exponential smoothing",
    "SARIMA",
    "Own method: vaccination-adjusted hybrid"
  ),
  rmse = c(
    rmse_snaive,
    rmse_rwd,
    rmse_decomp,
    rmse_ets,
    rmse_sarima,
    rmse_hybrid
  )
) |>
  arrange(rmse)

write_csv(
  rmse_table_all,
  "outputs/rmse-all-methods.csv"
)

rmse_table_apa <- rmse_table_all |>
  mutate(
    RMSE = round(rmse, 2)
  ) |>
  select(
    Method = method,
    RMSE
  )

write_csv(
  rmse_table_apa,
  "outputs/table-rmse-comparison-apa.csv"
)


# Save test-period forecasts ----
pred_snaive <- pmax(pred_snaive, 0)
pred_rwd <- pmax(pred_rwd, 0)
pred_decomp <- pmax(pred_decomp, 0)
pred_ets <- pmax(pred_ets, 0)
pred_sarima <- pmax(pred_sarima, 0)
pred_hybrid <- pmax(pred_hybrid, 0)

forecast_test_table <- test_data |>
  select(date, actual = measles_cases) |>
  mutate(
    seasonal_naive = pred_snaive,
    random_walk_drift = pred_rwd,
    decomposition = pred_decomp,
    exponential_smoothing = pred_ets,
    sarima = pred_sarima,
    hybrid_vaccination = pred_hybrid
  )

write_csv(
  forecast_test_table,
  "outputs/forecasts-test-period-all-methods.csv"
)


# Plot train/test split and test-period forecasts ----
recent_train_data <- train_data |>
  filter(date >= as.Date("2018-01-01"))

figure_train_test_split <- ggplot() +
  geom_line(
    data = recent_train_data,
    aes(x = date, y = measles_cases, color = "Train"),
    linewidth = 0.8
  ) +
  geom_line(
    data = test_data,
    aes(x = date, y = measles_cases, color = "Test"),
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = as.Date("2023-01-01"),
    linetype = "dashed",
    color = "black",
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = c(
      "Train" = "#2F55FF",
      "Test" = "#FF7F0E"
    )
  ) +
  scale_y_continuous(
    labels = scales::comma,
    expand = expansion(mult = c(0, 0.03))
  ) +
  coord_cartesian(ylim = c(0, 5000)) +
  scale_x_date(
    date_breaks = "1 year",
    date_labels = "%Y",
    limits = as.Date(c("2018-01-01", "2025-01-01")),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    title = "Time Series Data Split",
    x = "Year",
    y = "Monthly measles cases",
    color = NULL
  ) +
  theme_gray(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.background = element_rect(fill = "transparent", color = NA)
  )

ggsave(
  "plots/figure-06-train-test-split.png",
  plot = figure_train_test_split,
  width = 8.5,
  height = 4.8,
  dpi = 300
)

to_case_scale <- function(x) {
  pmax(as.numeric(x), 0)
}

from_log_to_case_scale <- function(x) {
  pmax(expm1(as.numeric(x)), 0)
}

forecast_fan_data <- function(forecast_object, dates, transform_function) {
  data.frame(
    date = dates,
    mean = transform_function(forecast_object$mean),
    lower_80 = transform_function(forecast_object$lower[, "80%"]),
    upper_80 = transform_function(forecast_object$upper[, "80%"]),
    lower_95 = transform_function(forecast_object$lower[, "95%"]),
    upper_95 = transform_function(forecast_object$upper[, "95%"])
  )
}

plot_forecast_fan <- function(
  forecast_data,
  plot_title,
  file_name
) {
  forecast_plot <- ggplot() +
    geom_line(
      data = recent_train_data,
      aes(x = date, y = measles_cases),
      color = "grey25",
      linewidth = 0.45
    ) +
    geom_ribbon(
      data = forecast_data,
      aes(x = date, ymin = lower_95, ymax = upper_95),
      fill = "#B9C2FF",
      alpha = 0.65
    ) +
    geom_ribbon(
      data = forecast_data,
      aes(x = date, ymin = lower_80, ymax = upper_80),
      fill = "#5F6DF2",
      alpha = 0.65
    ) +
    geom_line(
      data = forecast_data,
      aes(x = date, y = mean),
      color = "#243CFF",
      linewidth = 0.75
    ) +
    geom_line(
      data = test_data,
      aes(x = date, y = measles_cases),
      color = "#FF7F0E",
      linewidth = 0.75
    ) +
    geom_vline(
      xintercept = as.Date("2023-01-01"),
      linetype = "dashed",
      color = "black",
      linewidth = 0.45
    ) +
    scale_y_continuous(
      labels = scales::comma,
      expand = expansion(mult = c(0, 0.03))
    ) +
    coord_cartesian(ylim = c(0, 5000)) +
    scale_x_date(
      date_breaks = "1 year",
      date_labels = "%Y",
      limits = as.Date(c("2018-01-01", "2025-01-01")),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    labs(
      title = plot_title,
      x = "Year",
      y = "Monthly measles cases"
    ) +
    theme_gray(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
  
  ggsave(
    file_name,
    plot = forecast_plot,
    width = 7,
    height = 4.5,
    dpi = 300
  )
  
  forecast_plot
}

plot_forecast_fan(
  forecast_fan_data(
    forecast_snaive,
    test_data$date,
    to_case_scale
  ),
  "Forecasts from seasonal naive method",
  "plots/figure-06-forecast-seasonal-naive.png"
)

plot_forecast_fan(
  forecast_fan_data(
    forecast_rwd,
    test_data$date,
    to_case_scale
  ),
  "Forecasts from random walk with drift",
  "plots/figure-07-forecast-random-walk-drift.png"
)

plot_forecast_fan(
  forecast_fan_data(
    forecast_decomp,
    test_data$date,
    from_log_to_case_scale
  ),
  "Forecasts from decomposition method",
  "plots/figure-08-forecast-decomposition.png"
)

plot_forecast_fan(
  forecast_fan_data(
    forecast_ets,
    test_data$date,
    from_log_to_case_scale
  ),
  "Forecasts from exponential smoothing",
  "plots/figure-09-forecast-exponential-smoothing.png"
)

plot_forecast_fan(
  forecast_fan_data(
    forecast_sarima,
    test_data$date,
    from_log_to_case_scale
  ),
  "Forecasts from SARIMA-family model",
  "plots/figure-10-forecast-sarima.png"
)

hybrid_plot_data <- forecast_test_table |>
  select(date, actual, forecast = hybrid_vaccination)

figure_hybrid_forecast <- ggplot() +
  geom_line(
    data = recent_train_data,
    aes(x = date, y = measles_cases, color = "Train"),
    linewidth = 0.65
  ) +
  geom_line(
    data = hybrid_plot_data,
    aes(x = date, y = actual, color = "Test"),
    linewidth = 0.75
  ) +
  geom_line(
    data = hybrid_plot_data,
    aes(x = date, y = forecast, color = "Hybrid forecast"),
    linewidth = 0.85,
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = as.Date("2023-01-01"),
    linetype = "dashed",
    color = "black",
    linewidth = 0.45
  ) +
  scale_color_manual(
    values = c(
      "Train" = "grey25",
      "Test" = "#FF7F0E",
      "Hybrid forecast" = "#243CFF"
    )
  ) +
  scale_y_continuous(
    labels = scales::comma,
    expand = expansion(mult = c(0, 0.03))
  ) +
  coord_cartesian(ylim = c(0, 5000)) +
  scale_x_date(
    date_breaks = "1 year",
    date_labels = "%Y",
    limits = as.Date(c("2018-01-01", "2025-01-01")),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    title = "Vaccination-adjusted hybrid forecast",
    x = "Year",
    y = "Monthly measles cases",
    color = NULL
  ) +
  theme_gray(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.key = element_rect(fill = "transparent", color = NA)
  )

ggsave(
  "plots/figure-11-forecast-hybrid-vaccination.png",
  plot = figure_hybrid_forecast,
  width = 7,
  height = 4.5,
  dpi = 300
)

forecast_test_long <- forecast_test_table |>
  tidyr::pivot_longer(
    cols = -c(date, actual),
    names_to = "method",
    values_to = "forecast"
  ) |>
  mutate(
    method = factor(
      method,
      levels = c(
        "seasonal_naive",
        "random_walk_drift",
        "decomposition",
        "exponential_smoothing",
        "sarima",
        "hybrid_vaccination"
      ),
      labels = c(
        "Seasonal naive",
        "Random walk with drift",
        "Decomposition",
        "Exponential smoothing",
        "SARIMA",
        "Hybrid vaccination"
      )
    )
  )

figure_forecast_facets <- ggplot(forecast_test_long) +
  geom_line(
    aes(x = date, y = log1p(actual)),
    color = "black",
    linewidth = 0.7
  ) +
  geom_line(
    aes(x = date, y = log1p(forecast)),
    color = "grey35",
    linewidth = 0.7,
    linetype = "dashed"
  ) +
  facet_wrap(~ method, ncol = 2) +
  scale_x_date(
    breaks = as.Date(c("2023-01-01", "2024-01-01", "2025-01-01")),
    labels = c("2023", "2024", "2025"),
    limits = as.Date(c("2022-12-01", "2025-02-01")),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    breaks = seq(0, 8, by = 2),
    limits = c(0, 9)
  ) +
  labs(
    x = "Year",
    y = "Log monthly measles cases, log(cases + 1)"
  ) +
  papaja::theme_apa(
    base_size = 11,
    base_family = "serif"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 10),
    panel.spacing.x = unit(1.2, "lines"),
    panel.spacing.y = unit(1.4, "lines"),
    legend.position = "none"
)

ggsave(
  "plots/figure-12-log-scale-forecast-comparison-facets-apa.png",
  plot = figure_forecast_facets,
  width = 8.5,
  height = 6.5,
  dpi = 300
)


# Forecast 2025-2026 ----
final_h <- 24

final_forecast_snaive <- snaive(
  measles_ts,
  h = final_h
)

final_forecast_rwd <- rwf(
  measles_ts,
  h = final_h,
  drift = TRUE
)

final_forecast_decomp <- stlf(
  log1p(measles_ts),
  h = final_h,
  method = "ets",
  s.window = "periodic"
)

final_fit_ets <- ets(
  log1p(measles_ts)
)

final_forecast_ets <- forecast(
  final_fit_ets,
  h = final_h
)

final_fit_sarima <- auto.arima(
  log1p(measles_ts),
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

final_forecast_sarima <- forecast(
  final_fit_sarima,
  h = final_h
)

future_dates <- seq.Date(
  from = as.Date("2025-01-01"),
  by = "month",
  length.out = final_h
)

final_forecasts <- data.frame(
  date = future_dates,
  seasonal_naive = pmax(as.numeric(final_forecast_snaive$mean), 0),
  random_walk_drift = pmax(as.numeric(final_forecast_rwd$mean), 0),
  decomposition = pmax(expm1(as.numeric(final_forecast_decomp$mean)), 0),
  exponential_smoothing = pmax(expm1(as.numeric(final_forecast_ets$mean)), 0),
  sarima = pmax(expm1(as.numeric(final_forecast_sarima$mean)), 0)
)

latest_mcv2_gap <- tail(romania_model$MCV2_gap, 1)

future_hybrid_data <- data.frame(
  date = future_dates,
  year = as.integer(format(future_dates, "%Y")),
  month = as.integer(format(future_dates, "%m")),
  t = max(romania_model$t) + seq_len(final_h),
  MCV2_gap = latest_mcv2_gap
)

final_hybrid_lm <- lm(
  log1p(measles_cases) ~ t + factor(month) + MCV2_gap,
  data = romania_model
)

final_hybrid_residual_ts <- ts(
  residuals(final_hybrid_lm),
  start = c(2012, 1),
  frequency = 12
)

final_hybrid_residual_arima <- auto.arima(
  final_hybrid_residual_ts,
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

final_hybrid_lm_pred <- predict(
  final_hybrid_lm,
  newdata = future_hybrid_data
)

final_hybrid_resid_pred <- forecast(
  final_hybrid_residual_arima,
  h = final_h
)

final_forecasts$hybrid_vaccination <- pmax(
  expm1(final_hybrid_lm_pred + as.numeric(final_hybrid_resid_pred$mean)),
  0
)

write_csv(
  final_forecasts,
  "outputs/forecasts-2025-2026-all-methods.csv"
)

final_forecasts_long <- final_forecasts |>
  tidyr::pivot_longer(
    cols = -date,
    names_to = "method",
    values_to = "forecast"
  ) |>
  mutate(
    method = factor(
      method,
      levels = c(
        "seasonal_naive",
        "random_walk_drift",
        "decomposition",
        "exponential_smoothing",
        "sarima",
        "hybrid_vaccination"
      ),
      labels = c(
        "Seasonal naive",
        "Random walk with drift",
        "Decomposition",
        "Exponential smoothing",
        "SARIMA",
        "Hybrid vaccination"
      )
    )
  )
figure_final_forecasts <- ggplot(final_forecasts_long) +
  geom_line(
    data = romania_model,
    aes(x = date, y = measles_cases),
    color = "black",
    linewidth = 0.45
  ) +
  geom_line(
    aes(x = date, y = forecast),
    color = "grey35",
    linewidth = 0.7,
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = as.Date("2025-01-01"),
    linetype = "dotted",
    color = "black",
    linewidth = 0.4
  ) +
  facet_wrap(
    ~ method,
    ncol = 2
  ) +
  scale_y_continuous(
    labels = scales::comma,
    limits = c(0, 5000),
    breaks = seq(0, 5000, by = 1000),
    expand = expansion(mult = c(0, 0.03))
  ) +
  scale_x_date(
    breaks = as.Date(c(
      "2013-01-01",
      "2017-01-01",
      "2021-01-01",
      "2025-01-01",
      "2027-01-01"
    )),
    labels = c("2013", "2017", "2021", "2025", "2027"),
    limits = as.Date(c("2012-01-01", "2026-12-31")),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    x = "Year",
    y = "Monthly measles cases"
  ) +
  papaja::theme_apa(
    base_size = 10,
    base_family = "serif"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 10),
    panel.spacing.x = unit(1.1, "lines"),
    panel.spacing.y = unit(1.2, "lines"),
    legend.position = "none"
  )

ggsave(
  "plots/figure-13-forecasts-2025-2026-apa.png",
  plot = figure_final_forecasts,
  width = 8.5,
  height = 7,
  dpi = 300
)


# Select best method ----
best_method <- rmse_table_all |>
  slice_min(rmse, n=1)

write_csv(
  best_method,
  "outputs/best-forecasting-method.csv"
)

best_method_apa <- best_method |>
  mutate(
    RMSE = round(rmse, 2)
  ) |>
  select(
    Method = method,
    RMSE
  )

write_csv(
  best_method_apa,
  "outputs/table-best-forecasting-method-apa.csv"
)


# Cross-validate hybrid forecast horizon ----
forecast_hybrid_cv <- function(train_df, future_df) {
  train_df <- train_df |>
    mutate(
      month_factor = factor(month, levels = 1:12)
    )
  
  future_df <- future_df |>
    mutate(
      month_factor = factor(month, levels = 1:12)
    )
  
  hybrid_lm_cv <- lm(
    log1p(measles_cases) ~ t + month_factor + MCV2_gap,
    data = train_df
  )
  
  residual_ts_cv <- ts(
    residuals(hybrid_lm_cv),
    start = c(train_df$year[1], train_df$month[1]),
    frequency = 12
  )
  
  residual_arima_cv <- auto.arima(
    residual_ts_cv,
    seasonal = TRUE,
    stepwise = TRUE,
    approximation = TRUE
  )
  
  lm_pred_cv <- predict(
    hybrid_lm_cv,
    newdata = future_df
  )
  
  residual_pred_cv <- forecast(
    residual_arima_cv,
    h = nrow(future_df)
  )
  
  pred_cv <- expm1(
    lm_pred_cv + as.numeric(residual_pred_cv$mean)
  )
  
  pmax(pred_cv, 0)
}

initial_train_size <- 120
max_horizon <- 24

n <- nrow(romania_model)

cv_errors <- matrix(
  NA_real_,
  nrow = n - initial_train_size - max_horizon + 1,
  ncol = max_horizon
)

for (i in seq_len(nrow(cv_errors))) {
  train_end <- initial_train_size + i - 1
  
  train_cv <- romania_model[1:train_end, ]
  
  future_cv <- romania_model[
    (train_end + 1):(train_end + max_horizon),
  ]
  
  pred_cv <- forecast_hybrid_cv(
    train_df = train_cv,
    future_df = future_cv
  )
  
  actual_cv <- future_cv$measles_cases
  
  cv_errors[i, ] <- actual_cv - pred_cv
}

cv_rmse_by_horizon <- data.frame(
  horizon = 1:max_horizon,
  rmse = sqrt(colMeans(cv_errors^2, na.rm = TRUE))
)

write_csv(
  cv_rmse_by_horizon,
  "outputs/hybrid-cv-rmse-by-horizon.csv"
)

figure_cv_horizon <- ggplot(
  cv_rmse_by_horizon,
  aes(x = horizon, y = rmse)
) +
  geom_line(color = "black", linewidth = 0.7) +
  geom_point(color = "black", size = 1.8) +
  scale_x_continuous(
    breaks = seq(1, 24, by = 2)
  ) +
  scale_y_continuous(
    labels = scales::comma
  ) +
  labs(
    x = "Forecast horizon in months",
    y = "RMSE"
  ) +
  papaja::theme_apa(
    base_size = 11,
    base_family = "serif"
  )

ggsave(
  "plots/figure-14-hybrid-cv-rmse-by-horizon.png",
  plot = figure_cv_horizon,
  width = 7,
  height = 4.5,
  dpi = 300
)


