# Forecasting Monthly Measles Cases in Romania

How accurately can monthly measles cases be forecast with time-series models, and does adding vaccination coverage improve accuracy? This R project compares five baseline models with a vaccination-adjusted model using 156 months of WHO surveillance data from January 2012 through December 2024.

![Observed and forecast monthly measles cases on a log scale across six models during the 2023–2024 holdout](plots/figure-12-log-scale-forecast-comparison-facets-apa.png)

## Forecast results

I trained the models on January 2012–December 2022 and held out the next 24 months. The hybrid combines a regression on log-transformed cases with a time trend, calendar-month indicators, and the gap between 95% and second-dose measles vaccine coverage. It uses a seasonal ARIMA model to forecast the regression residuals.

| Model | 2023–2024 holdout RMSE (cases) |
| --- | ---: |
| Vaccination-adjusted hybrid | 2,172.65 |
| STL decomposition with ETS | 2,173.13 |
| Seasonal ARIMA | 2,174.81 |
| Exponential smoothing | 2,175.30 |
| Seasonal naïve | 2,175.95 |
| Random walk with drift | 2,176.53 |

The hybrid had the lowest RMSE by 0.49 cases, calculated before rounding. All six models substantially underpredicted the outbreak peak. Hybrid forecasts in the holdout and rolling-origin evaluation use the observed annual coverage for the months being predicted. Their errors therefore describe performance conditional on knowing coverage. The separate 2025–2026 projections, fitted through December 2024, carry the final observed coverage forward.

The analysis coded 28 months with no WHO case entry as zero to form a regular monthly series. Those values represent a modeling assumption about reporting. Annual national vaccination coverage also has limited ability to capture local gaps in immunity.

## Explore the project

- [R Markdown report](report/measles-romania-forecasting-report.Rmd) covers decomposition, model diagnostics, and why forecast error grows with horizon.
- [Analysis scripts](scripts/) clean the source data, analyze the time series, and fit and evaluate the models.
- [Results tables](outputs/) include the holdout predictions and RMSE by forecast horizon.
- [Figures](plots/) include the observed series, forecast comparisons, and 2025–2026 projections.

## Run the analysis

1. Open `measles_romania_forecasting.Rproj` in RStudio, or open a terminal in the repository root. Install the R packages once.

   ```r
   install.packages(c("readxl", "dplyr", "readr", "lubridate", "tidyr",
                      "ggplot2", "forecast", "scales", "broom", "papaja"))
   ```

2. Create a `data_raw/` folder and save both WHO workbooks inside it with the following filenames. The case workbook comes from the provisional measles and rubella series. The coverage workbook supplies the WHO/UNICEF national immunization coverage estimates (WUENIC). WHO may revise historical values in newer downloads. [WHO Immunization Data Portal](https://immunizationdata.who.int/global)

   | Input | Filename |
   | --- | --- |
   | [Monthly measles and rubella case counts](https://immunizationdata.who.int/docs/librariesprovider21/measles-and-rubella/404-table-web-epi-curve-data.xlsx?sfvrsn=5922ebf7_15) | `404-table-web-epi-curve-data.xlsx` |
   | [All vaccination coverage data](https://srhdpeuwpubsa-geecgzbpd5h0fueu.z01.azurefd.net/whdh/WIISE/export/coverage-data.xlsx) | `coverage-data.xlsx` |

3. Run the analysis from the repository root. It generates cleaned data, CSV tables, and plots.

   ```sh
   Rscript scripts/00-run-analysis.R
   ```

   In RStudio, run `source("scripts/00-run-analysis.R")` in the console.
