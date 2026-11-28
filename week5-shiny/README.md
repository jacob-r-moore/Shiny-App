# Australian Wine Forecast Lab (ADS 506 — Module 5)

Shiny app for comparing TSLM, ETS and ARIMA forecasts of monthly Australian wine sales by varietal (Jan 1980 – Dec 1994).

## Run locally
```r
install.packages(c("shiny", "bslib", "dplyr", "tidyr", "purrr", "ggplot2",
                   "tsibble", "fable", "fabletools", "feasts", "DT"))
shiny::runApp()          # from this folder
```
The data file is read from `data/AustralianWines.csv` (project-relative path).

## Deploy (shinyapps.io)
```r
install.packages("rsconnect")
rsconnect::setAccountInfo(name = "<account>", token = "<token>", secret = "<secret>")
rsconnect::deployApp(appName = "wine-forecast-lab")
```

## What it does
- Monthly `tsibble` keyed by `Varietal`; filters by varietal and date range.
- Train/validation split at a user-chosen month; TSLM, ETS, ARIMA (auto-specified) plus optional seasonal-naive benchmark and log transform.
- Model-spec table (ETS form, ARIMA orders, key parameters, plain-language reading).
- Accuracy table (RMSE, MAE, MAPE, MASE) for training vs. validation, best model flagged, CSV download.
- Side-by-side forecast plots (varietal × model) with 80%/95% prediction intervals, for the validation window and a refit future horizon.
- STL decomposition, seasonal profile and trend/seasonal-strength features.

## Data notes
Header whitespace is trimmed. Rose is missing Jul–Aug 1994 (`*`); those months are linearly interpolated so ETS/STL can run.

## LLM use
UI and helper boilerplate drafted with Claude (Anthropic); reviewed, tested and edited by the author.
