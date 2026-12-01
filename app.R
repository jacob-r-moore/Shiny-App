# ADS 506 — Module 5: Australian Wine Forecast Lab
# Compare TSLM, ETS and ARIMA forecasts for Australian wine sales by varietal.
# Boilerplate drafted with help from an LLM (Claude, Anthropic); code reviewed,
# tested and edited by the author. See the About tab.

library(shiny)
library(bslib)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tsibble)
library(fable)      # also attaches fabletools
library(feasts)
library(urca)      # used by ARIMA() unit-root tests; listed so shinyapps.io installs it
library(DT)

# ---- Data ------------------------------------------------------------------
# Project-relative path: keep the CSV in data/ next to app.R.
raw <- read.csv("data/AustralianWines.csv", check.names = FALSE,
                na.strings = c("*", ""), stringsAsFactors = FALSE)
names(raw) <- trimws(names(raw))            # source headers have trailing spaces

# "Jan-80" -> yearmonth. month.abb is locale-independent.
parse_month <- function(x) {
  yy <- as.integer(substr(x, 5, 6))
  make_yearmonth(year  = ifelse(yy >= 50, 1900L + yy, 2000L + yy),
                 month = match(substr(x, 1, 3), month.abb))
}

wines <- raw |>
  mutate(Month = parse_month(Month)) |>
  pivot_longer(-Month, names_to = "Varietal", values_to = "Sales") |>
  mutate(Varietal = recode(Varietal, sparkling = "Sparkling"),
         Sales = as.numeric(Sales)) |>
  arrange(Varietal, Month) |>
  group_by(Varietal) |>
  # Rose has two missing months (Jul/Aug 1994, coded "*"). ETS/STL need a
  # complete series, so fill them by linear interpolation.
  mutate(Imputed = is.na(Sales),
         Sales = approx(seq_along(Sales), Sales, xout = seq_along(Sales))$y) |>
  ungroup() |>
  as_tsibble(index = Month, key = Varietal)

varietals <- sort(unique(wines$Varietal))
min_date  <- as.Date(min(wines$Month))
max_date  <- as.Date(max(wines$Month))
MIN_TRAIN <- 24   # months; seasonal models need at least two full years

# ---- Helpers -----------------------------------------------------------------
months_between <- function(a, b) {        # whole months from a to b
  a <- as.POSIXlt(as.Date(a)); b <- as.POSIXlt(as.Date(b))
  (b$year - a$year) * 12L + (b$mon - a$mon)
}

label_tip <- function(label, tip) {
  tooltip(tags$span(label, tags$span("ⓘ", style = "cursor:help;color:#6c757d;")),
          tip, placement = "right")
}

fit_models <- function(data, models, log_tf) {
  specs <- list()
  if (log_tf) {
    if ("TSLM"   %in% models) specs$TSLM   <- TSLM(log(Sales) ~ trend() + season())
    if ("ETS"    %in% models) specs$ETS    <- ETS(log(Sales))
    if ("ARIMA"  %in% models) specs$ARIMA  <- ARIMA(log(Sales))
    if ("SNAIVE" %in% models) specs$SNAIVE <- SNAIVE(log(Sales))
  } else {
    if ("TSLM"   %in% models) specs$TSLM   <- TSLM(Sales ~ trend() + season())
    if ("ETS"    %in% models) specs$ETS    <- ETS(Sales)
    if ("ARIMA"  %in% models) specs$ARIMA  <- ARIMA(Sales)
    if ("SNAIVE" %in% models) specs$SNAIVE <- SNAIVE(Sales)
  }
  do.call(model, c(list(data), specs))
}

explain_ets <- function(s) {
  parts <- regmatches(s, regexec("ETS\\(([AM]),(N|A|Ad),(N|A|M)\\)", s))[[1]]
  if (length(parts) < 4) return("")
  err <- c(A = "additive errors", M = "multiplicative errors")[parts[2]]
  trd <- c(N = "no trend", A = "linear trend", Ad = "damped trend")[parts[3]]
  sea <- c(N = "no seasonality", A = "fixed-size seasonal swings",
           M = "seasonal swings that scale with the level")[parts[4]]
  paste(err, trd, sea, sep = "; ")
}

explain_arima <- function(s) {
  n <- as.integer(regmatches(s, gregexpr("[0-9]+", s))[[1]])
  if (length(n) < 3) return("")
  out <- sprintf("%d AR + %d MA terms, differenced %d time(s)", n[1], n[3], n[2])
  if (length(n) >= 6)
    out <- paste0(out, sprintf("; seasonal: %d AR + %d MA, seasonally differenced %d time(s)",
                               n[4], n[6], n[5]))
  if (grepl("drift|mean", s)) out <- paste0(out, "; includes constant")
  out
}

spec_table <- function(fit, log_tf) {
  mods <- mable_vars(fit)
  specs <- map_dfr(mods, function(m) {
    tibble(Varietal = fit$Varietal, Model = m,
           Specification = map_chr(fit[[m]], function(x) tryCatch(model_sum(x), error = function(e) "failed")))
  })
  pars <- tryCatch(
    tidy(fit) |>
      filter((.model == "ETS" & term %in% c("alpha", "beta", "gamma", "phi")) |
             .model == "ARIMA" |
             (.model == "TSLM" & term == "trend()")) |>
      group_by(Varietal, .model) |>
      summarise(Parameters = paste0(term, " = ", signif(estimate, 3), collapse = ", "),
                .groups = "drop"),
    error = function(e) tibble(Varietal = character(), .model = character(), Parameters = character())
  )
  specs |>
    left_join(pars, by = c("Varietal", "Model" = ".model")) |>
    mutate(
      Specification = case_when(Model == "TSLM"   ~ "TSLM: trend() + season()",
                                Model == "SNAIVE" ~ "Seasonal naive (same month last year)",
                                TRUE ~ Specification),
      `Plain-language reading` = case_when(
        Model == "ETS"    ~ map_chr(Specification, explain_ets),
        Model == "ARIMA"  ~ map_chr(Specification, explain_arima),
        Model == "TSLM"   ~ "straight-line trend + 11 monthly dummies",
        Model == "SNAIVE" ~ "benchmark: repeats last year's value",
        TRUE ~ ""),
      Transformation = if (log_tf) "log(Sales)" else "none",
      Parameters = coalesce(Parameters, "—")
    ) |>
    arrange(Varietal, Model)
}

pi_table <- function(fc) {
  fc |>
    hilo(level = c(80, 95)) |>
    unpack_hilo(c(`80%`, `95%`)) |>
    as_tibble() |>
    transmute(Varietal, .model, Date = as.Date(Month), .mean,
              lo80 = `80%_lower`, hi80 = `80%_upper`,
              lo95 = `95%_lower`, hi95 = `95%_upper`)
}

forecast_plot <- function(pi, actual, boundary = NULL, title = NULL) {
  ggplot() +
    geom_ribbon(data = pi, aes(Date, ymin = lo95, ymax = hi95, fill = "95% interval")) +
    geom_ribbon(data = pi, aes(Date, ymin = lo80, ymax = hi80, fill = "80% interval")) +
    geom_line(data = actual, aes(Date, Sales, colour = "Actual"), linewidth = 0.45) +
    geom_line(data = pi, aes(Date, .mean, colour = "Forecast mean"), linewidth = 0.8) +
    { if (!is.null(boundary)) geom_vline(xintercept = boundary, linetype = "dashed", colour = "grey40") } +
    facet_grid(Varietal ~ .model, scales = "free_y") +
    scale_fill_manual(NULL, values = c("80% interval" = "#6baed6", "95% interval" = "#c6dbef"),
                      breaks = c("80% interval", "95% interval")) +
    scale_colour_manual(NULL, values = c("Actual" = "black", "Forecast mean" = "#08519c")) +
    scale_x_date(date_labels = "%Y") +
    labs(x = NULL, y = "Sales (thousand litres)", title = title) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "top", strip.text = element_text(face = "bold"),
          panel.border = element_rect(fill = NA, colour = "grey85"))
}

# ---- UI --------------------------------------------------------------------
ui <- page_navbar(
  title = "Australian Wine Forecast Lab",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  fillable = FALSE,   # let cards grow to their plot/table height (page scrolls)
  sidebar = sidebar(
    width = 310,
    selectInput("varietal",
                label_tip("Varietal(s)", "Pick one or more wine types. Each is modelled separately."),
                choices = varietals, selected = c("Sparkling", "Red"), multiple = TRUE),
    sliderInput("dates",
                label_tip("Date range", "Only months in this range are plotted and modelled."),
                min = min_date, max = max_date, value = c(min_date, max_date),
                timeFormat = "%b %Y"),
    sliderInput("train_end",
                label_tip("Training ends", "Models are fit through this month; later months are held out as the validation window (min. 24 training months)."),
                min = as.Date(yearmonth(min_date) + MIN_TRAIN - 1),
                max = as.Date(yearmonth(max_date) - 1),
                value = as.Date("1992-12-01"), timeFormat = "%b %Y"),
    sliderInput("h",
                label_tip("Forecast horizon (months)", "How far past the last selected month the future forecast runs."),
                min = 1, max = 36, value = 12, step = 1),
    checkboxGroupInput("models", "Models",
                       choices = c("TSLM" = "TSLM", "ETS" = "ETS", "ARIMA" = "ARIMA",
                                   "Seasonal naive (benchmark)" = "SNAIVE"),
                       selected = c("TSLM", "ETS", "ARIMA")),
    checkboxInput("log_tf",
                  label_tip("Log-transform sales", "Fits models to log(Sales). Stabilises seasonal swings that grow with the level; forecasts are back-transformed."),
                  value = FALSE),
    helpText("Models use automatic specification (fable). Results update a moment after you change an input.")
  ),

  nav_panel(
    "Explore",
    layout_columns(
      col_widths = c(8, 4),
      card(card_header("Monthly sales (shaded = validation window)"),
           plotOutput("ts_plot", height = "auto")),
      card(card_header("Trend vs. seasonality (STL features)"),
           tableOutput("strength_tbl"),
           card_footer("Strength runs 0–1: share of variation explained by the trend or the yearly seasonal pattern."))
    ),
    navset_card_tab(
      nav_panel("Seasonal profile", plotOutput("season_plot", height = "auto")),
      nav_panel("STL decomposition",
                selectInput("decomp_var", "Varietal to decompose", choices = NULL),
                plotOutput("stl_plot", height = "520px"))
    )
  ),

  nav_panel(
    "Models & Accuracy",
    uiOutput("best_boxes"),
    card(card_header("Model specifications (fit on the training window)"),
         DTOutput("spec_tbl")),
    card(card_header(
           div(class = "d-flex justify-content-between align-items-center",
               span("Accuracy: training vs. validation (★ = lowest validation RMSE)"),
               downloadButton("dl_acc", "CSV", class = "btn-sm"))),
         DTOutput("acc_tbl"))
  ),

  nav_panel(
    "Forecasts",
    card(card_header(textOutput("val_title")),
         plotOutput("val_plot", height = "auto")),
    card(card_header(textOutput("fut_title")),
         plotOutput("fut_plot", height = "auto"))
  ),

  nav_panel(
    "About",
    card(markdown("
### About this app
**Data.** `AustralianWines.csv` (course dataset): monthly Australian wine sales, Jan 1980 – Dec 1994,
for six varietals (Fortified, Red, Rose, Sparkling, Sweet white, Dry white), in thousands of litres.
Header whitespace is trimmed and the data are reshaped into a monthly `tsibble` keyed by `Varietal`.
Rose is missing Jul and Aug 1994 (coded `*`); those two months are filled by linear interpolation so ETS and STL can run.

**Workflow.** Filter by varietal and date range → split at *Training ends* (training = up to and including that month,
validation = the rest of the range) → fit `TSLM(Sales ~ trend() + season())`, `ETS(Sales)` and `ARIMA(Sales)`
with automatic specification (optional seasonal-naive benchmark and log transform) → forecast the validation window and score with
`fabletools::accuracy()` → refit on the full selected range and forecast *h* months ahead. Intervals are 80% and 95%.

**Reading the results.** Pick models on *validation* accuracy, not training accuracy; a model can fit the past well and still forecast poorly.
RMSE and MAE are in thousand litres; MAPE is a percentage; MASE < 1 beats a seasonal-naive forecast on the training data.

**Reproduce a figure.** Set the sidebar inputs listed in the figure caption of the report; every output updates from those inputs only.

**Packages.** shiny, bslib, fable, fabletools, feasts, tsibble, dplyr, tidyr, purrr, ggplot2, DT.

**LLM use.** Boilerplate (UI layout, helper functions) was drafted with Claude (Anthropic) and reviewed, tested and edited by the author.
"))
  )
)

# ---- Server ----------------------------------------------------------------
server <- function(input, output, session) {

  # Keep the training-end slider inside the selected date range.
  observeEvent(input$dates, {
    lo <- as.Date(yearmonth(input$dates[1]) + MIN_TRAIN - 1)
    hi <- as.Date(yearmonth(input$dates[2]) - 1)
    if (lo <= hi) {
      val <- min(max(as.Date(yearmonth(input$train_end)), lo), hi)
      updateSliderInput(session, "train_end", min = lo, max = hi, value = val)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$varietal, {
    cur <- isolate(input$decomp_var)
    v <- input$varietal
    updateSelectInput(session, "decomp_var", choices = if (length(v)) v else character(0),
                      selected = if (!is.null(cur) && cur %in% v) cur else v[1])
  }, ignoreNULL = FALSE)

  params <- reactive({
    list(varietal  = sort(input$varietal),
         start     = yearmonth(input$dates[1]),
         end       = yearmonth(input$dates[2]),
         train_end = yearmonth(input$train_end),
         h         = input$h,
         models    = input$models,
         log_tf    = isTRUE(input$log_tf))
  }) |> debounce(600)

  filtered <- reactive({
    p <- params()
    validate(need(length(p$varietal) > 0, "Select at least one varietal."))
    wines |> filter(Varietal %in% p$varietal, Month >= p$start, Month <= p$end)
  })

  check_split <- function(p) {
    n_train <- months_between(p$start, p$train_end) + 1
    n_valid <- months_between(p$train_end, p$end)
    validate(
      need(length(p$models) > 0, "Select at least one model."),
      need(n_train >= MIN_TRAIN, sprintf("Training window has %d months; move 'Training ends' later or widen the date range (need %d).", n_train, MIN_TRAIN)),
      need(n_valid >= 1, "No validation months: move 'Training ends' before the end of the date range.")
    )
  }

  results <- reactive({
    p <- params()
    dat <- filtered()
    check_split(p)
    train <- dat |> filter(Month <= p$train_end)
    valid <- dat |> filter(Month >  p$train_end)

    withProgress(message = "Fitting models", value = 0, {
      incProgress(0.1, detail = "training window")
      fit <- fit_models(train, p$models, p$log_tf)
      incProgress(0.3, detail = "validation forecasts")
      fc_val <- forecast(fit, new_data = valid)
      incProgress(0.2, detail = "refit on full range")
      fit_full <- fit_models(dat, p$models, p$log_tf)
      fc_fut <- forecast(fit_full, h = p$h)
      incProgress(0.2, detail = "accuracy")
      acc <- bind_rows(accuracy(fit), accuracy(fc_val, dat)) |>
        mutate(Window = if_else(.type == "Training", "Training", "Validation")) |>
        select(Varietal, Model = .model, Window, RMSE, MAE, MAPE, MASE)
      best <- acc |>
        filter(Window == "Validation", !is.na(RMSE)) |>
        group_by(Varietal) |>
        slice_min(RMSE, n = 1, with_ties = FALSE) |>
        ungroup()
      acc <- acc |>
        left_join(best |> transmute(Varietal, Model, Window, Best = "★"),
                  by = c("Varietal", "Model", "Window")) |>
        mutate(Best = coalesce(Best, "")) |>
        arrange(Varietal, Model, desc(Window == "Training"))
      incProgress(0.2)
    })

    list(p = p, dat = dat, fit = fit, fc_val = fc_val, fc_fut = fc_fut,
         acc = acc, best = best, spec = spec_table(fit, p$log_tf))
  }) |> bindCache(params())

  n_var <- reactive(max(1, length(params()$varietal)))

  # ---- Explore ----
  output$ts_plot <- renderPlot({
    p <- params()
    df <- filtered() |> as_tibble() |> mutate(Date = as.Date(Month))
    g <- ggplot(df, aes(Date, Sales)) +
      geom_line(colour = "#2c3e50") +
      facet_wrap(~Varietal, ncol = 1, scales = "free_y") +
      scale_x_date(date_labels = "%Y", date_breaks = "2 years") +
      labs(x = NULL, y = "Sales (thousand litres)") +
      theme_minimal(base_size = 13) + theme(strip.text = element_text(face = "bold"))
    if (p$train_end < p$end)
      g <- g + annotate("rect", xmin = as.Date(p$train_end + 1), xmax = as.Date(p$end),
                        ymin = -Inf, ymax = Inf, alpha = 0.12, fill = "#e67e22")
    g
  }, height = function() 200 * n_var() + 40)

  output$strength_tbl <- renderTable({
    dat <- filtered()
    validate(need(nrow(dat) >= 24 * n_var(), "Need at least 24 months to estimate seasonality."))
    peaks <- dat |> as_tibble() |>
      mutate(m = as.integer(format(as.Date(Month), "%m"))) |>
      group_by(Varietal, m) |> summarise(avg = mean(Sales), .groups = "drop_last") |>
      summarise(`Peak month` = month.abb[m[which.max(avg)]],
                `Peak / avg month` = sprintf("%.2fx", max(avg) / mean(avg)), .groups = "drop")
    dat |>
      features(Sales, feat_stl) |>
      select(Varietal, `Trend strength` = trend_strength,
             `Seasonal strength` = seasonal_strength_year) |>
      left_join(peaks, by = "Varietal")
  }, digits = 2, striped = TRUE, spacing = "s")

  output$season_plot <- renderPlot({
    df <- filtered() |> as_tibble() |>
      mutate(Year = as.integer(format(as.Date(Month), "%Y")),
             Mon  = factor(month.abb[as.integer(format(as.Date(Month), "%m"))], levels = month.abb))
    ggplot(df, aes(Mon, Sales, group = Year, colour = factor(Year))) +
      geom_line(alpha = 0.8) +
      facet_wrap(~Varietal, scales = "free_y", ncol = 2) +
      scale_colour_viridis_d(name = "Year") +
      guides(colour = guide_legend(ncol = 1)) +
      labs(x = NULL, y = "Sales (thousand litres)") +
      theme_minimal(base_size = 13) + theme(strip.text = element_text(face = "bold"))
  }, height = function() 230 * ceiling(n_var() / 2) + 60)

  output$stl_plot <- renderPlot({
    req(input$decomp_var)
    dat <- filtered() |> filter(Varietal == input$decomp_var)
    validate(need(nrow(dat) >= 24, "Need at least 24 months for STL."))
    dat |>
      model(STL(Sales ~ trend(window = 21) + season(window = 13), robust = TRUE)) |>
      components() |>
      autoplot() +
      labs(title = paste("STL decomposition —", input$decomp_var)) +
      theme_minimal(base_size = 13)
  })

  # ---- Models & Accuracy ----
  output$best_boxes <- renderUI({
    b <- results()$best
    if (nrow(b) == 0) return(NULL)
    boxes <- map(seq_len(nrow(b)), function(i) {
      value_box(title = paste(b$Varietal[i], "— best on validation"),
                value = b$Model[i],
                p(sprintf("RMSE %.0f  |  MAPE %.1f%%", b$RMSE[i], b$MAPE[i])))
    })
    do.call(layout_column_wrap, c(list(width = 1 / min(3, nrow(b))), boxes))
  })

  output$spec_tbl <- renderDT({
    datatable(results()$spec, rownames = FALSE,
              options = list(dom = "t", pageLength = 100, ordering = FALSE))
  })

  output$acc_tbl <- renderDT({
    datatable(results()$acc, rownames = FALSE,
              options = list(dom = "t", pageLength = 100, ordering = FALSE)) |>
      formatRound(c("RMSE", "MAE"), 1) |>
      formatRound(c("MAPE", "MASE"), 2) |>
      formatStyle("Window", target = "row",
                  backgroundColor = styleEqual(c("Training", "Validation"), c("#f4f6f7", "#e3f0fb"))) |>
      formatStyle("Best", target = "row", fontWeight = styleEqual("★", "bold"))
  })

  output$dl_acc <- downloadHandler(
    filename = function() "wine_model_accuracy.csv",
    content  = function(file) write.csv(results()$acc, file, row.names = FALSE)
  )

  # ---- Forecasts ----
  output$val_title <- renderText({
    p <- params()
    sprintf("Validation: trained through %s, forecast %s – %s vs. actuals",
            format(p$train_end), format(p$train_end + 1), format(p$end))
  })

  output$val_plot <- renderPlot({
    r <- results()
    actual <- r$dat |> filter(Month > r$p$train_end - 36) |>
      as_tibble() |> mutate(Date = as.Date(Month))
    forecast_plot(pi_table(r$fc_val), actual,
                  boundary = as.Date(r$p$train_end))
  }, height = function() 240 * n_var() + 80)

  output$fut_title <- renderText({
    p <- params()
    sprintf("Future: refit on %s – %s, forecast %d month(s) ahead",
            format(p$start), format(p$end), p$h)
  })

  output$fut_plot <- renderPlot({
    r <- results()
    actual <- r$dat |> filter(Month > r$p$end - 48) |>
      as_tibble() |> mutate(Date = as.Date(Month))
    forecast_plot(pi_table(r$fc_fut), actual, boundary = as.Date(r$p$end))
  }, height = function() 240 * n_var() + 80)
}

shinyApp(ui, server)
