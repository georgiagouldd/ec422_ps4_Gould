library(tidyverse)
library(fpp3)
library(BVAR)

# Part 2- ARIMA vs. ETS

#2.1 The Data
##2.1a Read the file and build a tsibble
liquor_raw <- read_csv(
  "data/MRTSSM4453USN.csv",
  na = ".",
  col_types = cols(
    observation_date = col_date(format = "%Y-%m-%d"),
    MRTSSM4453USN = col_double()
  )
)

liquor <- liquor_raw |>
  transmute(Month = yearmonth(observation_date), sales = MRTSSM4453USN) |>
  as_tsibble(index = Month) |>
  filter(Month <= yearmonth("2019 Dec"))

has_gaps(liquor) #NOTE: 1x1 tibble .gaps <lgl> false
##2.1b Plot sales
liquor |>
  autoplot(sales) +
  labs(title = "U.S. Retail Sales: Beer, Wine & Liquor Stores",
       x = "Month", y = "Millions of dollars")
liquor |>
  gg_season(log(sales)) +
  labs(title = "Seasonal Plot of Log Sales",
       x = "Month", y = "Log of sales")

#2.2 Fit Both Models
##2.2a ARIMA and ETS
liquor_fit <- liquor |>
  model(arima = ARIMA(log(sales)),
        ets   = ETS(log(sales)))

liquor_fit |> select(arima) |> report()
liquor_fit |> select(ets) |> report()

#2.2b Check the residuals with gg_tsresiduals and Ljung-Box test
liquor_fit |> select(arima) |> gg_tsresiduals()

liquor_fit |>
  select(arima) |>
  augment() |>
  features(.innov, ljung_box, lag = 24, dof = 6)

#2.3 The Horse Race
##2.3a Expanding-window TS-CV (SLOW: 10+ minutes)
liquor_cv <- liquor |>
  stretch_tsibble(.init = 120, .step = 1) |>
  filter(.id < max(.id))

# Number of forecast origins in the TS-CV 
n_distinct(liquor_cv$.id)

liquor_cv_fit <- liquor_cv |>
  model(snaive = SNAIVE(sales),
        ets    = ETS(log(sales)),
        arima  = ARIMA(log(sales)))

saveRDS(liquor_cv_fit, "results/liquor_cv_fit.rds")

##2.3b One-month-ahead forecasts and accuracy
liquor_cv_fc <- liquor_cv_fit |>
  forecast(h = 1)

# Dates of the first and last forecasts
range(liquor_cv_fc$Month)

liquor_acc <- liquor_cv_fc |>
  accuracy(liquor, measures = list(RMSE = RMSE, MAE = MAE))

liquor_acc |> knitr::kable(digits = 2)
saveRDS(liquor_acc, "results/liquor_acc.rds")

#2.4 Diebold-Mariano tests
liquor_errs <- liquor_cv_fc |>
  as_tibble() |>
  left_join(as_tibble(liquor) |> select(Month, actual = sales),
            by = "Month") |>
  mutate(e = actual - .mean) |>
  select(Month, .model, e) |>
  pivot_wider(names_from = .model, values_from = e)

saveRDS(liquor_errs, "results/liquor_errs.rds")

# ARIMA vs. ETS
dm_arima_ets <- forecast::dm.test(liquor_errs$arima, liquor_errs$ets,
                                  h = 1, power = 2)
dm_arima_ets

# ARIMA vs. seasonal random walk
dm_arima_snaive <- forecast::dm.test(liquor_errs$arima, liquor_errs$snaive,
                                     h = 1, power = 2)
dm_arima_snaive

saveRDS(list(arima_ets = dm_arima_ets, arima_snaive = dm_arima_snaive),
        "results/dm_liquor.rds")

# Part 3- Forecast Combination

##3a Equal-weight combination of ARIMA and ETS
liquor_combo_fc <- liquor_cv_fit |>
  mutate(combo = (arima + ets) / 2) |>
  forecast(h = 1)

combo_acc <- liquor_combo_fc |>
  accuracy(liquor, measures = list(RMSE = RMSE, MAE = MAE))

combo_acc |> knitr::kable(digits = 2)
saveRDS(combo_acc, "results/combo_acc.rds")

##3b Correlation of ARIMA and ETS forecast errors
cor(liquor_errs$arima, liquor_errs$ets)




