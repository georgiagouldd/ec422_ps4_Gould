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





