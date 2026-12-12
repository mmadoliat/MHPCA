# Electrical Power Dataset

Daily curves of household electric power and voltage, starting on 17
December 2006, with 288 readings per day (5-minute intervals).

## Usage

``` r
data("electrical_power_data")
```

## Format

A list with two data frames, \`power\` and \`voltage\`, each with 1440
rows (days) and 291 columns: \`year\`, \`month\` and \`day\`, followed
by the 288 readings of that day in columns \`X1\` to \`X288\`.

## Examples

``` r
data("electrical_power_data")
dim(electrical_power_data$power)
#> [1] 1440  291
```
