# Motion Sense Dataset

Measurements of user acceleration and pitch attitude collected by
smartphone accelerometer and gyroscope sensors from 24 participants
performing four activities.

## Usage

``` r
data("motion_sense_data")
```

## Format

A list with two numeric matrices, each with 200 rows (time points) and
96 columns (24 participants x 4 activities):

- user_acceleration:

  user acceleration

- pitch_attitude:

  pitch attitude

## Examples

``` r
data("motion_sense_data")
dim(motion_sense_data$user_acceleration)
#> [1] 200  96
```
