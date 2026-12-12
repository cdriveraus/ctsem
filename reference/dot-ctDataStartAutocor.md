# Pooled within-subject lag-1 correlation, and the median interval.

Successive observations within a subject, pooled. Crude by design: it
only has to put the drift in the right decade, and it is clamped
afterwards. Rows where the column is missing are dropped first, so the
pairs are the same whatever rows with nothing observed the data hold: on
a monthly grid with three observations a person, pairs of neighbouring
rows left none, and the drift started at its default where the same data
without the empty rows started it from the data, in another basin, 70
nats lower.

## Usage

``` r
.ctDataStartAutocor(datalong, column, idname, timename)
```
