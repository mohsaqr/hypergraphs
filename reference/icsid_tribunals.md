# ICSID arbitration tribunal membership

Tribunal membership for 742 cases registered at the International Centre
for Settlement of Investment Disputes (ICSID) between 1974 and June 2023
for which all three tribunal members and the relevant dates are known.
Each case is represented by three rows, one for each tribunal seat.

## Usage

``` r
icsid_tribunals
```

## Format

A data frame with 2,226 rows and 10 columns:

- case:

  ICSID case number, the hyperedge.

- seat:

  `"president"`, `"arbitrator_1"` or `"arbitrator_2"`.

- arbitrator:

  Name of the arbitrator holding the seat, the node.

- registered:

  Date the case was registered.

- constituted:

  Date the tribunal was constituted.

- concluded:

  Date the case concluded; `NA` for a pending case, whose tribunal stays
  active through the end of observation (2023-06-15).

- is_concluded:

  Whether the archive marks the case as concluded.

- economic_sector:

  Economic sector of the dispute.

- subject:

  Subject of the dispute.

- respondent:

  Respondent state.

## Source

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs
(ICSID dataset). Zenodo.
[doi:10.5281/zenodo.8081513](https://doi.org/10.5281/zenodo.8081513) ,
via the replication archive
[doi:10.5281/zenodo.8081507](https://doi.org/10.5281/zenodo.8081507) .
License CC BY-NC 4.0. Built by `data-raw/legal_hypergraphs.R`.

## Details

The data can be used to construct a temporal hypergraph in which
arbitrators are nodes and tribunals are hyperedges. Each tribunal is
active from its constitution to the conclusion of the case. See
[`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

## Examples

``` r
head(icsid_tribunals[c("case", "seat", "arbitrator", "constituted",
                       "concluded")])
#>       case         seat             arbitrator constituted  concluded
#> 1 ARB/74/1 arbitrator_1 Jacques Michel GROSSEN  1974-10-07 1977-08-29
#> 2 ARB/74/1 arbitrator_2       Dominique PONCET  1974-10-07 1977-08-29
#> 3 ARB/74/1    president           Pierre CAVIN  1974-10-07 1977-08-29
#> 4 ARB/74/2 arbitrator_1           Michael KERR  1974-12-16 1977-02-27
#> 5 ARB/74/2 arbitrator_2           Fuad ROUHANI  1974-12-16 1977-02-27
#> 6 ARB/74/2    president          Jørgen TROLLE  1974-12-16 1977-02-27
tribunals <- hypergraph_temporal(icsid_tribunals, node = "arbitrator",
                                 hyperedge = "case", start = "constituted",
                                 end = "concluded")
summary(tribunals)
#>   n_nodes n_hyperedges n_event_times first_time last_time n_memberships
#> 1     441          742          1076          0     17782          2226
#>   mean_edge_size median_edge_size mean_duration   format time_unit
#> 1              3                3      1303.436 interval      days
```
