# Stata iGRAS 2.3.0

`igras_dynamic` learns from earlier tables, pools changes across related cells and allows individual links to appear, disappear or change sign. It ranks proposed measurements by the expected reduction in weighted absolute percentage error (WAPE) per unit of cost. It requires complete past tables and exact current margins.

**Which method to use.** Use Huber (the default) if the accuracy of the
subtotals is uncertain. Use GLS if their stated standard errors are reliable,
and bounded weights if large reporting errors are likely. Use the Bayesian
method for prior information or dependent reports. Use the dynamic method to
compare plausible changes over time or to select a further measurement, given
complete past tables and exact current totals.

[Dynamic estimation](DYNAMIC.md) · [Bayesian estimation and reduced models](BAYES.md)

Use Stata 16 or later with the package directory and the dependencies of `igras` on the ado path. See `help igras` for the original interface and `help igras_bayes` for the Bayesian estimator. Keep `igras_bayes.mata` with the ado-files. See `help igras_dynamic` for the dynamic estimator.

## Results of both stages

After a fit, `e(X)` is the balanced table, and `igras` typed alone shows the GRAS result again. The first stage is kept as well:

```stata
igras full, l2 brow(br) bcol(bc) ival(p1-p3) r(1)
igras                         // the balanced table again
estat balance                 // targets, totals of the seed and of the result
estat change, list            // changes from the seed to the balanced table
igras, firststage             // the fit of tmpinvi
estat corr                    // postestimation of tmpinvi
igras, firststage(imputed)    // store the first stage
estimates restore imputed
```

`estat balance` and `estat change` describe the GRAS stage. Every other `estat` subcommand goes to `tmpinvi`. `igras, firststage` replays the results of `tmpinvi`; for a reduced model, `reduced(#)` selects the block. `igras, firststage(name)` stores the estimates of `tmpinvi` under a new name, and the same option can be given with the fit.

## Certification

The dataset `igras_checks.dta` contains the inputs and expected results
of 233 calls. `suite` identifies the set of checks and `test_id` the call.
Run `igras_certification.do` in an empty session with the package directory
on the ado path. The file reads the dataset for each set of checks. For the
newer commands, run `igras_bayes_certification.do` and
`igras_dynamic_certification.do` separately.

## Monte Carlo comparison of iGRAS 1.0 to 2.3

The comparison covers 10,240 simulated tables, with 11 sets of reports on each table. For draw *j* the seed in R was 62000000 + *j*. The results for 1.0 and 2.0 come from the original run. The later methods were run on the same inputs in R. The 2.1 and 2.2 rows use the corresponding calculations from those versions.

The first three tables are complete. In the fourth, 10% or 30% of the cells are missing. The fifth table is estimated from these four tables and its reported totals and subtotals. The tables have 12 or 30 rows and 12 columns. Half of the draws allow negative cells. Zeros and signs do not change. The random disturbances in the reports are independent. The subtotals cover 25% or 60% of the blocks of 3 × 3 cells. The stated standard errors of the totals are 0.2% or 2% for small errors and 1% or 10% for large errors. Those of the subtotals are 5%. Each percentage refers to the reported sum of absolute cell values, so a figure that is too low can look too precise. In cases 3 and 5 the standard deviation of the log error is three times the stated rate. Case 4 adds 50% to one reported gross total. Case 6 raises or lowers about 30% of the reported gross subtotals by 50%, with at least one such change per table. In a signed table the error in the gross sum is added to the true net amount. Thus a 50% error in the gross amount need not correspond to a 50% error in the net amount.

- **1.0 (CLSP-PI + pure GRAS).** In one call the missing cells are filled in from the new totals, rescaled to a common sum. This version cannot use the older totals in the same call and does not use subtotals.
- **2.0 and 2.1.** Both use the totals of the fourth table in completing it. The Huber and GLS estimates of 2.0 are the original benchmarks. The bounded option of 2.1 limits the influence of a discrepant subtotal more strongly. All three options remain available in `igras` in version 2.3. Huber is the default. Use `gls` for the GLS calculation of 2.0 and `bounded` for the bounded calculation of 2.1.
- **2.2.** The scalable Bayesian calculation uses a single historical regime and takes the stated standard errors as given. The prior probabilities of a structural change and of an additional source error are both zero. This specification avoids estimating a separate error state for each of the many independent reports.
- **2.3.** Steps 1 to 3 of iGRAS complete the fourth table and give working totals for the fifth. The dynamic calculation treats the imputed cells as observed and the working totals as exact. Based on these figures, the first three tables and the reported subtotals, it minimizes posterior expected WAPE. Exact totals are used as reported. No subtotal enters the calculation of the working totals.

**Which method to use.** Use Huber (the default) if the accuracy of the subtotals is uncertain. Use GLS if their stated standard errors are reliable, and bounded weights if large reporting errors are likely. Use the Bayesian method for prior information or dependent reports. Use the dynamic method to compare plausible changes over time or to select a further measurement, given complete past tables and exact current totals.

Of 112,640 Bayesian fits in version 2.2, 26 stopped. A separate check of these 26 inputs in version 2.3 gave 20 estimates. In six cases the bounds left too little probability for the approximation. The figures below retain the original results.

**Mean WAPE in percent (lower is better)**

| Case | 1.0 (CLSP-PI + pure GRAS) | 2.0 Huber | 2.0 GLS | 2.1 Huber | 2.1 bounded | 2.2 Bayes | 2.3 dynamic |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 1. Small errors as stated | 32.59 | 8.63 | 8.60 | 8.63 | 8.64 | 9.75 | 9.41 |
| 2. Large errors as stated | 34.80 | 9.96 | 9.95 | 9.96 | 9.97 | 12.51 | 11.06 |
| 3. Threefold error scale for totals | 39.99 | 11.18 | 11.10 | 11.18 | 11.20 | 11.97 | 12.62 |
| 4. One total raised by 50% | 36.59 | 10.96 | 10.94 | 10.96 | 10.97 | 12.72 | 12.10 |
| 5. Threefold error scale for subtotals | 33.70 | 10.00 | 10.28 | 10.00 | 9.93 | 11.73 | 10.55 |
| 6. 30% of subtotals shifted by 50% | 33.69 | 10.50 | 12.86 | 10.50 | 9.93 | 13.53 | 10.30 |
| 7. Exact totals | 32.48 | 8.45 | 8.41 | 8.45 | 8.46 | 8.54 | 9.24 |

Weighted absolute percentage error (WAPE) is the sum of the absolute cell errors in percent of the sum of the absolute true cell values. Each draw has the same weight within its setting, and each of the 64 settings has the same weight. Cases 3 to 6 average the two error levels within a draw and require both fits. Mean WAPE is calculated on the draws solved by all the methods in each case. The numbers of common draws in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230, 10,239, 10,234, 10,239.

GLS gave the lowest mean WAPE in cases 1 to 4 and 7. The bounded method gave the lowest mean in cases 5 and 6, where the errors in the subtotals were larger than stated. In case 6 the reduction relative to 2.0 Huber was 0.569 percentage points for the bounded method and 0.197 for the dynamic method. In the other six cases the dynamic estimate had a higher mean WAPE than 2.0 Huber. The Huber estimates of 2.0 and 2.1 agreed to rounding. The nominal 95% intervals of the dynamic method covered 11.4% to 13.7% of the nonzero true values. They describe uncertainty among the candidate tables with the working totals held fixed.

**Difference from 2.0 Huber in percentage points (Monte Carlo standard error in parentheses)**

| Case | 1.0 (CLSP-PI + pure GRAS) | 2.0 GLS | 2.1 Huber | 2.1 bounded | 2.2 Bayes | 2.3 dynamic |
|:---|---:|---:|---:|---:|---:|---:|
| 1. Small errors as stated | +23.956 (0.108) | -0.030 (0.001) | 0.000 (0.000) | +0.006 (0.001) | +1.116 (0.016) | +0.782 (0.011) |
| 2. Large errors as stated | +24.837 (0.109) | -0.019 (0.001) | 0.000 (0.000) | +0.006 (0.001) | +2.549 (0.026) | +1.094 (0.014) |
| 3. Threefold error scale for totals | +28.804 (0.116) | -0.082 (0.002) | 0.000 (0.000) | +0.025 (0.001) | +0.790 (0.021) | +1.441 (0.014) |
| 4. One total raised by 50% | +25.637 (0.118) | -0.026 (0.003) | 0.000 (0.000) | +0.004 (0.001) | +1.753 (0.024) | +1.138 (0.015) |
| 5. Threefold error scale for subtotals | +23.696 (0.108) | +0.286 (0.005) | 0.000 (0.000) | -0.071 (0.002) | +1.732 (0.020) | +0.550 (0.016) |
| 6. 30% of subtotals shifted by 50% | +23.192 (0.109) | +2.358 (0.022) | 0.000 (0.000) | -0.569 (0.007) | +3.031 (0.024) | -0.197 (0.016) |
| 7. Exact totals | +24.031 (0.108) | -0.035 (0.001) | 0.000 (0.000) | +0.006 (0.001) | +0.089 (0.005) | +0.789 (0.011) |

Each difference uses the draws solved by both methods. A negative value favors the method in the heading. A difference within two Monte Carlo standard errors of zero counts as a tie, using the unrounded values. Rounding can hide small differences. The paired and common samples can differ.

**Solved draws, signs and computing time**

| iGRAS | Solved, % | Wrong signs | 12 × 12, s | 30 × 12, s |
|:---|---:|---:|---:|---:|
| 1.0 | 100 | 14.27 | 0.0775 | 0.819 |
| 2.0 Huber | 100 | 0.00 | 0.0469 | 0.0915 |
| 2.0 GLS | 100 | 0.00 | 0.0481 | 0.0897 |
| 2.1 Huber | 100 | 0.00 | 0.0183 | 0.0312 |
| 2.1 bounded | 100 | 0.00 | 0.0177 | 0.031 |
| 2.2 Bayes | 99.90 | 0.00 | 0.0219 | 0.0403 |
| 2.3 dynamic | 100 | 0.00 | 0.037 | 0.0475 |

Solved draws: lowest percentage in the seven cases. Wrong signs: mean number per table over the seven cases in draws with negative cells. Seconds: median per table on one core over the first 64 draws, including the preparation of the inputs for the dynamic estimate. The times for 1.0 and 2.0 are from the original run. Computer load can differ between runs.

**Coverage and width of the intervals, in percent**

| Case | 2.0 Huber | 2.0 GLS | 2.1 Huber | 2.1 bounded | 2.2 Bayes | 2.3 dynamic |
|:---|---:|---:|---:|---:|---:|---:|
| 1. Small errors as stated | 95.4 / 47.4 | 95.4 / 47.3 | 95.4 / 47.1 | 95.4 / 47.1 | 86.5 / 37.9 | 11.9 / 2.7 |
| 2. Large errors as stated | 95.3 / 53.8 | 95.3 / 53.8 | 95.3 / 53.5 | 95.3 / 53.5 | 84.6 / 40.2 | 11.6 / 2.8 |
| 3. Threefold error scale for totals | 93.2 / 53.5 | 93.2 / 53.4 | 93.2 / 53.2 | 93.2 / 53.2 | 84.3 / 38.9 | 11.4 / 3.0 |
| 4. One total raised by 50% | 94.1 / 54.1 | 94.0 / 54.0 | 94.1 / 53.7 | 94.1 / 53.8 | 83.5 / 39.0 | 11.6 / 3.0 |
| 5. Threefold error scale for subtotals | 94.5 / 50.8 | 94.0 / 50.5 | 94.5 / 50.5 | 94.7 / 50.6 | 84.7 / 39.0 | 13.7 / 3.6 |
| 6. 30% of subtotals shifted by 50% | 93.4 / 51.0 | 89.8 / 50.5 | 93.4 / 50.6 | 94.6 / 50.8 | 81.9 / 38.8 | 12.9 / 3.2 |
| 7. Exact totals | 95.3 / 46.4 | 95.3 / 46.4 | 95.3 / 46.1 | 95.3 / 46.1 | 88.0 / 38.0 | 11.9 / 2.7 |

The first figure is the percentage of nonzero true cells covered by the available nominal 95% intervals. The second is the sum of their widths in percent of the sum of the absolute true values. Each method uses its solved draws. The largest mean percentage of nonzero cells without an interval was 0.107%. Version 1.0 gives no intervals. The original 2.0 results use uncut normal intervals. In the dynamic method the limits are quantiles over at most three candidate tables. The limits coincided for 36.4%, 35.9%, 35.1%, 36.0%, 32.6%, 33.2%, 36.8% of the available intervals in cases 1 to 7, respectively. These intervals of zero width count as available.

**Comparison with entropy and other methods. Mean WAPE in percent**

The seven cases are the same as above. Each case now includes only the draws solved by all 14 methods. This accounts for small differences from the preceding means. The last seven methods start from the older table completed by iGRAS 2.0. Generalized cross-entropy and MKRAS do not use the subtotals. MR-GRAS takes them as exact. Entropy with a weight estimated from the last update was devised for this comparison.

| Method | (1) | (2) | (3) | (4) | (5) | (6) | (7) | Mean |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| iGRAS 1.0 | 32.585 | 34.798 | 39.972 | 36.582 | 33.688 | 33.689 | 32.481 | 34.828 |
| iGRAS 2.0 Huber | 8.632 | 9.965 | 11.181 | 10.965 | 9.999 | 10.500 | 8.450 | 9.956 |
| iGRAS 2.0 GLS | 8.602 | 9.946 | 11.099 | 10.939 | 10.285 | 12.856 | 8.416 | 10.306 |
| iGRAS 2.1 Huber | 8.632 | 9.965 | 11.181 | 10.965 | 9.999 | 10.500 | 8.450 | 9.956 |
| iGRAS 2.1 bounded | 8.639 | 9.971 | 11.206 | 10.969 | 9.927 | 9.932 | 8.457 | 9.871 |
| iGRAS 2.2 Bayes | 9.747 | 12.511 | 11.969 | 12.717 | 11.730 | 13.529 | 8.540 | 11.535 |
| iGRAS 2.3 dynamic | 9.414 | 11.058 | 12.621 | 12.101 | 10.548 | 10.304 | 9.240 | 10.755 |
| GLS balancing | 9.369 | 11.824 | 11.724 | 12.338 | 11.235 | 13.130 | 8.645 | 11.181 |
| Entropy, three points | 9.899 | 13.337 | 18.879 | 15.384 | 17.062 | 23.727 | 9.667 | 15.422 |
| Entropy, learned weight | 9.221 | 11.772 | 11.609 | 12.263 | 11.135 | 13.016 | 8.428 | 11.063 |
| Generalized cross-entropy | 11.060 | 14.694 | 20.525 | 16.024 | 12.877 | 12.877 | 10.811 | 14.124 |
| KRAS | 9.843 | 13.779 | 19.715 | 15.666 | 17.079 | 23.873 | 9.556 | 15.644 |
| MKRAS | 9.027 | 12.197 | 17.381 | 13.310 | 10.611 | 10.610 | 8.815 | 11.707 |
| MR-GRAS | 9.477 | 12.618 | 17.911 | 13.787 | 12.282 | 15.074 | 9.280 | 12.918 |
| Draws | 10,235 | 10,227 | 10,210 | 10,220 | 10,223 | 10,213 | 10,229 |  |

The last column gives the seven cases equal weight. The lowest mean was 9.871% for iGRAS with the bounded option. Among the seven methods outside iGRAS the lowest mean was 11.063% for entropy with the estimated weight. The relative frequency of errors in the subtotals matters for this ranking.

As a check, we used only the 10,160 draws solved by all 14 methods in all seven cases. Relative to entropy with the estimated weight, the reduction in mean WAPE was 1.191 percentage points for the bounded option and 0.308 for the dynamic method. The paired Monte Carlo standard errors were 0.015 and 0.017 percentage points, respectively.

In cases 2, 4, 5 and 6 the dynamic estimate had a lower mean WAPE than each of the seven methods outside iGRAS. In cases 1, 3 and 7 entropy with the estimated weight was more accurate than the dynamic estimate. With exact totals, its mean WAPE was 8.428%, compared with 8.416% for iGRAS 2.0 GLS.

**Choice of weights for subtotals.** With correctly stated subtotal errors (cases 1 to 4 and 7), GLS gave the lowest mean WAPE. On the 10,160 common draws its average advantage over Huber in those five cases was 0.038 percentage points. In cases 5 and 6 its mean WAPE exceeded that of Huber by 1.32 percentage points on average. Use GLS when the reported precision of the subtotals is reliable. Consider the bounded option if large reporting errors are likely.

The results concern these simulated tables. The design does not test changes in the signs of cells, overlapping reports or errors shared by several sources.
