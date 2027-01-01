# Monte Carlo comparison and tests on published use tables

[README](README.md) · [Simulated tables](#simulated-tables-igras-10-to-23) · [Published use tables](#published-use-tables)

This page supplements the section "Monte Carlo comparison" of the [README](README.md) and of `help igras`. It covers all versions together, with computing times and intervals, and the tests on published tables.

## Simulated tables, iGRAS 1.0 to 2.3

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

**Sensitivity to the variance estimate.** GLS balancing and entropy with the learned weight depend on how the scale *φ* of the variances is estimated. The tables above use the update of the last earlier table by GRAS. If that table is only rescaled to the new sum, the mean WAPE of entropy with the learned weight falls to 8.71% in case 1 and 10.37% in case 2, and that of GLS balancing to 8.90% and 10.50%. Both remain less accurate than iGRAS 2.0 Huber (8.63% and 9.96%), by at least 0.08 percentage points.

## Published use tables

The same seven cases were applied to actual use tables. The errors in the totals and subtotals were simulated, so that the estimates can be compared with the published cells. In each selection 10% or 30% of the cells of the preceding table are withheld. The data come from the supply and use tables of the OECD, in current US dollars. The calculations were made in R with the same method.

- **Czech tables.** Intermediate consumption in 44 products and 44 industries. Each year from 1994 to 2024 is estimated 40 times, which gives 1,240 selections. Version 2.2 is left out of the tables, since its Bayesian calculation stopped in 1,505 of 13,640 fits. These tables had been used in developing version 2.0, so this is not an independent test.
- **Other countries.** Intermediate consumption for 46 countries, 443 country-years from 1997 to 2024 and 1,772 selections. Only versions 1.0 and 2.0 were tested, with unchanged settings.
- **Signed tables.** Products by industry groups and final uses for 26 countries, 252 country-years and 1,008 selections. Negative cells account for 12% to 18% of each table.

Countries and years have equal weight. Subtotals cover 25% or 60% of the blocks with nonzero sums. In the Czech results, versions 2.1 and 2.3 use all 1,240 selections and the other rows the selections solved by all methods, so small differences are possible.

**Czech tables. Mean WAPE in percent (lower is better)**

| Method | (1) | (2) | (3) | (4) | (5) | (6) | (7) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| iGRAS 1.0, one call | 39.46 | 41.13 | 45.37 | 41.15 | 40.29 | 40.29 | 39.38 |
| iGRAS 1.0, two calls | 23.82 | 27.63 | 32.70 | 26.80 | 25.72 | 25.72 | 23.46 |
| iGRAS 2.0 Huber | 5.25 | 6.53 | 7.60 | 6.72 | 6.93 | 7.67 | 4.92 |
| iGRAS 2.0 GLS | 5.23 | 6.51 | 7.53 | 6.70 | 7.23 | 9.90 | 4.88 |
| iGRAS 2.1 bounded | 5.26 | 6.53 | 7.62 | 6.72 | 6.84 | 6.95 | 4.93 |
| iGRAS 2.3 dynamic | 5.58 | 7.59 | 8.97 | 7.51 | 6.70 | 6.65 | 5.19 |
| GLS balancing | 5.89 | 7.41 | 7.53 | 7.27 | 7.54 | 9.19 | 4.97 |
| Entropy, three points | 7.14 | 12.26 | 18.94 | 11.40 | 15.38 | 21.67 | 6.72 |
| Entropy, learned weight | 5.85 | 7.39 | 7.49 | 7.25 | 7.51 | 9.13 | 4.88 |
| Generalized cross-entropy | 8.15 | 13.54 | 20.97 | 12.56 | 10.85 | 10.85 | 7.70 |
| KRAS | 7.15 | 12.43 | 19.25 | 11.45 | 15.47 | 21.81 | 6.74 |
| MKRAS | 5.53 | 10.32 | 16.43 | 9.22 | 7.92 | 7.92 | 5.07 |
| MR-GRAS | 6.05 | 10.64 | 16.84 | 9.64 | 10.00 | 13.13 | 5.67 |

**Intermediate consumption of 46 countries. Mean WAPE in percent**

| Method | (1) | (2) | (3) | (4) | (5) | (6) | (7) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| iGRAS 1.0, one call | 39.20 | 41.01 | 45.37 | 41.22 | 40.11 | 40.09 | 39.09 |
| iGRAS 2.0 Huber | 9.36 | 10.50 | 11.52 | 10.76 | 10.89 | 11.69 | 9.05 |
| iGRAS 2.0 GLS | 9.28 | 10.45 | 11.43 | 10.71 | 11.11 | 13.55 | 8.97 |
| GLS balancing | 9.87 | 11.36 | 11.70 | 11.39 | 11.55 | 13.38 | 9.19 |
| Entropy, three points | 10.75 | 15.09 | 21.08 | 14.77 | 17.98 | 23.30 | 10.36 |
| Entropy, learned weight | 9.68 | 11.26 | 11.54 | 11.24 | 11.40 | 13.22 | 8.94 |
| Generalized cross-entropy | 12.63 | 17.25 | 23.91 | 16.73 | 14.94 | 14.93 | 12.19 |
| KRAS | 10.79 | 15.37 | 21.58 | 14.92 | 18.15 | 23.59 | 10.38 |
| MKRAS | 10.30 | 14.21 | 19.73 | 13.64 | 12.26 | 12.25 | 9.91 |
| MR-GRAS | 10.16 | 14.00 | 19.63 | 13.48 | 13.43 | 16.02 | 9.82 |

**Signed tables of 26 countries. Mean WAPE in percent**

| Method | (1) | (2) | (3) | (4) | (5) | (6) | (7) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| iGRAS 1.0, one call | 27.88 | 30.51 | 36.11 | 30.72 | 29.18 | 29.18 | 27.65 |
| iGRAS 2.0 Huber | 8.32 | 8.99 | 9.85 | 9.50 | 9.54 | 10.19 | 8.12 |
| iGRAS 2.0 GLS | 8.26 | 8.94 | 9.78 | 9.45 | 9.80 | 12.28 | 8.06 |
| GLS balancing | 8.14 | 8.80 | 9.97 | 9.51 | 9.48 | 11.56 | 7.95 |
| Entropy, three points | 9.73 | 13.67 | 19.68 | 14.13 | 17.03 | 24.05 | 9.44 |
| Entropy, learned weight | 8.17 | 8.81 | 9.98 | 9.54 | 9.50 | 11.59 | 7.97 |
| Generalized cross-entropy | 9.37 | 14.20 | 21.00 | 13.99 | 11.79 | 11.79 | 8.90 |
| KRAS | 9.88 | 14.59 | 21.23 | 14.65 | 17.67 | 24.94 | 9.56 |
| MKRAS | 9.05 | 12.93 | 18.77 | 12.78 | 10.99 | 10.99 | 8.72 |

MR-GRAS solved fewer than 80% of the signed selections and is left out there. "Two calls" means that iGRAS 1.0 first completes the older table to its own totals and then updates it.

**Coverage of the nominal 95% intervals, in percent of the nonzero cells**

| Tables and version | (1) | (2) | (3) | (4) | (5) | (6) | (7) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Czech, 2.0 Huber | 96.5 | 96.2 | 95.0 | 95.8 | 94.9 | 93.0 | 96.4 |
| Czech, 2.1 bounded | 96.5 | 96.3 | 95.0 | 95.8 | 95.1 | 94.5 | 96.4 |
| Czech, 2.3 dynamic | 0.5 | 0.8 | 0.7 | 0.7 | 1.9 | 1.0 | 0.5 |
| 46 countries, 2.0 Huber | 95.3 | 95.1 | 94.3 | 94.7 | 94.0 | 93.0 | 95.3 |
| Signed, 26 countries, 2.0 Huber | 96.1 | 96.2 | 95.7 | 95.8 | 95.1 | 94.7 | 95.9 |

What the tables show:

- **Tables without or with few negative cells.** With errors as stated (cases 1 and 2) iGRAS 2.0 had a lower mean WAPE than each of the other methods, on the Czech tables and on those of 46 countries. This depends partly on *φ*: with the rescaled table instead of the update by GRAS, entropy with the learned weight equals iGRAS 2.0 on the tables of the 46 countries in case 1 (9.34% and 9.36%, a difference that is not significant) and remains less accurate in case 2 (10.65% and 10.50%). With exact totals (case 7) entropy with the learned weight was slightly more accurate than 2.0 Huber. In case 3 the small differences between iGRAS 2.0 Huber, GLS balancing and entropy with the learned weight on the Czech tables are not significant.
- **Signed tables.** In cases 1, 2 and 7 GLS balancing and entropy with the learned weight were more accurate than iGRAS 2.0, by 0.15 to 0.19 percentage points in cases 1 and 2. GLS balancing was also more accurate in case 5. For tables with many negative cells, compare iGRAS with these methods.
- **Unreliable subtotals.** If 30% of the subtotals are wrong by 50% (case 6), Huber weights were more accurate than GLS weights in every country. On the Czech tables the bounded option reduced the error further, from 7.68% to 6.95% on all selections.
- **Dynamic method.** On the Czech tables it was more accurate than 2.0 Huber only in cases 5 and 6. Its intervals covered at most 1.9% of the cells. Do not read them as intervals for the true values.
- **Failures.** In 104 of the 1,008 signed selections the withheld cells could not meet the totals with the signs of the last earlier table. The same happened in 8 of the 1,772 selections of the 46 countries. If cells change their signs, supply these cells.

The results on published tables hold for this source, for cells withheld at random and for tables of up to 45 rows.
