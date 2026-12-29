{smcl}
{* *! version 2.3.0  29dec2026}{...}
{title:Title}

{pstd}{bf:igras_bayes} {hline 2} Balanced estimation under posterior expected
WAPE

{title:Syntax}

{p 8 12 2}{cmd:igras_bayes, ival(}{it:matrix}{cmd:)}
{cmd:brow(}{it:vector}{cmd:) bcol(}{it:vector}{cmd:)}
[{cmd:arow()} {cmd:acol()} {cmd:history()} {cmd:serow()} {cmd:secol()}
{cmd:sub()} {cmd:bsub()} {cmd:sesub()} {cmd:bounds()} {cmd:zerodiagonal(1)}
{cmd:source()} {cmd:reportid()} {cmd:pbad()} {cmd:pbadchange()} {cmd:badscale()}
{cmd:rho()} {cmd:correlation()} {cmd:tables()} {cmd:prob()} {cmd:changed()}
{cmd:mean()} {cmd:sd()} {cmd:shift()} {cmd:inflation()} {cmd:pchange()}
{cmd:directions()} {cmd:order()} {cmd:level()} {cmd:keep(1)} {cmd:scalable(1)}
{cmd:reduced()}]

{title:Model}

{pstd}Use matrix names for matrices and vectors. Scalar settings also accept
numbers. Supply the older table in {cmd:ival()} and current totals in
{cmd:brow()} and {cmd:bcol()}. Supply older margins together. In
{cmd:history()},
{cmd:tables()}, {cmd:directions()} and {cmd:sub()} each row represents a whole
table or a zero-one mask, with cells in row order. Omitted or zero standard
errors make observations exact. Give limits as lower and upper columns in
{cmd:bounds()}. {cmd:zerodiagonal(1)} fixes the diagonal at zero.

{pstd}Use {cmd:tables()}, {cmd:prob()} and {cmd:changed()} together for a finite
prior. Otherwise the normal model uses {cmd:mean()} and {cmd:sd()}, or
{cmd:directions()} for joint shocks in place of {cmd:sd()}. Under change,
{cmd:shift()} changes the mean and {cmd:inflation()} multiplies the SD.
Specify a multiplier of at least 1. Supply one to four directions in
{cmd:directions()}. The multiplier in {cmd:badscale()} must exceed 1.
{cmd:pchange()} sets the probability of change.

{pstd}Positive integer {cmd:source()} and {cmd:reportid()} labels distinguish
sources and reports. {cmd:pbad()} and {cmd:pbadchange()} give source error
probabilities by regime; {cmd:badscale()} multiplies error SDs. Use {cmd:rho()}
for within-source correlation or {cmd:correlation()} for a list of correlation
matrix names in order of first appearance among noisy sources.

{pstd}The default continuous model supports four free directions after
conditioning. {cmd:order()} controls quadrature. {cmd:scalable(1)} uses a
joint approximation for large models; omit {cmd:directions()}, {cmd:keep()}
and {cmd:order()}. {cmd:reduced()} sets a common block size for completion
and GRAS; see {help igras_reduced}. See BAYES.md for limits and assumptions.

{title:Example}

{phang2}{cmd:. matrix V = (60,40\40,60)}{p_end}
{phang2}{cmd:. matrix S = (100,100)}{p_end}
{phang2}{cmd:. igras_bayes, ival(V) brow(S) bcol(S) sd(4) pchange(0)}{p_end}
{phang2}{cmd:. matrix list r(x)}{p_end}

{title:Monte Carlo comparison}

{pstd}
{bf:Which method to use.} Use Huber (the default) if the accuracy of the
subtotals is uncertain. Use GLS if their stated standard errors are reliable,
and bounded weights if large reporting errors are likely. Use the Bayesian
method for prior information or dependent reports. Use the dynamic method to
compare plausible changes over time or to select a further measurement, given
complete past tables and exact current totals.{p_end}

{pstd}
Mean weighted absolute percentage error (WAPE). On each draw, divide the sum of
the absolute cell errors by the sum of the absolute true cell values and
multiply by 100. Cases: (1) small errors as stated; (2) large errors as stated;
(3) threefold error scale for totals; (4) one total raised by 50%; (5)
threefold error scale for subtotals; (6) 30% of subtotals shifted by 50%; (7)
exact totals.{p_end}

    iGRAS             (1)   (2)   (3)   (4)   (5)   (6)   (7)
    {hline 57}
    1.0             32.59 34.80 39.99 36.59 33.70 33.69 32.48
    2.0 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
    2.0 GLS          8.60  9.95 11.10 10.94 10.28 12.86  8.41
    2.1 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
    2.1 bounded      8.64  9.97 11.20 10.97  9.93  9.93  8.46
    2.2 Bayes        9.75 12.51 11.97 12.72 11.73 13.53  8.54
    2.3 dynamic      9.41 11.06 12.62 12.10 10.55 10.30  9.24

{pstd}
The same 10,240 simulated tables were used for all versions. The table for 1.0
is obtained in one call (CLSP-PI + pure GRAS). Version 2.3 retains the Huber
(default), GLS and bounded options of igras. They differ in the treatment of
outlying subtotals. Bayes uses the stated standard errors and one historical
regime. The dynamic method takes the completed older table and the working
totals from steps 1 to 3 of iGRAS, then uses the reported subtotals once. Mean
WAPE is calculated on the draws solved by all the methods in each case. The
numbers of common draws in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230,
10,239, 10,234, 10,239. GLS gave the lowest mean WAPE in cases 1 to 4 and 7.
The bounded method gave the lowest mean in cases 5 and 6, where the errors in
the subtotals were larger than stated. The nominal 95% intervals of the dynamic
method covered 11.4% to 13.7% of the nonzero true values. They describe
uncertainty among the candidate tables with the working totals held fixed. Of
112,640 Bayesian fits in version 2.2, 26 stopped. A separate check of these 26
inputs in version 2.3 gave 20 estimates. In six cases the bounds left too
little probability for the approximation. The figures retain the original
results.{p_end}

{title:Stored results}

{pstd}{cmd:r(x)} holds the decision. {cmd:r(mean)}, {cmd:r(sd)}, {cmd:r(lower)}
and {cmd:r(upper)} summarize marginal posteriors at {cmd:level()} (default
0.95). {cmd:r(expected_wape)} gives the model risks of the decision and mean
in percent. {cmd:r(totals)} summarizes the sums. Where applicable,
{cmd:r(sources)} and {cmd:r(scenarios)} give posterior probabilities.
{cmd:r(approximate)} marks numerical approximations.

{title:Also see}

{pstd}{help igras}, {help igras_reduced}
