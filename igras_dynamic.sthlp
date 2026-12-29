{smcl}
{* *! version 2.3.0  29dec2026}{...}
{title:Title}

{pstd}{bf:igras_dynamic} {hline 2} Dynamic estimates and the value of
measurements

{title:Syntax}

{p 8 12 2}{cmd:igras_dynamic, ival(}{it:matrix}{cmd:)}
{cmd:brow(}{it:vector}{cmd:) bcol(}{it:vector}{cmd:)}
[{cmd:history()} {cmd:groups()} {cmd:discount()} {cmd:innovation()}
{cmd:individual()} {cmd:pooled()} {cmd:robust()} {cmd:reserve()} {cmd:tables()}
{cmd:prob()} {cmd:mutable()} {cmd:moves()} {cmd:sub()} {cmd:bsub()}
{cmd:sesub()}
{cmd:source()} {cmd:pbad()} {cmd:badscale()} {cmd:rho()} {cmd:query()}
{cmd:resolution()} {cmd:mistake()} {cmd:cost()} {cmd:level()} {cmd:reduced()}]

{pstd}Supply matrix names and use numbers or matrix names for scalar controls.
Use a complete latest table in {cmd:ival()} and exact current margins.
In {cmd:history()} supply strictly earlier complete tables, oldest first,
one per row in row order. {cmd:groups()} pools changes across cells.
Set the discount and innovation, individual or pooled SDs to control learning.
{cmd:robust()} preserves part of the base prior; {cmd:reserve()} assigns
mass to eligible alternatives.
The multiplier in {cmd:badscale()} must be at least 1.

{pstd}Give possible balanced tables and relative weights in {cmd:tables()}
and {cmd:prob()}, or use historical forecasts. {cmd:mutable()} identifies
cells where a link may open, close or change sign. {cmd:moves()} gives
one balanced transfer per row: two row numbers, two column numbers and
the amount. Supply observations and errors as in {help igras_bayes}.

{pstd}Each row in {cmd:query()} is a measurement mask in row order.
Set the rounding step, probability of uniform replacement and cost using
{cmd:resolution()}, {cmd:mistake()} and {cmd:cost()}. See DYNAMIC.md for
details.

{title:Example}

{phang2}{cmd:. matrix V = (60,40\40,60)}{p_end}
{phang2}{cmd:. matrix S = (100,100)}{p_end}
{phang2}{cmd:. matrix T = (60,40,40,60\70,30,30,70)}{p_end}
{phang2}{cmd:. matrix P = (.6,.4)}{p_end}
{phang2}{cmd:. matrix Q = (1,0,0,0)}{p_end}
{phang2}{cmd:. igras_dynamic, ival(V) brow(S) bcol(S) tables(T) prob(P) }{...}
{cmd:query(Q)}{p_end}
{phang2}{cmd:. matrix list r(acquisition)}{p_end}

{pstd}
Learning the first cell identifies the table. The expected gain is 8 percentage
points.{p_end}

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

{pstd}{cmd:r(x)} is the decision, {cmd:r(weights)} gives the candidate
weights and {cmd:r(expected_wape)} gives posterior risks. With queries,
{cmd:r(acquisition)} gives the number of outcomes, remaining risk, expected
gain, gain per cost and rank, for one further measurement.
