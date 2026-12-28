{smcl}
{* *! version 2.2.0  29dec2026}{...}
{title:Title}

{pstd}{bf:igras_bayes} {hline 2} Balanced estimation under posterior expected WAPE

{title:Syntax}

{p 8 12 2}{cmd:igras_bayes, ival(}{it:matrix}{cmd:) brow(}{it:vector}{cmd:) bcol(}{it:vector}{cmd:)}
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
{cmd:brow()} and {cmd:bcol()}. Supply older margins together. In {cmd:history()},
{cmd:tables()}, {cmd:directions()} and {cmd:sub()} each row represents a whole
table or a zero-one mask, with cells in row order. Omitted or zero standard
errors make observations exact. Give limits as lower and upper columns in
{cmd:bounds()}. {cmd:zerodiagonal(1)} fixes the diagonal at zero.

{pstd}Use {cmd:tables()}, {cmd:prob()} and {cmd:changed()} together for a finite
prior. Otherwise the normal model uses {cmd:mean()} and {cmd:sd()}, or
{cmd:directions()} for joint shocks in place of {cmd:sd()}. Under change,
{cmd:shift()} changes the mean and {cmd:inflation()} multiplies the SD.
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

{title:Stored results}

{pstd}{cmd:r(x)} holds the decision. {cmd:r(mean)}, {cmd:r(sd)}, {cmd:r(lower)}
and {cmd:r(upper)} summarize marginal posteriors at {cmd:level()} (default
0.95). {cmd:r(expected_wape)} gives the model risks of the decision and mean
in percent. {cmd:r(totals)} summarizes the sums. Where applicable,
{cmd:r(sources)} and {cmd:r(scenarios)} give posterior probabilities.
{cmd:r(approximate)} marks numerical approximations.

{title:Also see}

{pstd}{help igras}, {help igras_reduced}
