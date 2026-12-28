{smcl}
{* *! version 2.2.0  29dec2026}{...}
{title:Title}

{pstd}{bf:igras_reduced} {hline 2} Complete and balance a table in blocks

{title:Syntax}

{p 8 12 2}{cmd:igras_reduced, ival(}{it:matrix}{cmd:) brow(}{it:vector}{cmd:) bcol(}{it:vector}{cmd:)}
{cmd:reduced(}{it:vector}{cmd:)} [{cmd:arow()} {cmd:acol()} {cmd:zerodiagonal(1)}]

{pstd}Supply matrix names. Use missing values for unobserved earlier cells.
The two entries in {cmd:reduced()} count rows and columns per block, including
margin strips. Each must be an integer of at least three. Supply both older
totals or let completion use current margins. {cmd:zerodiagonal(1)} fixes
diagonal cells at zero. Both stages enforce whole-table checks and repeat
the calculation with shifted block boundaries.

{title:Stored results}

{pstd}{cmd:r(x_seed)} gives the completed table, {cmd:r(x)} the prediction.
{cmd:r(reduction)} gives both requested sizes, block counts, scaled residuals
and changes in the two tables under the second layout. See BAYES.md for details.

{title:Also see}

{pstd}{help igras}, {help igras_bayes}
