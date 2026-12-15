{smcl}
{* *! version 1.0.0  15dec2026}{...}
{title:igras_balance — Signed GRAS on a complete seed}

{p 8 12 2}
{cmd:igras_balance} {it:matrix} {ifin}{cmd:,}
{cmd:brow(}{it:vector}{cmd:)} {cmd:bcol(}{it:vector}{cmd:)}
[{cmd:tol:erance(}{it:#}{cmd:)} {cmd:iter:ations(}{it:#}{cmd:)}
{cmd:lower:bound(}{it:numlist}{cmd:)} {cmd:upper:bound(}{it:numlist}{cmd:)}
{cmd:exact:diagonal}]

{pstd}
Stata 16 or later. No estimator is required. Supply a finite rectangular
matrix and a variable or matrix vector per axis, rows first. {cmd:if} and
{cmd:in} select observations for variable controls only. One bound applies
to all cells; otherwise list one per cell, row by row. A dot is unbounded.
Equal finite bounds and the exact zero diagonal are removed from the
controls and restored in the result. Other bounds are checked, never clipped.

{pstd}
Positive entries are multiplied and negative entries divided by a positive
factor solving p*a - n/a = b for the residual target. GRAS preserves free
signs and zeros. A sweep adjusts rows then columns. Before the first sweep
and after each sweep, every row and column gap is tested against
{cmd:tolerance()} (default 1e-10, between 0 and 1); see
{it:Precision} below.
Incompatible totals or support and bound violations fail with
459, missing values with 504, nonconformability with 503, and exhaustion
of {cmd:iterations()} (default 1000) with 430.

{pstd}
An exactly balanced margin has multiplier one. A sole free nonzero cell
receives the residual target directly; two opposite cells at zero net
share one scaled geometric mean. Negative targets use the reciprocal
multiplier so opposite margins round symmetrically. For subnormal cells
or a stalled table, successive singletons may be resolved directly
only if every sign and both sets of margins match exactly.

{pstd}
{it:Precision.} A row or column is accepted when its absolute gap is at
most {cmd:tolerance()} times its scale. The scale is the largest of 1,
the absolute target and the largest absolute free cell of that row or
column; fixed cells do not count. The tolerance is therefore relative to
the size of the cells, not of the total.

{pstd}
A small net total of large cells can be missed completely or have the
opposite sign, even when the supplied table is returned unchanged. With
cells near 1e6 and a target near 0, the gap can reach about 1e-4 at the
default 1e-10 and about 1 at 1e-6. A warning is displayed when a nonzero
target is missed by at least its own size. Check {cmd:r(row_error)} and
{cmd:r(col_error)}, the largest absolute gaps, against the precision you
need in your units, and tighten the tolerance if necessary.

{pstd}
A looser value such as {cmd:tolerance(1e-6)} needs fewer sweeps and suits
tables in which such gaps are immaterial. Tolerances below about 1e-14 may
be unattainable in double precision and end in error 430. Slowly
converging, nearly decomposable tables may need a looser tolerance or more
{cmd:iterations()}. {cmd:r(error)} is the maximum of the individually
scaled gaps; {cmd:r(seed_error)} is the same for the supplied seed, before
fixed values are installed. The command reads the tolerance at double
precision and compares the unrounded gap with the unrounded product of
tolerance and scale, so a reported error can round to the tolerance even
when another sweep is needed.

{phang2}{cmd:. matrix A = (4,-1,3 \ 1,-5,-2)}{p_end}
{phang2}{cmd:. matrix br = (13.75 \ -8.5)}{p_end}
{phang2}{cmd:. matrix bc = (8.5,-5.25,2)}{p_end}
{phang2}{cmd:. igras_balance A, brow(br) bcol(bc) tolerance(1e-12)}{p_end}
{phang2}{cmd:. matrix list r(X)}{p_end}

{pstd}
{cmd:r(X)} is the balanced copy. {cmd:r(info)} contains {cmd:r(converged)}
(1), {cmd:r(iterations)} (completed sweeps, possibly zero),
{cmd:r(seed_error)} (initial maximum scaled gap), {cmd:r(row_error)}
and {cmd:r(col_error)} (final maximum absolute gaps), and {cmd:r(error)}
(final maximum scaled gap).

{pstd}
Temurshoev, Miller and Bouwmeester (2013), {it:A note on the GRAS method}.
{browse "https://doi.org/10.1080/09535314.2012.746645":doi:10.1080/09535314.2012.746645}.
For incomplete tables see {helpb igras}.
