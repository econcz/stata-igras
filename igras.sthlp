{smcl}
{* *! version 1.0.0  15dec2026}{...}
{title:igras — Imputation-Initialized Generalized RAS}

{p 8 12 2}
{cmd:igras} {cmd:full} | {it:block_rows block_cols} {ifin}{cmd:,}
{cmd:brow(}{it:vector}{cmd:)} {cmd:bcol(}{it:vector}{cmd:)}
[{cmd:ival(}{it:varlist}{cmd:)} {cmd:l2} | {cmd:python} | {cmdab:noimp:ute}
{cmd:grastol:erance(}{it:#}{cmd:)} {cmd:grasiter:ations(}{it:#}{cmd:)}
{cmd:get(}{it:stub | namelist}{cmd:)} {cmd:double} {cmd:update} {cmd:replace}
{cmd:force} {cmd:format(}{it:fmt}{cmd:)} {it:tmpinvi_options}]

{p 8 12 2}
{cmd:igras} [{cmd:, reduced(}{it:index}{cmd:)} {cmd:l2} | {cmd:python}]

{title:Method and options}

{pstd}
Requires Stata 16 and {helpb tmpinvi} 2.1.0 with its ordinary dependencies.
Use {cmd:l2} for Mata or {cmd:python} for the general solver.
{cmd:alpha(1)} selects L2 unless Python is requested. {cmd:by:} is allowed.
Use two block dimensions (each at least 3) in place of {cmd:full} to estimate
a reduced model. Replay selects a fitted block without rebalancing
and uses the original backend. An explicit backend must match it.

{pstd}
Stage 1 calls {cmd:tmpinvi} once per sample. A control is a matrix vector
or a variable in the estimation sample. A missing prior is unknown.
Known cells are soft least-squares observations, not fixed values. The
{cmd:preestimation()} hook precedes evaluation of {cmd:ilowerbound()} and
{cmd:iupperbound()} string scalars. {cmd:postestimation()} and {cmd:loop}
refer to the original solver fit. See {help tmpinvi} for solver options.

{pstd}
Stage 2 applies {helpb igras_balance} once to the complete fitted table.
GRAS tolerance (default 1e-10) and maximum sweeps (default 1000) are
independent of the solver's {cmd:tolerance()} and {cmd:iterationlimit()}.
The supplied GRAS tolerance is read at double precision. It is relative
to the largest of 1, the target and the free cells of each row or column,
so a small net total of large cells can be missed. See {it:Precision} in
{helpb igras_balance}.
Equal finite bounds and {cmd:exactdiagonal} are hard restrictions.
Missing or replaced estimates, grouped controls, {cmd:slackvars()},
{cmd:z()} and {cmd:symmetric} are incompatible with this operation.

{pstd}
{cmd:noimpute} skips stage 1 and balances the table in {cmd:ival()} itself
(pure GRAS); {cmd:tmpinvi} is then not needed. The table must be complete,
and its zeros are structural. Bounds, {cmd:exactdiagonal}, the GRAS controls,
{cmd:get()} and {cmd:by:} still apply. Block dimensions, {cmd:i()}, {cmd:j()},
{cmd:update}, hooks and all solver options are errors; {cmd:replace}
overwrites existing export variables. {helpb igras_balance} does the same for a matrix.

{pstd}
{cmd:get(y)} exports the balanced columns to y1, y2, ... after success.
Use {cmd:double} for full precision. {cmd:update} fills only missing cells
of existing variables, so observed values may break the margins of the
export. {cmd:replace} overwrites the selected observations. Neither
changes the balanced table in {cmd:e(X)}.
If a new estimation fails, the command clears {cmd:e()} so a previous
result or an intermediate fit cannot be mistaken for the requested table.

{title:Example}

{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. input double(p1 p2 p3)}{p_end}
{phang2}{cmd:2.59 -2.53 3.59}{p_end}
{phang2}{cmd:. -4.91 .}{p_end}
{phang2}{cmd:end}{p_end}
{phang2}{cmd:. matrix br = (8.9 \ -6.2)}{p_end}
{phang2}{cmd:. matrix bc = (5.4,-6,3.3)}{p_end}
{phang2}{cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) grastol(1e-12) get(y) double}{p_end}
{phang2}{cmd:. matrix list e(X_seed)}{p_end}
{phang2}{cmd:. matrix list e(X)}{p_end}

{pstd}
The two missing estimates are 1.1 and -2 before balancing, 1 and -2.2
afterwards. Accounting balance does not establish predictive accuracy.

{title:Stored results}

{pstd}
{cmd:e(X_seed)} is the original fit, {cmd:e(X)} the balanced matrix.
{cmd:e(seed_cmd)} identifies the backend ({cmd:none} after {cmd:noimpute},
when {cmd:e(X_seed)} is the supplied table and the stage 1 results are absent). {cmd:e(x)}, {cmd:e(replaced)},
{cmd:e(sweeps)}, {cmd:e(converged)}, {cmd:e(check_change)} and
{cmd:e(check_residual)} describe stage 1. {cmd:e(sample)} marks its sample.
{cmd:e(gras_info)} contains the six scalars {cmd:e(gras_converged)},
{cmd:e(gras_iterations)}, {cmd:e(gras_seed_error)}, {cmd:e(gras_row_error)},
{cmd:e(gras_col_error)} and {cmd:e(gras_error)}; see {help igras_balance}.
