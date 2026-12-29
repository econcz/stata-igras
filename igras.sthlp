{smcl}
{* *! version 2.3.0  29dec2026}{...}
{viewerjumpto "Syntax" "igras##syntax"}{...}
{viewerjumpto "Description" "igras##description"}{...}
{viewerjumpto "Methods" "igras##methods"}{...}
{viewerjumpto "Uncertain totals and standard errors" "igras##uncertain"}{...}
{viewerjumpto "Monte Carlo comparison" "igras##montecarlo"}{...}
{viewerjumpto "Postestimation" "igras##postestimation"}{...}
{viewerjumpto "Remarks" "igras##remarks"}{...}
{viewerjumpto "Examples" "igras##examples"}{...}
{viewerjumpto "Stored results" "igras##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "igras##warnings"}{...}
{viewerjumpto "Limitations" "igras##limitations"}{...}
{viewerjumpto "Certification" "igras##certification"}{...}
{viewerjumpto "What's new" "igras##whatsnew"}{...}
{viewerjumpto "References" "igras##references"}{...}

{title:Title}
{phang}
{cmd:igras} {hline 2} Imputation-Initialized Generalized RAS (iGRAS): the
missing cells of a table are estimated by {helpb tmpinvi} and the whole
table is then balanced to its row and column totals by generalized RAS
(GRAS), keeping its zeros and the signs of its cells

{title:Requirements}

{phang}
Stata 16 or later.

{phang}
{helpb tmpinvi} (version {bf:2.1.0} or later) for the imputation, with
{helpb tmpinvl2} (Mata, {it:α} = 1) or {helpb tmpinv} (Python) as the
backend. Not needed with {cmd:noimpute}, which only balances, and with the
options of version 2.0 if the older table is complete or is completed from
earlier tables.

{phang}
{helpb igras_balance} (part of this package): the GRAS stage, which can
also be used on its own for a matrix.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:igras}
{c -(}{bf:full} | {it:block_rows block_cols}{c )-}
{ifin}{cmd:,}
{opt brow(vector)} {opt bcol(vector)}
[{it:options}]

{p 8 17 2}
{cmdab:igras}
{space 4}(replay of the balanced table)

{p 8 17 2}
{cmdab:igras}{cmd:,}
{opt first:stage} [{opth red:uced(#)} {opt l2} | {opt py:thon}]
{space 4}(replay of the first stage)

{p 8 17 2}
{cmdab:igras}{cmd:,}
{opt first:stage(name)}
{space 4}(store the first stage)

{p 8 17 2}
{cmd:estat} {cmdab:bal:ance}
[{cmd:,} {opt noli:st} {opth for:mat(%fmt)}]

{p 8 17 2}
{cmd:estat} {cmdab:ch:ange}
[{cmd:,} {opt li:st} {opth for:mat(%fmt)}]

{p 8 17 2}
{cmd:estat} {it:subcommand}
[{cmd:,} {it:options}]
{space 4}(postestimation of {helpb tmpinvi})

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Problem definition}
{synopt :{bf:full} | {it:# #}}Model of the first stage: {bf:full}
        {hline 1} the full model (default); {it:# #} {hline 1} a reduced
        model of {helpb tmpinvi} with the given block dimensions (each at
        least 3).{p_end}
{synopt :{opt brow(vector)}}Row totals: a column vector (matrix) or a
        variable in the estimation sample (required).{p_end}
{synopt :{opt bcol(vector)}}Column totals: a row vector (matrix) or a
        variable (required). Exact totals must have the same grand total;
        totals with standard errors may disagree.{p_end}
{synopt :{opth ival(varlist)}}Prior table, one variable per column and one
        observation per row; a missing value is an unknown cell, not a
        structural zero. Known cells are soft observations in the first
        stage. With the options of version 2.0 it is the table of the older
        year.{p_end}

{syntab:Stage 1 (imputation)}
{synopt :{opt l2}}Call {helpb tmpinvl2} (Mata, {it:α} = 1).{p_end}
{synopt :{opt py:thon}}Call {helpb tmpinv} (Python) regardless of
        {cmd:alpha()}. {cmd:alpha(1)} selects L2 unless {cmd:python} is
        specified.{p_end}
{synopt :{opt first:stage(name)}}Store the estimates of {helpb tmpinvi}
        under a new name of at most 27 characters before posting the
        balanced table. Leave {cmd:_est_}{it:name} free. Requires an
        imputation. May not be combined with {cmd:by:}. The same can be
        done after the fit; see {ul:{bf:Postestimation}}.{p_end}
{synopt :{it:tmpinvi_options}}Other options of {helpb tmpinvi} (e.g.
        {cmd:r()}, {cmd:alpha()}, {cmd:preestimation()},
        {cmd:postestimation()}, {cmd:ilowerbound()}, {cmd:iupperbound()},
        {cmd:loop}), passed unchanged to its single call. {cmd:i()} and
        {cmd:j()} other than 1, {cmd:slackvars()}, {cmd:z()} and
        {cmd:symmetric} are not allowed.{p_end}
{synopt :{opt noimp:ute}}Skip the first stage and balance the complete
        table in {cmd:ival()} itself (pure GRAS); {helpb tmpinvi} is then
        not needed.{p_end}

{syntab:Stage 2 (GRAS)}
{synopt :{opt grastol:erance(#)}}Relative stopping tolerance of GRAS in
        (0, 1); default {bf:1e-10}. See {it:Precision} in
        {ul:{bf:Methods}}.{p_end}
{synopt :{opt grasiter:ations(#)}}Maximum number of GRAS sweeps; default
        {bf:1000}.{p_end}
{synopt :{opt lower:bound(numlist)}}Lower bounds: one for all cells or one
        per cell, row by row; a dot is unbounded. Passed to the first stage
        and checked after balancing; with the options of version 2.0 imposed
        on the new table.{p_end}
{synopt :{opt upper:bound(numlist)}}Upper bounds, as {cmd:lowerbound()}.
        Equal finite bounds fix a cell in both stages.{p_end}
{synopt :{opt exact:diagonal}}Fix the diagonal at zero in both
        stages.{p_end}

{syntab:Uncertain totals, subtotals and earlier tables (version 2.0)}
{synopt :{opt arow(vector)} {opt acol(vector)}}Row and column totals of the
        older table in {cmd:ival()}. Give them if {cmd:ival()} has missing
        cells and {cmd:history()} is given: without them the cells are filled
        in as in version 1.0 and the earlier tables are not used. A complete
        {cmd:ival()} has its own totals.{p_end}
{synopt :{opt serow(vector)} {opt secol(vector)}}Standard errors of the new
        totals, in the units of the table; one number for all is enough. 0
        or no option means exact.{p_end}
{synopt :{opt bsub(vector)}}Subtotals: known sums of some cells of the new
        table.{p_end}
{synopt :{opt sesub(vector)}}Standard errors of the subtotals; one number for
        all is enough. 0 or no option means exact.{p_end}
{synopt :{opt sub(matrix)}}Cells of each subtotal: one row per subtotal and
        one column per cell (row by row, as in {cmd:lowerbound()}), with 1
        for the cells that belong to it and 0 for the others.{p_end}
{synopt :{opt hist:ory(matrices)}}Earlier complete tables with the same rows
        and columns, oldest first and equally spaced in time; the last one
        is one step before {cmd:ival()}. The last three are used.{p_end}
{synopt :{opt report:s(huber | gls | bounded)}}Weights of the subtotals with
        standard errors. With {cmd:huber} (default) a subtotal that is far
        from the rest of the information loses weight; with {cmd:gls} the
        stated standard errors are taken literally; {cmd:bounded} (version
        2.1) also limits the pull of very precise subtotals.{p_end}
{synopt :{opt confl:ict(error | rescale)}}What to do if all totals are exact
        but their two sums differ: stop with an error (default), or move
        both sums to their mean.{p_end}
{synopt :{opt lev:el(#)}}Level of the intervals in percent, between 0 and
        100; default {cmd:level(95)} or as set by {helpb set level}.{p_end}
{synopt :{opt doubt} or {opt doubt(# [#])}}The standard errors also cover the
        doubt whether a subtotal or the updated table is wrong where the two
        are far apart (version 2.1); the table does not change. {cmd:doubt}
        alone sets the prior probabilities of a wrong report and of a wrong
        sum of the table to .02 and .02. Two numbers from 0 to 0.5 replace
        them, one number replaces both; 0 means that this figure is never
        wrong.{p_end}
{synopt :}In {cmd:arow()} to {cmd:sesub()} a {it:vector} is a matrix, a
        variable in the estimation sample or the numbers themselves, for
        example {cmd:serow(4 3 1)}. These options start the four steps of
        {ul:{bf:Uncertain totals, subtotals and}}
        {ul:{bf:standard errors}}.{p_end}

{syntab:Output}
{synopt :{opt get(stub | namelist)}}Export the balanced columns to new
        variables {it:stub}1, {it:stub}2, ... (or one name per column)
        after success.{p_end}
{synopt :{opt double}}Store the exported variables as {cmd:double}.{p_end}
{synopt :{opt up:date}}Fill only the missing cells of existing
        variables; the observed values may then break the totals of the
        export.{p_end}
{synopt :{opt replace}}Overwrite the selected observations of existing
        variables.{p_end}
{synopt :{opt force}}Allow nonconformable matrices. Requires
        {cmd:get()}.{p_end}
{synopt :{opth for:mat(%fmt)}}Numeric {help format:{it:format}} of new
        variables. Requires {cmd:get()}.{p_end}
{synoptline}

{marker weight}{...}
{p 4 6 2}
{cmd:by} is allowed; {cmd:weight}s are not allowed.
{p_end}
{p 4 6 2}
See {ul:{bf:Postestimation}} for features available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:igras} completes and balances tables with known row and column
totals, such as input-output tables, supply and use tables, social
accounting matrices and transaction matrices. It works in two stages:
{helpb tmpinvi} first estimates the missing cells of a table (the
{it:seed}), and the generalized RAS method (GRAS) of Temurshoev, Miller and
Bouwmeester (2013) then rescales the whole seed so that it meets the totals
exactly within a tolerance, keeping its zeros and the signs of its cells.
Version 2.3.0 implements the methodology of version 2.3.0 of the Python
package {bf:pyigras}.

{pstd}
Version 2.0 also works with uncertain data. The new totals may have standard
errors and may disagree, sums of some cells ({it:subtotals}) may be known, and
tables of earlier years show how much such tables change. iGRAS reconciles this
information, updates the table and, if earlier tables are given, returns a
standard error and an interval for every cell, total and subtotal (see
{ul:{bf:Uncertain totals, subtotals and}} {ul:{bf:standard errors}}). Version
2.1 adds the option {cmd:doubt} for subtotals that may be wrong. Calls written
for version 1.0 return the same tables as before, up to rounding.

{pstd}
{bf:In plain terms.} You have a table whose row and column totals are
known, but some cells are missing or out of date.

{p 8 11 2}
1. {bf:Stage 1 (imputation)} guesses the missing cells from the totals and
the cells you know: TMPinvi finds the table that comes closest to the
totals and to your known cells at the same time. The result, the seed
{cmd:e(X_seed)}, is complete, but its totals are usually not exactly
right.{p_end}
{p 8 11 2}
2. {bf:Stage 2 (GRAS)} makes the totals exact. It goes through the rows one
by one and stretches or shrinks each row so that it adds up to its total:
the positive cells are multiplied by one factor and the negative cells are
divided by the same factor. Then it does the same for the columns. Fixing
the columns spoils the rows a little, so it repeats rows and columns (one
round is a {it:sweep}) until every row and column is within the tolerance.
The result is {cmd:e(X)}.{p_end}

{pstd}
Three properties matter most in practice:

{phang2}{c -} {bf:The pattern of the seed is preserved.} GRAS only rescales
cells: an empty cell stays empty, and no cell changes its sign. Large cells
absorb larger changes than small ones.{p_end}
{phang2}{c -} {bf:Every cell moves in proportion.} The balanced table is a
row factor times a column factor times the seed cell (divided by them for
negative cells), so the relative structure within each row and column is
kept as far as the totals allow.{p_end}
{phang2}{c -} {bf:The totals are met, the seed is not reproduced.} If the
seed and the totals disagree a lot, the balanced cells may be far from the
seed; GRAS does not say which of them is right.{p_end}

{pstd}
{bf:An example.} Take the observed cells (2.59, -2.53, 3.59) in row 1 and
(., -4.91, .) in row 2, row totals (8.9, -6.2) and column totals (5.4, -6,
3.3). The TMPinvi seed with {cmd:r(1)} is (4, -1.21, 5 \ 1.1, -5, -2): it
fills the two unknown cells, but row 1 adds up to 7.79 instead of 8.9. GRAS
returns (4.4, -1, 5.5 \ 1, -5, -2.2), which meets every total. Row 1, for
instance, has the positive mass 9 and the negative mass 1.21: its factor
{it:z} solves 9{it:z} - 1.21/{it:z} = 8.9, and the column sweeps that
follow refine the factors until all totals hold.

{marker methods}{...}
{title:Methods}

{pstd}
{bf:The two stages.} Stage 1 calls {helpb tmpinvi} exactly once per sample,
with the totals, the prior {cmd:ival()} and all solver options passed
through unchanged. Its fitted table becomes {cmd:e(X_seed)}, with values of
at most 1e-12 times the largest cell set to zero: they are rounding noise,
and their sign could otherwise decide whether a call is solved. A known cell
that is itself that small is kept. The stage 1 results of {helpb tmpinvi}
remain in {cmd:e()}. Stage 2 applies
{helpb igras_balance} once to the whole fitted table, observed and imputed
cells alike. The {cmd:preestimation()} hook precedes the evaluation of the
{cmd:ilowerbound()} and {cmd:iupperbound()} string scalars;
{cmd:postestimation()} and {cmd:loop} refer to the solver fit.

{pstd}
{bf:Notation.} Let {bf:A} = ({it:a_ij}) be the {it:m} × {it:n} seed,
{bf:u} the row totals and {bf:v} the column totals, with sum({bf:u}) =
sum({bf:v}). A cell is {it:fixed} if its lower and upper bounds coincide,
{it:l_ij} = {it:h_ij} = {it:c_ij} ({cmd:exactdiagonal} sets {it:c_ii} = 0);
the other cells form the free set {it:F}. The free cells are split into
{it:p_ij} = max({it:a_ij}, 0) and {it:n_ij} = max(-{it:a_ij}, 0), and the
residual targets are {it:u~_i} = {it:u_i} - (sum of the fixed cells of row
{it:i}) and {it:v~_j} likewise.

{pstd}
{bf:Problem.} GRAS (Temurshoev, Miller and Bouwmeester 2013) seeks row
multipliers {it:r_i} > 0 and column multipliers {it:s_j} > 0 such that

{p 8 8 2}
{it:x_ij} = {it:r_i} {it:s_j} {it:p_ij} - {it:n_ij} / ({it:r_i} {it:s_j})
for ({it:i},{it:j}) in {it:F}, and {it:x_ij} = {it:c_ij} otherwise,

{pstd}
meets every row total {it:u_i} and every column total {it:v_j}. The
solution minimizes the information loss sum |{it:a_ij}| {it:z_ij}
ln({it:z_ij}/e) over the ratios {it:z_ij} = {it:x_ij}/{it:a_ij} subject to
the totals; hence {it:x_ij} = 0 whenever {it:a_ij} = 0, and every free cell
keeps its sign.

{pstd}
{bf:Algorithm.} Each sweep consists of a row step and a column step. In the
row step, with {it:P_i} and {it:N_i} the sums of {it:p_ij} and {it:n_ij} in
row {it:i}, the factor {it:rho_i} > 0 is the positive root of {it:P_i}
{it:rho} - {it:N_i}/{it:rho} = {it:u~_i},

{p 8 8 2}
{it:rho_i} = ({it:u~_i} + sqrt({it:u~_i}^2 + 4 {it:P_i} {it:N_i})) /
(2 {it:P_i}) if {it:P_i} > 0, and {it:rho_i} = -{it:N_i}/{it:u~_i} if
{it:P_i} = 0,

{pstd}
and the cells are updated as {it:p_ij} <- {it:rho_i} {it:p_ij} and
{it:n_ij} <- {it:n_ij}/{it:rho_i}. The column step is the same with the
column sums, the targets {it:v~_j} and factors {it:sigma_j}. A row or column
is feasible only if its free cells can reach the residual target with their
signs ({it:u~_i} > 0 requires {it:P_i} > 0, {it:u~_i} < 0 requires {it:N_i}
> 0, and a line without free nonzero cells requires a zero residual
target); otherwise the problem is rejected before the first sweep.

{pstd}
{bf:Stopping rule.} For each row, the gap is {it:e_i} = |sum_j {it:x_ij} -
{it:u_i}| and the scale {it:w_i} = max(1, |{it:u_i}|, max over free cells
|{it:x_ij}|), and likewise for each column. The iterate is accepted when
{it:e} <= {it:tau} {it:w} for every row and column, {it:tau} being the
tolerance. The test is made on the seed (sweep 0) and after every completed
sweep, in unrounded double precision; the reported error is max {it:e}/{it:w},
and a run that has not met the test after the sweep limit is an error. The
returned table therefore satisfies the totals within {it:tau} {it:w}, not
exactly.

{pstd}
{bf:Precision.} The test is made at the start (sweep 0) and after every
completed sweep, on unrounded values. A row or column is accepted when its
absolute gap is at most {cmd:grastolerance()} times its scale: the largest
of 1, the absolute target and the largest absolute free cell of that row or
column (fixed cells do not count). The tolerance is therefore relative to
the size of the data. {bf:A small net total of large cells can be missed}
{bf:completely or have the opposite sign}, even when the supplied table is
returned unchanged: with cells near 1e6 and a target near 0, the gap can
reach about 1e-4 at the default 1e-10 and about 1 at 1e-6. A warning is
displayed when a nonzero target is missed by at least its own size. Check
{cmd:e(gras_row_error)} and {cmd:e(gras_col_error)} against the precision
you need. A looser tolerance such as {cmd:grastolerance(1e-6)} needs fewer
sweeps; tolerances below about 1e-14 may be unattainable in double
precision. The tolerance is read at double precision; GRAS tolerance and
sweeps are independent of the solver's {cmd:tolerance()} and
{cmd:iterationlimit()}.

{pstd}
{bf:Relation to RAS and iterative proportional fitting.} For a nonnegative
seed, GRAS reduces to the classical RAS method of input-output analysis
(Stone 1961; Bacharach 1970), which is the same algorithm as iterative
proportional fitting (IPF) in statistics (Deming and Stephan 1940). The
solution is then the biproportional table diag({bf:r}) {bf:A} diag({bf:s}): it
minimizes the Kullback-Leibler divergence from the seed subject to the totals
and preserves every cross-product (odds) ratio of the seed. This solution is
unique, and the iteration reaches it if and only if the grand totals agree and
no block of zero cells makes the totals unattainable (Bacharach 1965).
Classical RAS fails for tables with negative entries, such as changes in
inventories, net taxes on products, subsidies and the balancing items of social
accounting matrices; Junius and Oosterhaven (2003) generalized it by treating
the positive and negative parts separately, and Temurshoev, Miller and
Bouwmeester (2013) gave the closed-form multipliers used here.
{cmd:igras} adds a first stage: classical RAS and GRAS need a complete seed,
whereas {cmd:igras} estimates the missing cells by TMPinvi from the totals
and the observed cells before balancing.

{pstd}
{bf:Applications.} Typical uses are the updating of input-output tables and
social accounting matrices to the totals of a later year (pure GRAS with the
base-year table as the seed); the completion of partially observed supply
and use tables, regional tables and bilateral trade matrices; the
regionalization or disaggregation of a national table; and the adjustment of
contingency tables to known marginal distributions (raking). Pure GRAS is
appropriate when a complete and trusted seed is available and only the
totals have changed; the imputation stage is appropriate when cells are
missing. In either case the balanced table reproduces the totals; its
quality depends on the quality of the seed.

{pstd}
{bf:Zeros, signs, fixed cells and bounds.} A zero cell of the seed stays
zero, and free cells keep their signs. Equal finite bounds and
{cmd:exactdiagonal} fix cells in both stages; other bounds are checked on
the balanced table, not imposed. With the options of version 2.0 they are
imposed in step 4 (see below). See {helpb igras_balance} for the rounding
safeguards.

{pstd}
{bf:Pure GRAS.} With {cmd:noimpute} the complete table in {cmd:ival()} is
balanced directly; its zeros are structural. Bounds, {cmd:exactdiagonal},
the GRAS controls, {cmd:get()} and {cmd:by:} still apply. Block dimensions,
{cmd:i()}, {cmd:j()}, {cmd:update}, hooks and solver options are errors;
{cmd:replace} overwrites existing export variables.

{pstd}
{bf:Export.} {cmd:get()} writes the balanced columns after success;
{cmd:update} fills only missing cells of existing variables (observed
values may break the totals of the export); {cmd:replace} overwrites the
selected observations. Neither changes {cmd:e(X)}. If a new estimation
fails, {cmd:e()} is cleared so that neither a previous result nor an
intermediate fit can be mistaken for the requested table.

{marker uncertain}{...}
{title:Uncertain totals, subtotals and standard errors (version 2.0)}

{pstd}
This section describes the additions of versions 2.0 and 2.1. They start only
if one of the options {cmd:arow()}, {cmd:acol()}, {cmd:serow()}, {cmd:secol()},
{cmd:bsub()}, {cmd:sesub()}, {cmd:sub()} or {cmd:history()} is given, or with
{cmd:conflict(rescale)}; {cmd:reports()}, {cmd:level()} and {cmd:doubt} alone
do not start them. All other calls run the code of version 1.0 and return the
same tables up to rounding.

{pstd}
{ul:{bf:What is new in plain terms}}

{phang2}{c -} You have a table of an older year and want the table of a new
year. The new row and column totals are themselves estimates: they contain
errors, and the two sets of totals may not even have the same sum. You may also
know the sum of a few cells (a {it:subtotal}), for example from a survey, and
you may have tables of the years before.{p_end}
{phang2}{c -} Version 1.0 needs exact totals. Version 2.0 takes totals and
subtotals with their standard errors and finds one table that takes all of them
into account: a figure with a small standard error counts for more than a
figure with a large one.{p_end}
{phang2}{c -} It works in four steps: it completes the older table, reconciles
the new totals, updates the table by GRAS and combines the result with the
subtotals.{p_end}
{phang2}{c -} A subtotal that is far from all other information loses weight,
so that a wrong figure does less harm.{p_end}
{phang2}{c -} If a subtotal and the updated table are far apart, the numbers
alone cannot show which of the two is wrong. The option {cmd:doubt} (version
2.1) then makes the standard errors larger and returns the probabilities of
both explanations.{p_end}
{phang2}{c -} The earlier tables show how much such tables change from one year
to the next. With them, each cell, total and subtotal gets a standard error and
an interval.{p_end}
{phang2}{c -} Use the new options if your totals are uncertain or disagree, if
you know subtotals, or if you want to know how uncertain the cells are. If your
totals are exact and you know nothing else, leave them out.{p_end}

{pstd}
Example 9 in {ul:{bf:Examples}} shows all of this for a small table.

{pstd}
{ul:{bf:The four steps}}

{pstd}
{bf:Notation.} Tables are written as vectors of their cells, row by row: {bf:a}
is the older table ({cmd:ival()}) and {bf:x} the unknown new one. The matrix
{bf:B} adds up the cells to the row and column totals, the matrix {bf:L}
({cmd:sub()}) adds them up to the subtotals. A cell with a negative older value
enters with its absolute value and with the opposite sign in {bf:B} and {bf:L};
a zero cell stays zero and takes no part. ' is the transpose, ^+ the
pseudoinverse, diag(.) a diagonal matrix and |.| the absolute value of each
cell. The symbols are independent of those in {ul:{bf:Methods}}.

{pstd}
{bf:Step 1: complete the older table.} If cells of the older table are missing,
they are estimated first, so that the table meets its own totals ({cmd:arow()},
{cmd:acol()}). GRAS updates the last earlier table to these totals; its cells
are the start values {it:q_e}. The estimates of the missing cells minimize
sum_e ({it:z_e} - {it:q_e})^2 / |{it:q_e}| subject to the older totals, while
the known cells and the signs of the last earlier table are kept. A missing
cell that is alone in its row or column follows directly from the total.
Without earlier tables or without older totals, TMPinvi fills in the missing
cells as in version 1.0. The result is the complete older table {bf:z}
({cmd:e(X_seed)}).

{pstd}
{bf:Step 2: reconcile the new totals.} {bf:b} holds the reported totals
({cmd:brow()}, then {cmd:bcol()}), {it:s_k} is the standard error of total
{it:k} ({cmd:serow()}, {cmd:secol()}; 0 means exact) and {bf:S} =
diag({it:s_k}^2).

{phang2}{c -} {it:Check.} {it:d} is the sum of the row totals minus the sum of
the column totals. If {it:d}^2 / sum_k {it:s_k}^2 is larger than 3.84 (=
1.96^2), the stated errors are too small for this gap. All {it:s_k}^2 are then
multiplied by this ratio ({cmd:e(rec_factor)}), and a note says so.{p_end}
{phang2}{c -} {it:What the last two tables show.} {it:tau_1}^2 and {it:tau_2}^2
are the variances of the logarithmic growth of the row totals and of the column
totals from the last earlier table to the older one, weighted by size
({cmd:e(rec_tau_row)} and {cmd:e(rec_tau_col)} hold {it:tau_1} and {it:tau_2});
only totals that are positive in both years count. {it:phi} = sum_e ({it:a_e} -
{it:f_e})^2 / sum_e |{it:f_e}| ({cmd:e(rec_phi)}) is the size of the update
errors: {bf:f} is the GRAS update of the last earlier table to the older
totals, and the sums run over the known cells.{p_end}
{phang2}{c -} {it:Estimate.} {bf:w} is |{bf:z}| scaled to the mean of the two
new grand totals, {bf:m} = {bf:B} {bf:w}, {bf:H} = {bf:B} diag({bf:w}) {bf:B}',
{bf:T} is the diagonal matrix with {it:tau_1}^2 for rows and {it:tau_2}^2 for
columns, {bf:V_0} = {bf:H} {bf:T} {bf:H} + {it:phi} {bf:H} and {bf:Q} =
({bf:V_0} + {bf:S})^+. The common growth {it:g} and the reconciled totals
{bf:b^} are{p_end}

{p 12 12 2}
{it:g} = {bf:m}' {bf:Q} {bf:b} / ({bf:m}' {bf:Q} {bf:m}), {bf:b^} = {it:g}
{bf:m} + {bf:V_0} {bf:Q} ({bf:b} - {it:g} {bf:m}).

{p 12 12 2}
In words: the new totals are expected to be the older ones times a common
growth factor, with deviations as large as those seen before. The estimate lies
between this expectation and the reported totals; the smaller the standard
error of a total, the closer it stays to its reported value.

{phang2}{c -} {it:Special cases.} Exact totals that agree are not changed.
Exact totals that disagree are an error, unless {cmd:conflict(rescale)} moves
both grand totals to their mean. Without earlier tables nothing is known about
growth ({it:tau} goes to infinity): the estimate then only closes the gap and
spreads it over the totals in proportion to their variances.{p_end}

{pstd}
{bf:Step 3: update the table.} {bf:y} = GRAS({bf:z}, {bf:b^}), with the
balancing algorithm and the safeguards of version 1.0. Without subtotals and
violated bounds this is the result.

{pstd}
{bf:Step 4: combine the table with the} {bf:subtotals.} {bf:c} holds the
reported subtotals ({cmd:bsub()}), {it:u_m} is the standard error of subtotal
{it:m} ({cmd:sesub()}) and {bf:U} = diag({it:u_m}^2). {bf:V} is the covariance
matrix of the errors of {bf:y}, if a cell of size |{it:y_e}| changes with the
variance {it:phi} |{it:y_e}|, the totals have the errors of step 2 and GRAS is
replaced by its linear approximation. The final table is

{p 8 8 2}
{bf:x} = {bf:y} + {bf:K} ({bf:c} - {bf:L} {bf:y}), {bf:K} = {bf:V} {bf:L}'
({bf:L} {bf:V} {bf:L}' + {bf:U})^+.

{phang2}{c -} {it:Limits.} Every cell keeps its sign: |{it:x_e}| >= 1e-4
|{it:y_e}|. Bounds given by the user are further limits. They are imposed here,
while version 1.0 only checks them. If a limit is violated, the result is the
closest table within all limits, with distances measured by the covariance
matrix.{p_end}
{phang2}{c -} {cmd:reports(huber)} (default). {it:e_m} = {it:c_m} - ({bf:L}
{bf:x})_m is the distance of subtotal {it:m} from the final table. Its variance
{it:u_m}^2 is replaced by {it:u_m}^2 max(1, |{it:e_m}| / (1.345 {it:u_m})), the
weights of Huber (1964). A subtotal within 1.345 standard errors counts as
stated; one that is farther away loses weight, and its pull on the table no
longer grows with the distance. The errors of the subtotals must be
independent. Exact subtotals are met exactly.{p_end}
{phang2}{c -} {cmd:reports(gls)}. The stated standard errors are taken
literally (generalized least squares).{p_end}
{phang2}{c -} {cmd:reports(bounded)} (version 2.1). As with
{cmd:reports(huber)}, but a subtotal that is more precise than the updated
table has a smaller constant than 1.345: {it:k_m} = min(1.345, 1.96 {it:u_m}
sqrt({it:p_m})), where {it:p_m} is its diagonal element of {bf:P} = ({bf:L}
{bf:V} {bf:L}' + {bf:U})^+. The pull of a single subtotal then grows only up to
a distance of 1.96 joint standard errors of the report and the updated table.
This limits the harm of a wrong figure with a very small standard error; a
right one that shows a real change of the cells loses weight in the same
way.{p_end}
{phang2}{c -} {it:Subtotals that do not fit.} If {bf:d}' {bf:P} {bf:d} is
larger than 3.84 {it:r}, with {bf:d} = {bf:c} - {bf:L} {bf:y} and {it:r}
independent subtotals, the subtotals contradict the updated table more than all
standard errors allow. A note then names the subtotal with the largest distance
in standard errors, given all other subtotals. It cannot tell whether a
subtotal or a total is wrong, whether standard errors are too small, or whether
the cells have really changed.{p_end}

{pstd}
{ul:{bf:Standard errors and intervals}}

{phang2}{c -} {bf:Variance of a cell.} The error of an updated cell of size
|{it:y}| has the variance {it:a} |{it:y}| + {it:b} |{it:y}|^2: large cells have
larger errors, but smaller ones relative to their size. One pair {it:a}, {it:b}
>= 0 holds for all cells. It is fitted to up to three earlier updates: each
known table is updated from the one before by GRAS with its true totals and
compared with the truth.{p_end}
{phang2}{c -} {bf:Sources of error.} The variance of an estimate contains the
error of this update, the error of the cells completed in step 1, and the
errors of the totals and of the common growth. The subtotals then reduce it by
the formulas of step 4.{p_end}
{phang2}{c -} {bf:Intervals.} {cmd:e(lower)} and {cmd:e(upper)} are the
estimate +/- 1.96 standard errors for {cmd:level(95)}. The interval of a cell
ends at zero or at a bound if it would cross it, because the sign of the cell
is known. The intervals of totals and subtotals are not cut.{p_end}
{phang2}{c -} {bf:No standard error.} A cell held at a limit has none
({cmd:.}). Without earlier tables, or if no earlier update can be judged, there
are no standard errors at all; with fewer than three earlier updates a note
says so. Structural zeros, fixed cells, exact totals and all cells and sums
that exact figures determine have the standard error 0.{p_end}
{phang2}{c -} {bf:Two variance laws.} Step 4 takes its weights from {it:phi}
|{it:y}|, the standard errors use {it:a} |{it:y}| + {it:b} |{it:y}|^2. More
information never increases a standard error under {cmd:reports(gls)} if both
laws agree; otherwise small increases are possible. With {cmd:doubt} a subtotal
that does not fit enlarges them on purpose.{p_end}

{pstd}
{ul:{bf:Doubtful subtotals}}

{pstd}
If a subtotal is far from the updated table, one of the two figures is probably
wrong, and one report alone does not show which one. The standard errors of
step 4 do not cover this doubt. The option {cmd:doubt} (version 2.1) adds it to
them. It is off by default.

{phang2}{c -} {bf:Three explanations} are weighed for every sum with a
subtotal: both figures are as good as their standard errors say; the report is
wrong; the updated table is wrong there, because the cells have really changed.
A wrong figure has one more error with the variance 99 ({it:v} + {it:u}^2),
where {it:v} is the variance of the updated sum in step 4 and {it:u}^2 the
variance of the report; a distance of ten standard errors between the two
figures is then a usual one. The prior probability is 0.02 for a wrong report
and 0.02 for a wrong sum of the table, as in a model of Taplin and Raftery
(1994). You can set other values, for example if your reports are wrong more
often. A report and its sum of the table are never taken as wrong at the same
time; the stated values are the probabilities before this case is left
out.{p_end}
{phang2}{c -} {bf:Gross errors.} If the two figures are more than ten standard
errors apart, the possible error of the wrong one is as large as their
distance. A subtotal in a wrong unit can still affect the assessment of other
reports of the same sum.{p_end}
{phang2}{c -} {bf:Subtotals that say little.} If the standard error of a report
is more than ten times that of the updated sum, the report can hardly show that
the table is wrong. The prior odds of a wrong sum of the table are then
smaller, and a subtotal that says almost nothing changes almost nothing. If
such a subtotal is far from the table, it is more probably the wrong one of the
two figures. A table also counts as that precise if the earlier tables hardly
changed.{p_end}
{phang2}{c -} {bf:All subtotals together.} The explanations of all sums are
judged together. Two reports of one sum can therefore support each other. Sums
that exact totals and exact subtotals tie together count as one sum. At most 10
reports of one sum are allowed.{p_end}
{phang2}{c -} {bf:A gross error beside other reports} {bf:of the same sum.} If
a report has a gross error, its sum of the table counts as right, because the
two are never taken as wrong at the same time. Other reports of this sum that
are far from the table are then called wrong, too, even if they agree with each
other. Correct or leave out the report with the gross error, and repeat the
call.{p_end}
{phang2}{c -} {bf:Many subtotals.} Up to 1,594,323 combinations of explanations
are all calculated; 13 sums with one report each have as many. Of more
combinations the most probable ones are searched for. If they do not hold
practically all of the probability, a note says that the probabilities are
approximate. Such calls can take a minute or longer.{p_end}
{phang2}{c -} {bf:The table does not change.} It stays that of {cmd:reports()}.
The new variance of a cell or a sum is the variance of the average of all
explanations plus the squared distance of this average from the table.{p_end}
{phang2}{c -} {bf:Two probabilities.} {cmd:p_report} is the probability that
the report is wrong, {cmd:p_table} the probability that the updated table is
wrong in this sum. A note names the subtotals for which the two add up to more
than 50%.{p_end}

{pstd}
{bf:Example.} In the updated table a block of cells adds up to 400; the
standard error of this sum in step 4 is 8.5. The reports of the sum have a
stated standard error of 4. The table shows the results with
{cmd:reports(huber)}; {cmd:doubt} changes the standard error, but not the
estimate.

                              Standard     With          Report   Table
    Report         Estimate      error    doubt           wrong   wrong
    {hline 67}
    410               408.2        3.9      4.0              0%      0%
    420               416.4        3.9      4.7              2%      2%
    430               424.2        4.0     12.5             20%     20%
    440               424.2        6.1     21.7             49%     49%
    500               424.2        9.4     56.6             50%     50%
    440 and 440       436.0        2.8      5.0       0% and 0%     97%
    440 and 400       404.4        3.6      5.8     100% and 0%      0%
    440 and 360       400.0        6.7     14.5     96% and 96%      0%

{phang2}{c -} {bf:Near the updated table} (410 and 420) the option changes
little.{p_end}
{phang2}{c -} {bf:One report far from the table} (440 and 500). Both
explanations are about equally probable, and the interval now contains both
figures. Without {cmd:doubt} it goes from 412 to 436 for the report 440 and
contains neither 400 nor 440.{p_end}
{phang2}{c -} {bf:A second report decides.} If both reports are 440, the table
is wrong there with a probability of 97%. If the second report is 400, the
first one is wrong. If the two are far from the table on opposite sides, both
are probably wrong.{p_end}

{pstd}
In a simulation with subtotals wrong by 50%, the 95% intervals of these sums
contained the true sum in 83% of the cases (46% without {cmd:doubt}). If the
cells had really changed by 50%, it was 82% (39%), and if nothing was unusual,
96% (94%). The option does not make the table more exact: it is a warning, and
a person should look at the report.

{pstd}
{ul:{bf:Which setting to use}}

{phang2}{c -} {bf:Standard errors of the totals are}
{bf:known, at least roughly.} Give {cmd:serow()} and {cmd:secol()} (one number
for all rows or columns is enough) and, if you have earlier tables,
{cmd:history()}.{p_end}
{phang2}{c -} {bf:Only past revisions of a figure} {bf:are known.} The 90%
quantile of the absolute revisions divided by 1.645 is a usable standard error.
A revision is the distance between two editions and not from the truth, so this
is a lower limit, and with few revisions it is uncertain.{p_end}
{phang2}{c -} {bf:A new total is not known.} Give a rough value with a very
large standard error. The total then follows from the other totals and, with
{cmd:history()}, from their common growth.{p_end}
{phang2}{c -} {bf:Some subtotals are doubtful.} Keep {cmd:reports(huber)}, the
default. The final {cmd:weight} in {cmd:e(rec_subtotals)} and the notes show
which subtotals do not fit; {cmd:doubt} also corrects the standard errors.
{cmd:reports(bounded)} is a choice for precise subtotals if wrong reports are
more likely than real changes of the cells.{p_end}
{phang2}{c -} {bf:All subtotals and their standard} {bf:errors can be trusted.}
{cmd:reports(gls)} takes them literally. If every subtotal lies within 1.345
standard errors of the table, both settings give the same result.{p_end}
{phang2}{c -} {bf:The totals disagree and no} {bf:standard errors are known.}
{cmd:conflict(rescale)} moves both grand totals to their mean. This is a
convention, not an estimate. If one set of totals is better than the other,
rough standard errors say so.{p_end}
{phang2}{c -} {bf:There are no earlier tables.} Totals with standard errors are
still reconciled, but there are no standard errors of the results. Subtotals
with standard errors need at least one earlier table; without it they are an
error.{p_end}
{phang2}{c -} {bf:Cells of the older table are missing.} Give its own totals
({cmd:arow()}, {cmd:acol()}) and {cmd:history()}. The missing cells are then
completed by least squares, and their error is part of the standard errors.
Otherwise TMPinvi fills them in as in version 1.0, without standard
errors.{p_end}
{phang2}{c -} {bf:The totals are exact, agree, and} {bf:nothing else is known.}
Leave the new options out: this is version 1.0. With a complete older table,
{cmd:history()} alone adds standard errors to the result of pure GRAS.{p_end}

{pstd}
{ul:{bf:Rules in detail}}

{pstd}
The four steps leave some details open. All five packages follow the same
rules:

{phang2}{c -} {bf:Growth of the totals.} The growth of a row or column is the
logarithm of a ratio: its older total divided by its total in the last earlier
table. Only rows and columns whose two totals are positive count. {it:tau_1}^2
is the variance of the growth of the rows and {it:tau_2}^2 that of the columns,
both weighted by the totals of the last earlier table.{p_end}
{phang2}{c -} {bf:Smallest update errors.} {it:phi} is at least 1e-8 times the
mean size of the nonzero cells of {bf:f}. This limit matters only if the last
earlier table predicts the older one almost without error; a note then says
so.{p_end}
{phang2}{c -} {bf:Older table without known cells.} If only the totals of the
older table are known, {it:phi} comes from the latest update between two
earlier tables. With only one earlier table it is unknown. Then subtotals with
standard errors stop the call with an error, and so do subtotals or bounds that
change cells if the totals are uncertain.{p_end}
{phang2}{c -} {bf:Fit of the variance law.} The errors of each update are
measured in units of the mean size of its nonzero cells. {it:rho_e} is the size
of the updated cell in these units, and {it:h_e} is its leverage: the share of
its error variance that the true totals remove. The variance of an error is
taken as {it:sigma}^2 [(1 - {it:kappa}) {it:rho_e} + {it:kappa} {it:rho_e}^2]
(1 - {it:h_e}). For each {it:kappa} = 0, 0.05, 0.1, ..., 1, {it:sigma}^2 is the
mean of the squared standardized errors. The {it:kappa} with the largest normal
likelihood is used, and the smallest one if several are equally good. This is a
working likelihood: it treats the errors of the cells as independent, although
the totals connect them. Then {it:a} is {it:sigma}^2 (1 - {it:kappa}) times the
mean size of the nonzero cells of {bf:y}, and {it:b} is {it:sigma}^2
{it:kappa}.{p_end}
{phang2}{c -} {bf:Cells that do not count in this fit.} Cells that were
completed in step 1 are left out, and so are cells that fill their row and
their column almost alone (1 - {it:h_e} below 1e-8), because the totals
determine them. An earlier table that GRAS cannot update to the next one is
left out, too; a note says so.{p_end}
{phang2}{c -} {bf:Missing cells that were zero.} A missing cell that is zero in
the last earlier table counts as positive. Its start value {it:q_e} is small:
1e-4 times its row total times its column total, divided by the grand total
(absolute values of the older totals). If you know that the cell is negative,
supply an estimate of it.{p_end}
{phang2}{c -} {bf:Separate parts of the table.} Zeros can divide a table into
parts that share no row and no column. In each part, the row totals and the
column totals must have the same sum. The gap is therefore closed in every part
on its own, in proportion to the variances {it:s_k}^2 of its totals. The ratio
that is compared with 3.84 uses all totals.{p_end}
{phang2}{c -} {bf:Smallest size of a cell.} A positive cell of {bf:x} is at
least 1e-4 |{it:y_e}| or 1% of its upper bound, whichever is smaller. For a
negative cell, the lower bound takes the place of the upper one.{p_end}
{phang2}{c -} {bf:Cells at a limit.} A cell counts as held at a limit if its
distance from the limit is at most 1e-6 of its size.{p_end}
{phang2}{c -} {bf:Bounds and exact figures.} Exact totals and subtotals can
leave a cell only one value. If this value misses a bound by no more than the
rounding of the totals (ten times the tolerance of GRAS), the cell is set to
the bound; otherwise the call stops with an error.{p_end}
{phang2}{c -} {bf:Subtotals that do not fit.} The number {it:r} in the limit
3.84 {it:r} of step 4 is the rank of {bf:P}; exact subtotals count, too. The
note names the subtotal with the largest |({bf:P} {bf:d})_m| / sqrt({it:p_m}):
its distance, in standard errors, from what the updated table and the other
subtotals say about it. If {it:phi} is unknown, there is no such note.{p_end}
{phang2}{c -} {bf:Doubt.} Subtotals with standard errors that add up the same
cells, or sums that the exact figures tie together, are reports of one sum.
{it:u}^2 is then the harmonic mean of their variances, and at most 10 such
reports are possible. A report and the sum of the table are not taken as wrong
at the same time. If the exact figures determine a sum, only its reports can be
wrong. If the squared distance {it:d_m}^2 of a report from the updated sum is
larger than 100 ({it:v} + {it:u_m}^2), the excess is added to the variance of
its additional error; for the sum of the table, the largest excess of its
reports counts. If {it:u}^2 is larger than 100 {it:v}, the prior odds of a
wrong sum of the table are multiplied by (100 {it:v} / {it:u}^2)^2. A standard
error counts in this calculation as at least one millionth of the standard
error of the updated sum and one millionth of the distance.{p_end}
{phang2}{c -} {bf:Combinations of explanations.} Up to 1,594,323 combinations
are all weighed. If there are more than 177,147, the averages usually include
at most the 177,147 most probable ones. Combinations with less than about 2e-9
of the largest probability are then left out. Ties at the largest probability
are kept, even if they exceed the limit. If there are more than 1,594,323
combinations and at most 50 figures can be wrong, a search starts from the
combination without a wrong figure and follows good combinations, again up to
1,594,323 of them. If more than 50 figures can be wrong, or if the search loses
more than 0.001 of the probability, the sums are divided into groups with at
most 1,594,323 combinations each. Sums that influence each other stay in one
group if there is room. A note says that the probabilities are approximate if
more than 0.001 is still lost or if sums of different groups influence each
other.{p_end}
{phang2}{c -} {bf:Units and stated standard errors.} Give the table, the
totals, the subtotals and their standard errors in the same unit. A standard
error is 0 (exact) or between 1e-100 and 1e100, because its square is needed.
The absolute value of a reported subtotal cannot exceed 1e200.{p_end}
{phang2}{c -} {bf:Rounding.} Whether a very small number is only rounding noise
is judged by the size of its own cell, row or column, not by the largest number
of the table. Errors that differ by many orders of size are kept apart in the
calculation, so that very precise figures keep their weight. A standard error
below about one millionth of its cell or total can be reported as 0.{p_end}

{marker montecarlo}{...}
{pstd}
{ul:{bf:Monte Carlo comparison of iGRAS 1.0 to 2.3}}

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

{pstd}
{ul:{bf:Monte Carlo comparison}}

{pstd}
How far are the estimated tables from the true ones if iGRAS 2.0, iGRAS 1.0
(CLSP-PI + pure GRAS) and other methods get the same information? The following
simulation is a test for users, not a proof: its tables are simulated, and the
results need not hold for a given real table. The design, the cases and the
rule for ties were fixed before the final run; the number of draws was fixed
during it, before any mean or difference was looked at.

{phang2}{c -} {bf:Tables.} Every draw has five tables that follow each other in
time: three earlier ones, the older one, in which 10% or 30% of the cells are
missing, and the new one, which is to be estimated. They have 12 × 12 or 30 ×
12 cells. About 15% of the cells are zero, and in half of the draws about 15%
of the others are negative. From one table to the next every cell grows by 5%,
times a random factor of its row and one of its column. The spread of these
factors ranges from none to large, so that the mean growth is 5% to 12%. The
cells also change at random: in half of the draws with a variance proportional
to the cell, as iGRAS assumes in steps 2 and 4, in the other half with heavier
tails.{p_end}
{phang2}{c -} {bf:Reported figures.} The totals of the new table and the sums
of 25% or 60% of its blocks of 3 × 3 cells (the subtotals) are reported with
random errors. The size of a figure is the sum of the absolute values of its
cells. The stated standard errors of the totals are 0.2% or 2% (small errors)
or 1% or 10% (large errors) of the reported size, those of the subtotals 5%.
The reported size contains the error, as if an office states the error in
percent of its own figure; a figure that is too low therefore looks more
precise than it is.{p_end}
{phang2}{c -} {bf:Cases.} (1) The errors are as stated and small; (2) they are
as stated and large; (3) the errors of all totals are 3 times larger than
stated; (4) one total is too high by 50% of its size; (5) the errors of the
subtotals are 3 times larger than stated; (6) 30% of the subtotals are too high
or too low by 50% of their size; (7) the totals are exact. Cases 3 to 6 are the
mean of small and large errors.{p_end}
{phang2}{c -} {bf:Measure.} WAPE, the sum of the absolute errors of all cells
in percent of the sum of the absolute true values. Lower is better.{p_end}
{phang2}{c -} {bf:iGRAS 1.0 (CLSP-PI + pure GRAS).} Convex least squares
programming with prior information (CLSP-PI) fills in the missing cells, and
pure GRAS balances the completed table. It is used in one call: the missing
cells are filled in from the new totals, because version 1.0 has no option for
the totals of the older table; their signs are taken from the last earlier
table. Its use in two calls, first to complete the older table to its own
totals and then to update it by pure GRAS, is not in the tables.{p_end}
{phang2}{c -} {bf:Other methods.} GLS balancing (Stone, Champernowne and Meade
1942; Byron 1978; van der Ploeg 1984); entropy with errors in the totals and
three support points (Golan, Judge and Robinson 1994; Robinson, Cattaneo and
El-Said 2001), applied to the cells instead of the column coefficients; entropy
with a quadratic cost of the errors and a weight learned from the last update,
which is a variant made for this comparison and not a published method;
generalized cross-entropy (Fernandez-Vazquez 2026); KRAS (Lenzen, Gallego and
Wood 2009); MKRAS (de la Torre Cuevas, Pereira López and López Iglesias 2024);
MR-GRAS (Temursho, Oosterhaven and Cardenete 2021).{p_end}
{phang2}{c -} {bf:Information.} Every method gets the same figures, as far as
it can use them. iGRAS 1.0, generalized cross-entropy and MKRAS do not use
subtotals, and MR-GRAS takes them as exact; these four methods need totals with
equal sums and get them rescaled to their mean. The papers of the other methods
do not say how to fill in missing cells, so these methods start from the older
table completed by step 1 of iGRAS 2.0; the comparison with them is one of
steps 2 to 4 only. GLS balancing and entropy with a learned weight also get the
{it:phi} of step 2, but not the variances of the growth. Choices that were open
for another method were made by a pilot in its favor. iGRAS runs with its
defaults, with two exceptions: GRAS may use up to 20,000 sweeps, and the first
stage of iGRAS 1.0 uses the solver CLARABEL, which gives the same tables as the
default solver in much less time.{p_end}
{phang2}{c -} {bf:What the design leaves out.} Zeros and signs stay the same,
the earlier tables are complete and equally spaced, cells are missing at
random, and the reporting errors are independent of each other. There are no
overlapping subtotals, no bounds, no revisions that concern several figures at
once, and no tables larger than 30 × 12 or with very many zeros. For such data
the results say nothing.{p_end}

    {bf:Table 1. Mean WAPE in percent (lower is better)}

    Method                (1)    (2)    (3)    (4)    (5)    (6)    (7)
    {hline 68}
    iGRAS 2.0, huber     8.63   9.96  11.18  10.97  10.00  10.50   8.45
    iGRAS 2.0, gls       8.60<  9.95< 11.10< 10.94< 10.29  12.86   8.42<
    iGRAS 1.0 (CLSP-PI
      + pure GRAS)      32.58  34.80  39.97  36.60  33.69  33.69  32.48
    GLS balancing        9.37  11.82  11.72  12.35  11.23  13.13   8.65
    Entropy, 3 points    9.90  13.34  18.88  15.41  17.06  23.73   9.67
    Entropy, learned     9.22  11.77  11.61  12.27  11.13  13.02   8.43<
    Gen. cross-entropy  11.06  14.69  20.52  16.04  12.88  12.88  10.81
    KRAS                 9.84  13.78  19.72  15.69  17.08  23.87   9.56
    MKRAS                9.03  12.20  17.38  13.32  10.61  10.61   8.82
    MR-GRAS              9.48  12.62  17.91  13.80  12.28  15.08   9.28

    {bf:Solved draws (lowest of the cases), cells with a wrong sign, seconds}

    Method                 solved, %  wrong signs      12 x 12      30 x 12
    {hline 71}
    iGRAS 2.0, huber             100            0        0.047        0.092
    iGRAS 2.0, gls               100            0        0.048        0.090
    iGRAS 1.0 (CLSP-PI
      + pure GRAS)               100        14.27        0.078         0.82
    GLS balancing                100         0.16      0.00021      0.00052
    Entropy, 3 points            100            0      0.00084       0.0022
    Entropy, learned             100            0      0.00062       0.0016
    Gen. cross-entropy           100         0.04      0.00061       0.0014
    KRAS                        99.9            0       0.0026       0.0027
    MKRAS                        100            0      0.00056      0.00059
    MR-GRAS                     99.7            0       0.0064        0.010

{p 4 4 2}
{it:Note.} Mean WAPE over the draws that all methods solved; lower is better. =
marks a tie (the difference from iGRAS 2.0 with {cmd:reports(huber)} is within
2 Monte Carlo standard errors), < a method that is more accurate than iGRAS 2.0
with {cmd:reports(huber)}. Wrong signs are counted in the tables with negative
cells. Seconds: median on one core (Apple M5 Max); for iGRAS 2.0 they include
the completion of the older table and the learning from the earlier ones, for
the methods after iGRAS 1.0 they do not. Design: a new table is estimated from
an older table with missing cells, three earlier tables, and totals and
subtotals with errors; 10,240 draws, seed 62000000, December 26, 2026, rigras
2.0.0 on R 4.5.3. Results on simulated tables need not hold for a given real
table.

    {bf:Table 2. Difference in WAPE from iGRAS 2.0, huber (standard error)}

    Method                 (1)     (2)     (3)     (4)     (5)     (6)     (7)
    {hline 75}
    iGRAS 2.0, gls      -0.030  -0.019  -0.082  -0.026   0.286    2.36  -0.035
                       (0.001) (0.001) (0.002) (0.003) (0.005)  (0.02) (0.001)
    iGRAS 1.0 (CLSP-PI   23.96   24.84   28.80   25.64   23.70   23.19   24.03
      + pure GRAS)      (0.11)  (0.11)  (0.12)  (0.12)  (0.11)  (0.11)  (0.11)
    GLS balancing         0.74    1.86    0.54    1.38    1.24    2.63   0.195
                        (0.01)  (0.02)  (0.02)  (0.02)  (0.02)  (0.02) (0.010)
    Entropy, 3 points     1.27    3.37    7.70    4.44    7.07   13.22    1.22
                        (0.02)  (0.03)  (0.05)  (0.05)  (0.06)  (0.11)  (0.02)
    Entropy, learned      0.59    1.81    0.43    1.31    1.14    2.52  -0.022
                        (0.01)  (0.02)  (0.02)  (0.02)  (0.02)  (0.02) (0.009)
    Gen. cross-entropy    2.43    4.73    9.35    5.07    2.88    2.38    2.36
                        (0.02)  (0.03)  (0.05)  (0.04)  (0.02)  (0.02)  (0.02)
    KRAS                  1.21    3.82    8.54    4.72    7.08   13.37    1.11
                        (0.02)  (0.04)  (0.06)  (0.06)  (0.06)  (0.11)  (0.02)
    MKRAS                0.394    2.23    6.21    2.35    0.61    0.11   0.365
                       (0.005)  (0.02)  (0.04)  (0.03)  (0.01)  (0.01) (0.005)
    MR-GRAS               0.85    2.65    6.73    2.83    2.28    4.57    0.83
                        (0.01)  (0.02)  (0.04)  (0.03)  (0.02)  (0.03)  (0.01)

{p 4 4 2}
{it:Note.} Percentage points. A positive value means that iGRAS 2.0 with
{cmd:reports(huber)} is more accurate. The differences are paired: they use the
draws that both methods solved, so they can deviate slightly from the
differences of the means in Table 1. In parentheses: the Monte Carlo standard
error.

    {bf:Table 3. Coverage of the nominal 95% intervals in percent (width)}

    Method                 (1)     (2)     (3)     (4)     (5)     (6)     (7)
    {hline 75}
    iGRAS 2.0, huber      95.4    95.3    93.2    94.1    94.5    93.4    95.3
                         (47.4)  (53.8)  (53.5)  (54.1)  (50.8)  (51.0)  (46.4)
    iGRAS 2.0, gls        95.4    95.3    93.2    94.0    94.0    89.8    95.3
                         (47.3)  (53.8)  (53.4)  (54.0)  (50.5)  (50.5)  (46.4)
    GLS balancing         90.3    88.5    88.0    87.5    88.6    85.8    90.8
                         (41.2)  (43.4)  (42.3)  (42.7)  (42.3)  (42.3)  (40.4)
    Gen. cross-entropy    98.5    98.5    98.4    98.4    98.5    98.5    98.5
                         (4329)  (4337)  (4442)  (4494)  (4333)  (4333)  (4329)

{p 4 4 2}
{it:Note.} Coverage: share of the cells that lie inside their interval, among
the cells that are not zero and have an interval. In parentheses: the sum of
the widths in percent of the sum of the absolute true values. The intervals of
generalized cross-entropy follow from Chebyshev's inequality, as in its paper,
and become wider with the range of its support points. This range was chosen in
every draw as the one that predicts the older table best; in 21% of the draws
it was the widest one, 25 times the value of the cell on both sides, as in the
application of that paper. These draws make the mean width so large.

{pstd}
What the tables show:

{phang2}{c -} {bf:Accuracy.} In this simulation iGRAS 2.0 with
{cmd:reports(huber)} has the lower WAPE in 55 of the 56 comparisons with other
methods (8 methods, 7 cases). The other method is more accurate in 1 of them,
and there are no ties.{p_end}
{phang2}{c -} {bf:Where another method is more accurate} (difference in
percentage points). In case 7 entropy with a learned weight (by 0.022).{p_end}
{phang2}{c -} {bf:Parts of the design.} The means can hide losses. If the draws
are split by one setting at a time (growth rates, number of rows, negative
cells, share of missing cells, kind of change, share of blocks with a subtotal:
14 parts), another method is more accurate than iGRAS 2.0 with
{cmd:reports(huber)} in 17 of the 784 comparisons, and 11 are ties. The largest
difference of each method in each case: if all rows and columns grow at the
same rate, in case 1 GLS balancing (by 0.030) and entropy with a learned weight
(by 0.046), in case 7 GLS balancing (by 0.075), entropy with a learned weight
(by 0.096) and generalized cross-entropy (by 0.05); if the growth rates differ
little, in case 3 entropy with a learned weight (by 0.08); if the growth rates
differ most, in case 6 MKRAS (by 0.57). If cases 3 to 6 are split into small
and large errors of the totals, another method is more accurate in 2 of the 64
comparisons: with small errors, in case 5 MKRAS (by 0.069), in case 6 MKRAS (by
0.39). MKRAS does not use the subtotals, which are worse than stated in cases 5
and 6.{p_end}
{phang2}{c -} {bf:Choices for other methods.} For GLS balancing and for entropy
with a learned weight the pilot chose between two estimates of {it:phi} by the
mean WAPE over the seven cases. In the final run the chosen estimate has the
lower mean, too, but the other one is more accurate in cases 1, 2 and 4 (by up
to 1.3 and 1.4). With the other estimate both methods are less accurate than
iGRAS 2.0 with {cmd:reports(huber)} in all seven cases.{p_end}
{phang2}{c -} {bf:The two settings of iGRAS 2.0.} With {cmd:reports(gls)} the
WAPE is lower in case 1 (by 0.030), case 2 (by 0.019), case 3 (by 0.082), case
4 (by 0.026) and case 7 (by 0.035). With {cmd:reports(huber)} the WAPE is lower
in case 5 (by 0.286) and case 6 (by 2.36).{p_end}
{phang2}{c -} {bf:iGRAS 1.0 (CLSP-PI + pure GRAS).} Its WAPE is high because of
the missing cells: in one call they are filled in from the new totals, and the
first stage also changes the known cells (by 10% of their sum). A check made
after the run, with its first 640 draws in case 1, gives a mean WAPE of 32.8 in
one call, 14.3 in two calls (the older table is completed to its own totals and
then updated by pure GRAS) and 8.9 if no cell is missing; the standard errors
are at most 0.45. In one call 16.5 cells per table get a wrong sign, in the
other two uses none.{p_end}
{phang2}{c -} {bf:Intervals.} The nominal 95% intervals of iGRAS 2.0 contain
95.3 to 95.4% of the true cells with {cmd:reports(huber)} and 95.3 to 95.4%
with {cmd:reports(gls)} if the errors are as stated or the totals exact (cases
1, 2 and 7), and 93.2 to 94.5% and 89.8 to 94.0% if some errors are larger than
stated (cases 3 to 6).{p_end}

{pstd}
The simulation was run in R. The packages for Python, Julia, MATLAB/Octave and
Stata reproduce the results of iGRAS 2.0 for three of the draws up to rounding.

{pstd}
{ul:{bf:Relation to other methods}}

{pstd}
Adjusting accounts by the reliability of their entries goes back to Stone,
Champernowne and Meade (1942) and was extended to large systems by Byron (1978)
and van der Ploeg (1984); McNeil and Hendrickson (1985) obtained intervals for
the cells of a table from such a regression. Steps 2 and 4 of iGRAS belong to
this family, with GRAS between them. Other methods for the same problem are
entropy methods with errors in the totals (Golan, Judge and Robinson 1994;
Robinson, Cattaneo and El-Said 2001) and their extension to signed tables with
intervals (Fernandez-Vazquez 2026), KRAS for conflicting information (Lenzen,
Gallego and Wood 2009) and its modification MKRAS (de la Torre Cuevas, Pereira
López and López Iglesias 2024), GRAS with exact subtotals (MR-GRAS; Temursho,
Oosterhaven and Cardenete 2021), and CRAS, which corrects RAS by the errors of
past updates, cell by cell (Mínguez, Oosterhaven and Escobedo 2009).

{pstd}
The option {cmd:doubt} weighs a wrong figure against a real change. Models with
both explanations exist in forecasting (Harrison and Stevens 1976) and for
field trials (Taplin and Raftery 1994).

{pstd}
To the author's knowledge, one variance law {it:a} |{it:x}| + {it:b} |{it:x}|^2
for all cells, estimated from the errors of earlier updates, with the coverage
of the intervals checked over many cells and tables, has not been used before
for this purpose.

{pstd}
The name was used earlier: IGRAS of Huang, Kobayashi and Tanji (2008) means
"Improved GRAS" and is a different method.

{marker postestimation}{...}
{title:Postestimation}

{pstd}
{cmd:igras} keeps the results of both stages. The balanced table of
stage 2 is the main result. The estimates of {helpb tmpinvi} (stage 1) and
its postestimation features remain available.

{pstd}
{ul:Stage 2 (GRAS).} Typed without arguments, {cmd:igras} replays the
result of the balancing and, with the options of version 2.0, the
reconciliation. Two {cmd:estat} subcommands describe the balancing. Neither
of them changes {cmd:e()}.

{pstd}
Totals of the seed and of the balanced table against their targets:
{break}
{cmdab:. estat balance}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt noli:st}}Display the largest gaps only, without the totals
        of each row and column.{p_end}
{synopt :{opth for:mat(%fmt)}}Display format of the totals (default
        {bf:%12.0g}).{p_end}

{synoptline}
{p2colreset}{...}

{pstd}
{cmd:r(rows)} and {cmd:r(cols)} have one line per row or column with the
target, the total of the seed, the total of the balanced table and the gap
(balanced minus target). {cmd:r(row_seed_error)}, {cmd:r(row_error)},
{cmd:r(col_seed_error)} and {cmd:r(col_error)} are the largest absolute
gaps before and after the balancing. With the options of version 2.0, the
targets are the reconciled totals that GRAS was given. Bounds and subtotals
applied after GRAS can move the totals of the final table, which are in the
column {bf:estimate} of {cmd:e(rec_rows)} and {cmd:e(rec_cols)}; the gaps
then differ from {cmd:e(gras_row_error)} and {cmd:e(gras_col_error)}.

{pstd}
Change of the seed by the balancing:
{break}
{cmdab:. estat change}
[{cmd:,} {it:options}]

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{synopt :{opt li:st}}Display the table of changes (balanced minus
        seed).{p_end}
{synopt :{opth for:mat(%fmt)}}Display format of the table (default
        {bf:%12.0g}).{p_end}

{synoptline}
{p2colreset}{...}

{pstd}
{cmd:r(change)} is the balanced table minus the seed and {cmd:r(ratio)}
the balanced table divided by the seed (missing where the seed is zero).
The scalars are {cmd:r(cells)}, {cmd:r(zeros)} and {cmd:r(negative)} (zero
and negative cells of the seed), {cmd:r(changed)} (changed cells),
{cmd:r(signs)} (cells with a changed sign), {cmd:r(mean)} and {cmd:r(max)}
(mean and largest absolute change), {cmd:r(max_relative)} (largest change
relative to a nonzero cell of the seed) and {cmd:r(wape)} (sum of the
absolute changes in percent of the sum of the absolute cells of the seed).

{pstd}
{ul:Stage 1 (TMPinvi).} {cmd:igras, firststage} replays the estimation
results of {helpb tmpinvi}, followed by the result of the balancing. For a
reduced model, {cmd:reduced(}{it:#}{cmd:)} loads the results of a fitted
block of the first stage into {cmd:e()} without rebalancing; after the
fit, {cmd:e()} holds the last block. The replay uses the original backend,
and an explicit {cmd:l2} or {cmd:python} must match it. {cmd:reduced()},
{cmd:l2} and {cmd:python} imply {cmd:firststage}.

{pstd}
Every {cmd:estat} subcommand other than {cmd:balance} and {cmd:change} is
passed to {helpb tmpinvi} and applies to the first stage: {cmd:estat corr},
{cmd:estat ttest} and, with the Python backend, {cmd:estat cvalpha}. For
example, {cmd:estat corr, reduced(1)} selects the first block. Without
{cmd:reduced()}, the last block is used, even after replay of another
block. See {help tmpinvi##postestimation:tmpinvi} for the options and
stored results. The diagnostics refer to the fit of {cmd:tmpinvi}, before
GRAS. Their results are added to {cmd:e()}; the whole tables and the
results of the balancing remain there.

{pstd}
{cmd:igras, firststage(}{it:name}{cmd:)} stores the estimates of
{cmd:tmpinvi} under a new name as estimation results of their own; the
option {cmd:firststage(}{it:name}{cmd:)} of the fit does the same at
estimation. The results of {cmd:igras} stay active. After
{cmd:estimates restore} {it:name}, {cmd:e(cmd)} is the backend, {cmd:e(X)}
is the original fitted table, and the replay and the postestimation
commands of {cmd:tmpinvi} work as after its direct call. To return, store
the balanced result before restoring the first stage. The usual
requirements of {cmd:tmpinvi} apply. In particular, keep the file of the
fitted blocks of a reduced L2 model. Storing the estimates does not copy
this file.

{pstd}
If {cmd:e(seed_cmd)} is {cmd:none}, there was no imputation. This occurs
with {cmd:noimpute} and, with the options of version 2.0, if the older
table is complete or if {cmd:history()} together with both {cmd:arow()}
and {cmd:acol()} supplies the missing cells. Only stage 2 is then
available: the replay, {cmd:estat balance} and {cmd:estat change}.

{marker remarks}{...}
{title:Remarks}

{pstd}
The same estimator is available in Python
({browse "https://github.com/econcz/pyigras":pyigras}), R
({browse "https://github.com/econcz/rigras":rigras}), Julia
({browse "https://github.com/econcz/ImputedGRAS.jl":ImputedGRAS.jl}) and
MATLAB and GNU Octave ({browse "https://github.com/econcz/migras":migras}).
They follow the same methodology and return the same tables up to
rounding. Accounting balance does not establish predictive accuracy.

{marker examples}{...}
{title:Examples}

        * Quick start: a 2 x 3 table, two cells unknown (missing)
        {cmd:. clear}
        {cmd:. input double(p1 p2 p3)}
        {cmd:  2.59 -2.53 3.59}
        {cmd:     . -4.91    .}
        {cmd:  end}
        {cmd:. matrix br = (8.9 \ -6.2)}
        {cmd:. matrix bc = (5.4, -6, 3.3)}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) }{...}
{cmd:grastol(1e-12)}
        {cmd:. matrix list e(X_seed)}
        {cmd:. matrix list e(X)}

        * Both stages after one call: GRAS, then the fit of tmpinvi
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1-p3) r(1)}
        {cmd:. igras}
        {cmd:. estat balance}
        {cmd:. estat change, list}
        {cmd:. igras, firststage}
        {cmd:. estat corr}

        * The estimates of tmpinvi as results of their own
        {cmd:. igras, firststage(imputed)}
        {cmd:. estimates store balanced}
        {cmd:. estimates restore imputed}
        {cmd:. matrix list e(X)}
        {cmd:. tmpinvi}
        {cmd:. estat ttest}
        {cmd:. estimates restore balanced}
        {cmd:. matrix list e(X)}

        * 1. Pure GRAS: rebalancing a complete table
        {cmd:. matrix A  = (4, -1, 3 \ 1, -5, -2)}
        {cmd:. matrix br = (13.75 \ -8.5)}
        {cmd:. matrix bc = (8.5, -5.25, 2)}
        {cmd:. igras_balance A, brow(br) bcol(bc)}
        {cmd:. matrix list r(X)}
        {cmd:. clear}
        {cmd:. svmat double A, names(a)}
        {cmd:. igras, noimpute brow(br) bcol(bc) ival(a1 a2 a3)}
        {cmd:. matrix list e(X)}

        * 2. Fixed cells, an exact zero diagonal and bounds
        {cmd:. matrix S  = (1, 2, 3 \ 4, 1, 1 \ 2, 5, 1)}
        {cmd:. matrix br = (7 \ 6 \ 9)}
        {cmd:. matrix bc = (8, 9, 5)}
        {cmd:. igras_balance S, brow(br) bcol(bc) }{...}
{cmd:lowerbound(. . 3 . . . . . .) upperbound(. . 3 . . . . . .)}
        {cmd:. matrix list r(X)}
        {cmd:. igras_balance S, brow(br) bcol(bc) exactdiagonal}
        {cmd:. matrix list r(X)}
        {cmd:. capture noisily igras_balance S, brow(br) bcol(bc) }{...}
{cmd:lowerbound(0) upperbound(5)}

        * 3. Precision: small totals of large cells
        {cmd:. matrix L  = (1e6, -1e6 \ 2, 3)}
        {cmd:. matrix br = (1 \ 5)}
        {cmd:. matrix bc = (1000003, -999997)}
        {cmd:. igras_balance L, brow(br) bcol(bc)}
        {cmd:. igras_balance L, brow(br) bcol(bc) tolerance(1e-4)}

        * 4. Convergence and the sweep limit
        {cmd:. matrix A  = (4, -1, 3 \ 1, -5, -2)}
        {cmd:. matrix br = (13.75 \ -8.5)}
        {cmd:. matrix bc = (8.5, -5.25, 2)}
{p 8 12 2}{cmd:. capture noisily igras_balance A, brow(br) bcol(bc) }{...}
{cmd:tolerance(1e-12) iterations(5)}{p_end}
        {cmd:. igras_balance A, brow(br) bcol(bc) tolerance(1e-4)}
        {cmd:. display r(iterations), r(error)}
        {cmd:. igras_balance A, brow(br) bcol(bc) tolerance(1e-12)}
        {cmd:. display r(iterations), r(error)}

        * 5. update: restoring the observed cells
        {cmd:. clear}
        {cmd:. input double(p1 p2 p3)}
        {cmd:  2.59 -2.53 3.59}
        {cmd:     . -4.91    .}
        {cmd:  end}
        {cmd:. matrix br = (8.9 \ -6.2)}
        {cmd:. matrix bc = (5.4, -6, 3.3)}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) }{...}
{cmd:get(p) update}
        {cmd:. list}

        * 6. Hooks and dynamic bounds
        {cmd:. clear}
        {cmd:. input double(p1 p2 p3)}
        {cmd:  2.59 -2.53 3.59}
        {cmd:     . -4.91    .}
        {cmd:  end}
        {cmd:. scalar lo = ". . . 0 . ."}
        {cmd:. scalar hi = ". . . . . 0"}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) }{...}
{cmd:preestimation(replace p1 = 1 in 2) ilowerbound(lo) iupperbound(hi)}
        {cmd:. matrix list e(X)}

        * 7. Reading the diagnostics
        {cmd:. display e(gras_converged), e(gras_iterations)}
        {cmd:. display e(gras_seed_error), e(gras_error)}
        {cmd:. display e(gras_row_error), e(gras_col_error)}
        {cmd:. matrix list e(gras_info)}
        {cmd:. display "`e(seed_cmd)'"}

        * 8. A larger table: occupational mobility in Britain, father's
        * (rows) by son's (columns) status (Glass 1954; Goodman 1979)
        {cmd:. matrix A = (50,19,26,8,7,11,6,2 \ 16,40,34,18,11,20,8,3 \ }{...}
{cmd:12,35,65,66,35,88,23,21 \ 11,20,58,110,40,183,64,32 \ }{...}
{cmd:2,8,12,23,25,46,28,12 \ 12,28,102,162,90,554,230,177 \ }{...}
{cmd:0,6,19,40,21,158,143,71 \ 0,3,14,32,15,126,91,106)}
        {cmd:. matrix br = A*J(8,1,1)}
        {cmd:. matrix bc = J(1,8,1)*A}
        {cmd:. matrix ur = J(8,1,1)*(J(1,8,1)*br)/8}
        {cmd:. matrix uc = ur'}
        {cmd:. igras_balance A, brow(ur) bcol(uc)}
        {cmd:. matrix list r(X), format(%6.1f)}
        {cmd:. display (A[2,2]*A[7,7])/(A[2,7]*A[7,2])}
        {cmd:. display (r(X)[2,2]*r(X)[7,7])/(r(X)[2,7]*r(X)[7,2])}
        {cmd:. clear}
        {cmd:. svmat double A, names(a)}
        {cmd:. replace a1 = . in 1/2}
        {cmd:. replace a2 = . in 1/2}
        {cmd:. igras full, l2 brow(br) bcol(bc) ival(a1-a8) r(1) lowerbound(0)}
        {cmd:. matrix list e(X), format(%6.2f)}

        * 9. Uncertain totals that disagree, and one subtotal: a small use
        * table (inputs in rows, sectors in columns) is updated to a new year
        {cmd:. clear}
        {cmd:. input double(farming industry services)}
        {cmd:  23.8 100.2  48.1}
        {cmd:  13.0  56.1 114.0}
        {cmd:  -5.3  15.0  19.4}
        {cmd:  end}
        {cmd:. matrix year1 = (20, 90, 40 \ 10, 45, 100 \ -4, 12, 15)}
        {cmd:. matrix year2 = (21.3, 93, 41 \ 11.7, 50.3, 102.7 \ -4.3, }{...}
{cmd:12.3, 16.3)}
        {cmd:. matrix year3 = (23, 97.8, 43 \ 11.6, 52.4, 110.5 \ -4.6, }{...}
{cmd:13.2, 18.2)}
        {cmd:. matrix br = (191 \ 189 \ 31)}
        {cmd:. matrix bc = (34, 179, 192)}
        {cmd:. matrix labor = (0, 0, 0, 1, 1, 0, 0, 0, 0)}
        {cmd:. local year5 brow(br) bcol(bc) serow(4 3 1) secol(1 2 2) }{...}
{cmd:ival(farming industry services) history(year1 year2 year3) }{...}
{cmd:sub(labor) sesub(1)}
        * (a) the survey reports 70 for labor in farming and industry
        {cmd:. igras, `year5' bsub(70)}
        {cmd:. matrix list e(rec_rows), format(%8.4g)}
        {cmd:. matrix list e(rec_cols), format(%8.4g)}
        {cmd:. matrix list e(rec_subtotals), format(%8.4g)}
        {cmd:. matrix list e(X), format(%8.2f)}
        {cmd:. matrix list e(lower), format(%8.1f)}
        {cmd:. matrix list e(upper), format(%8.1f)}
        * (b) the survey figure is wrong
        {cmd:. foreach survey in 80 90 {c -(}}
        {cmd:.   foreach how in huber gls {c -(}}
        {cmd:.     quietly igras, `year5' bsub(`survey') reports(`how')}
        {cmd:.     matrix s = e(rec_subtotals)}
        {cmd:.     display "`survey' instead of 70, `how': estimate " }{...}
{cmd:%4.1f s[1,3] ", weight " %4.2f s[1,8]}
        {cmd:.   {c )-}}
        {cmd:. {c )-}}

{pstd}
In the quick start, the two missing estimates are 1.1 and -2 before
balancing and 1 and -2.2 afterward. Example 1 returns (8, -0.25, 6 \ 0.5,
-5, -4), the seed with the row factors (4, 1) and the column factors (0.5,
1, 0.5) applied. In example 2, the balanced cell (3,2) = 5.58 exceeds the
upper bound 5, so error 459 is returned instead of a table. In example 3,
the default tolerance meets the total of row 1 in two sweeps, whereas
{cmd:tolerance(1e-4)} accepts the matrix unchanged at sweep 0 with a warning,
since a gap of 1 is within 1e-4 x 1e6. Example 4 fails with error 430 after
five sweeps and succeeds in 11 sweeps at 1e-4 and in 34 sweeps at 1e-12. In
example 5, {cmd:e(X)} meets the totals, whereas the exported variables keep
the observed cells. In example 6, the hook fills one unknown cell before the
bounds are read, and the bounds keep the signs of the two remaining unknown
cells. In example 8, the mobility table is standardized to uniform margins
(Mosteller 1968) with its odds ratios intact (119.17 for classes 2 and 7),
and the four unknown cells of classes 1 and 2 are estimated as 36.25, 32.75,
29.75 and 26.25 against the observed 50, 19, 16 and 40: the totals do not
identify the strong diagonal of the block.

{pstd}
In example 9, the numbers are invented. The new totals come from different
sources: the rows add up to 411 and the columns to 405, and each total has a
standard error. A survey also reports the labor costs of farming and industry
together: 70, with a standard error of 1. The output is:

GRAS converged in 9 sweeps; max scaled margin error .07218633 -> 4.824e-11
Final max absolute errors: rows 8.919e-09, columns 2.487e-14
Older table: complete
Totals: reconciled, largest change 1.47 stated standard errors
Subtotals: 1 (huber), largest change .294 stated standard errors, smallest
      weight 1
Learned from 3 earlier updates: tau .00878, .00404; phi .059; variance
      .0819|x| + .000443x^2

e(rec_rows)[3,7]
       given  se_given  estimate    change        se     lower     upper
r1       191         4     185.1    -1.468     2.462     180.3       190
r2       189         3     189.7     .2413     2.028     185.8     193.7
r3        31         1     30.87    -.1257     .8903     29.13     32.62

e(rec_cols)[3,7]
             given  se_given  estimate    change        se     lower     upper
 farming        34         1     33.89    -.1136     .8978     32.13     35.65
industry       179         2     179.8     .4155     1.772     176.4     183.3
services       192         2       192   .005026     1.799     188.5     195.5

e(rec_subtotals)[1,8]
       given  se_given  estimate    change        se     lower     upper
r1        70         1     70.29      .294     .9169      68.5     72.09

      weight
r1         1

e(X)[3,3]
     farming  industry  services
r1     25.66    107.28     52.19
r2     13.30     56.99    119.43
r3     -5.07     15.56     20.39

e(lower)[3,3]
     farming  industry  services
r1      23.5     103.3      48.5
r2      11.6      54.7     115.5
r3      -6.2      13.7      18.4

e(upper)[3,3]
     farming  industry  services
r1      27.8     111.2      55.8
r2      15.0      59.3     123.4
r3      -3.9      17.4      22.4
80 instead of 70, huber: estimate 74.6, weight 0.25
80 instead of 70, gls: estimate 77.5, weight 1.00
90 instead of 70, huber: estimate 74.6, weight 0.09
90 instead of 70, gls: estimate 84.8, weight 1.00

{phang2}{c -} {bf:The totals are reconciled.} The gap of 6 is no larger than
the stated errors suggest: its standard error is sqrt(4^2 + 3^2 + 1^2 + 1^2 +
2^2 + 2^2) = 5.9. The total of materials (row 1) has the largest standard error
and takes most of the gap (191 becomes 185.1). Every other total changes by
less than half a standard error, and both sets of totals now add up to
405.7.{p_end}
{phang2}{c -} {bf:The subtotal fits.} The estimate is 70.3, within 1.345
standard errors of the reported 70, so it keeps its full weight of 1.{p_end}
{phang2}{c -} {bf:Every estimate has its own uncertainty.} {cmd:change} is the
change in stated standard errors and {cmd:se} the new standard error. For the
subtotal it is 0.92 instead of the 1 of the survey, because the totals and the
older table also say something about these cells.{p_end}
{phang2}{c -} {bf:A wrong figure does less harm with}
{cmd:reports(huber)}{bf:.} If the survey reports 80 or 90 instead of 70, the
estimate is 74.6 in both cases: the pull of a subtotal that is far away no
longer grows with its distance. It is not zero either, so the estimate is still
4.3 higher than with the correct figure. {cmd:reports(gls)} follows the wrong
figure to 77.5 and 84.8. A weight far below 1 is a sign to check the
source.{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
After {helpb tmpinvi}, {cmd:igras} keeps the first-stage results in
{cmd:e()}. The command name, command line, title and {cmd:estat} handler
refer to {cmd:igras}; the call of the first stage is in
{cmd:e(seed_cmdline)}. The balanced table is {cmd:e(X)} and the original
fitted table of {cmd:tmpinvi} is {cmd:e(X_first)}. The seed in
{cmd:e(X_seed)} may differ from the original fit by the removal of
rounding errors near zero. With {cmd:firststage()}, the original estimates
are also stored under the specified name.

{pstd}
When there is no imputation, {cmd:igras} replaces any earlier estimates
in {cmd:e()}. In all cases it stores the following results:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(gras_converged)}}1 (failure is an error){p_end}
{synopt:{cmd:e(gras_iterations)}}number of completed GRAS sweeps (0 if the
       seed already meets the totals){p_end}
{synopt:{cmd:e(gras_seed_error)}}largest scaled gap of the seed{p_end}
{synopt:{cmd:e(gras_error)}}largest scaled gap of the balanced table{p_end}
{synopt:{cmd:e(gras_row_error)}}largest absolute row gap{p_end}
{synopt:{cmd:e(gras_col_error)}}largest absolute column gap{p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:igras}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(title)}}Imputation-Initialized Generalized RAS{p_end}
{synopt:{cmd:e(estat_cmd)}}{cmd:igras estat}{p_end}
{synopt:{cmd:e(seed_cmd)}}backend of stage 1: {cmd:tmpinvl2},
       {cmd:tmpinv} or {cmd:none} (no imputation){p_end}
{synopt:{cmd:e(seed_cmdline)}}call of the backend of stage 1, after an
       imputation{p_end}
{synopt:{cmd:e(firststage)}}name of the stored fit of {cmd:tmpinvi},
       if requested{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(X)}}balanced table{p_end}
{synopt:{cmd:e(X_seed)}}seed passed to GRAS (imputed, supplied
       or completed from earlier tables){p_end}
{synopt:{cmd:e(X_first)}}original fitted table of {cmd:tmpinvi}, after an
       imputation{p_end}
{synopt:{cmd:e(gras_brow)}}row targets of the balancing (column
       vector){p_end}
{synopt:{cmd:e(gras_bcol)}}column targets of the balancing (row
       vector){p_end}
{synopt:{cmd:e(gras_info)}}the six GRAS scalars above, in the order
       converged, iterations, seed error, row error, column error,
       error{p_end}

{p2col 5 23 26 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks the estimation sample{p_end}

{pstd}
Of the stage 1 results, {cmd:e(x)}, {cmd:e(replaced)}, {cmd:e(sweeps)},
{cmd:e(converged)}, {cmd:e(check_change)} and {cmd:e(check_residual)}
describe the solver fit; see {helpb tmpinvi}.

{pstd}
With the options of version 2.0, {cmd:e(X_seed)} is the complete older table
(step 1), {cmd:e(gras_*)} describes the balancing to the reconciled totals
(step 3) and {cmd:e(X)} is the final table (step 4). {cmd:igras} also
displays how the older table was completed, the largest changes of the totals
and subtotals, the smallest weight of a subtotal, what was learned from the
earlier tables, and a note for every fallback and for subtotals that do not
fit. It adds to {cmd:e()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:e(rec_g)}}common growth of the totals{p_end}
{synopt:{cmd:e(rec_tau_row)}}standard deviation of the growth of the row
       totals{p_end}
{synopt:{cmd:e(rec_tau_col)}}standard deviation of the growth of the column
       totals{p_end}
{synopt:{cmd:e(rec_phi)}}size of the update errors, missing if it is
       unknown{p_end}
{synopt:{cmd:e(rec_a)}, {cmd:e(rec_b)}}variance law {it:a} |{it:x}| +
       {it:b} |{it:x}|^2 of a cell{p_end}
{synopt:{cmd:e(rec_factor)}}number by which the stated variances of the
       totals were multiplied (1 = not changed){p_end}
{synopt:{cmd:e(rec_updates)}}earlier updates used{p_end}
{synopt:{cmd:e(rec_held)}}cells at a limit{p_end}
{synopt:{cmd:e(rec_rounds)}}rounds of the weights{p_end}
{synopt:{cmd:e(rec_level)}}level of the intervals in percent{p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:e(rec_reports)}}{cmd:huber}, {cmd:gls} or {cmd:bounded}{p_end}
{synopt:{cmd:e(rec_route)}}way the older table was completed:
       {cmd:complete}, {cmd:history} or {cmd:tmpinvi}{p_end}
{synopt:{cmd:e(rec_notes)}}a note for every fallback and for subtotals that
       do not fit{p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:e(se)}}standard errors of the cells; missing for a cell at a
       limit and without earlier tables{p_end}
{synopt:{cmd:e(lower)}, {cmd:e(upper)}}intervals of the cells{p_end}
{synopt:{cmd:e(rec_rows)}}one line per row total: reported value
       ({cmd:given}), its stated standard error ({cmd:se_given}), the
       {cmd:estimate}, its {cmd:change} in stated standard errors, its new
       standard error ({cmd:se}) and its interval ({cmd:lower},
       {cmd:upper}){p_end}
{synopt:{cmd:e(rec_cols)}}the same for the column totals{p_end}
{synopt:{cmd:e(rec_subtotals)}}the same for the subtotals, with the final
       {cmd:weight} (1 = as stated) and, with {cmd:doubt}, the
       probabilities that the report ({cmd:p_report}) or the sum of the
       table ({cmd:p_table}) is wrong{p_end}
{synopt:{cmd:e(rec_doubt)}}the two prior probabilities, only with
       {cmd:doubt}{p_end}
{synopt:{cmd:e(rec_info)}}the scalars {cmd:e(rec_g)} to
       {cmd:e(rec_level)}, in this order{p_end}

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
The errors and notes of {helpb tmpinvi} and its backends are displayed
unchanged. The errors of the GRAS stage are listed in
{helpb igras_balance}; those specific to {cmd:igras} are:

{phang}
{bf:iGRAS requires ungrouped equality margins; no Z() or symmetric} (198){p_end}
{pmore}
Grouped totals, slack variables, {cmd:z()} and {cmd:symmetric} cannot be
balanced by GRAS.{p_end}

{phang}
{bf:noimpute does not accept blocks, i(), j(), update, preestimation() or}
{bf:postestimation()} (198){p_end}
{pmore}
Options that require the first stage, used without it.{p_end}

{phang}
{bf:noimpute requires a complete table; {it:var} has missing values} (416)
{p_end}
{pmore}
Pure GRAS needs every cell; a missing cell is not a zero.{p_end}

{phang}
{bf:iGRAS requires a complete fit without replaced cells} (459){p_end}
{pmore}
The first stage left missing or replaced cells; check its results.{p_end}

{phang}
{bf:get() must be a stub or one name per column} (198){p_end}
{pmore}
Give a stub or as many names as columns.{p_end}

{phang}
{bf:replay requires the backend used to estimate the seed} (198),
{bf:firststage and reduced() require an imputed seed} (198){p_end}
{pmore}
Replay the first stage with the original backend. Without an imputation
there is no first stage to replay.{p_end}

{phang}
{bf:estat ... requires a first stage; without an imputation use estat}
{bf:balance or estat change} (321){p_end}
{pmore}
The subcommand belongs to {helpb tmpinvi}, which was not called.{p_end}

{phang}
{bf:firststage() requires an estimate by tmpinvi} (198),
{bf:firststage() allows names of at most 27 characters} (198),
{bf:firststage() does not allow the name _all} (198),
{bf:estimates ... already stored} (110){p_end}
{pmore}
Give a new name. {cmd:estimates store} adds the variable
{cmd:_est_}{it:name}, which limits the name to 27 characters, and reads
{bf:_all} as every set of stored estimates.{p_end}

{phang}
{bf:targets of the balancing not found} (301){p_end}
{pmore}
{cmd:estat balance} needs {cmd:e(gras_brow)} and {cmd:e(gras_bcol)}.
Results saved by an earlier version lack them; estimate again.{p_end}

{phang}
{bf:Warning: GRAS row/column ... misses its target}{p_end}
{pmore}
A nonzero total missed by at least its own size, accepted because the
cells of that line are large; tighten {cmd:grastolerance()}.{p_end}

{pstd}
The options of version 2.0 add the following messages. Fallbacks that do not
stop the calculation are displayed as notes and stored in {cmd:e(rec_notes)}.

{phang}
{bf:inconsistent grand totals: state} {bf:the standard errors of the totals}
{bf:or use conflict(rescale)} (459){p_end}
{pmore}
The row and column totals are exact, but their sums differ. If they are
uncertain, give their standard errors ({cmd:serow()}, {cmd:secol()}) or use
{cmd:conflict(rescale)}.{p_end}

{phang}
{bf:... must hold # numbers without} {bf:missing values} (198),
{bf:...: the matrix ... must have one} {bf:row or one column} (198),
{bf:... must not be negative} (198), {bf:... must be 0 or between 1e-100}
{bf:and 1e+100} (198), {bf:bsub() must be between -1e+200 and 1e+200} (198),
{bf:ival() holds # x # cells, but the} {bf:totals are those of a # x # table}
(503), {bf:history(): ... must be a complete} {bf:# x # matrix} (503),
{bf:sub() must hold 0 and 1, with one} {bf:row per subtotal and one column}
{bf:per cell (# x #)} (503), {bf:subtotals need bsub() (values) and}
{bf:sub() (cells)} (198), {bf:reports() must be huber, gls or}
{bf:bounded, conflict() must be error} {bf:or rescale} (198),
{bf:doubt() must hold one or two} {bf:numbers from 0 to 0.5} (198){p_end}
{pmore}
Check the size and values of the option. A standard error is 0 (exact) or
between 1e-100 and 1e+100, because its square is needed. The absolute value of
a subtotal cannot exceed 1e+200.{p_end}

{phang}
{bf:subtotals with standard errors,} {bf:and subtotals or bounds together}
{bf:with uncertain totals, need at} {bf:least one earlier table in}
{bf:history(): without it the size of} {bf:the update errors is unknown} (198),
{bf:... need a known older cell or one} {bf:more earlier table: ...}
(198){p_end}
{pmore}
The size of the update errors is unknown, so their weight against the other
errors is, too. It is learned from {cmd:history()}; if no cell of the older
table is known, this takes two earlier tables. Give them, or state the
subtotals (and totals) as exact.{p_end}

{phang}
{bf:exact subtotal # contradicts the} {bf:totals or the other exact}
{bf:subtotals} (459), {bf:no table meets the exact totals,}
{bf:exact subtotals and bounds} (459){p_end}
{pmore}
Give a standard error to the figures that may be wrong, or widen the
bounds.{p_end}

{phang}
{bf:grand totals of different sign} {bf:cannot be rescaled} (459),
{bf:the grand totals of the older} {bf:table and of the new totals must}
{bf:have the same sign} (459){p_end}
{pmore}
The growth of the totals must be a positive factor. Check the totals.{p_end}

{phang}
{bf:the (exact) totals of a separate} {bf:block of the table disagree}
(459){p_end}
{pmore}
The zeros divide the table into blocks without common cells, and the totals of
one block do not agree. Check them or give them standard errors.{p_end}

{phang}
{bf:row/column # has no free cell but} {bf:a nonzero exact total} (459),
{bf:row/column # cannot reach the} {bf:total # with cells of one sign}
(459){p_end}
{pmore}
The zeros and signs of the older table do not allow this total. Check the table
and the total.{p_end}

{phang}
{bf:the total of row/column # is lost} {bf:in the rounding of much larger}
{bf:totals: state a smaller standard} {bf:error for it} (459){p_end}
{pmore}
The other totals are larger by so many orders that the estimate of this total
has no correct digit. With a smaller standard error it stays close to its
reported value.{p_end}

{phang}
{bf:bounds contradict the sign of a cell} (459){p_end}
{pmore}
Cells keep their sign, so a bound must leave room for it.{p_end}

{phang}
{bf:arow() and acol() have different sums} (459),
{bf:arow() and acol() disagree with} {bf:the known cells of ival()} (459),
{bf:ival() is complete, but its sums} {bf:differ from arow() and acol()}
(459){p_end}
{pmore}
The totals of the older table are exact and must agree with each other and with
its known cells. For a complete {cmd:ival()} leave them out.{p_end}

{phang}
{bf:the missing cells cannot meet the} {bf:totals arow() and acol() with the}
{bf:signs of the last earlier table;} {bf:supply a cell that changed its}
{bf:sign} (459){p_end}
{pmore}
The signs of missing cells come from the last earlier table. Give the value of
a cell that changed its sign.{p_end}

{phang}
{bf:the last earlier table cannot be} {bf:updated to the older totals}
{bf:(igras_balance: error #)} (#){p_end}
{pmore}
GRAS failed for the reason given. Check the zeros and signs of this
table.{p_end}

{phang}
{bf:tmpinvi is not used here: remove} {bf:its options, blocks,}
{bf:preestimation() and} {bf:postestimation()} (198),
{bf:update needs missing cells in ival()} (198){p_end}
{pmore}
The older table is complete, or it is completed from an earlier table, so the
first stage of version 1.0 is not called.{p_end}

{phang}
{bf:the weights of the subtotals did} {bf:not settle} (430){p_end}
{pmore}
More than 1,000 rounds. Use {cmd:reports(gls)} and check the subtotals.{p_end}

{phang}
{bf:subtotal # is too far from the} {bf:table to be used: check its value}
{bf:and its unit} (459), {bf:doubt: subtotal # is too far from}
{bf:the table, check its value and its} {bf:unit} (459),
{bf:doubt: the standard error of} {bf:subtotal # is too large for the}
{bf:table, check its value and its} {bf:unit} (459){p_end}
{pmore}
The distance or the standard error is too large for the calculation. Check that
the subtotal and its standard error are in the same unit as the table.{p_end}

{phang}
{bf:doubt: more than 10 subtotals} {bf:report the same sum of cells, or}
{bf:sums that exact totals and} {bf:subtotals tie together} (198){p_end}
{pmore}
The number of explanations doubles with every further report of the same sum.
Combine some of these reports into one before the call.{p_end}

{phang}
{bf:Note: the grand totals differ by #} {bf:standard errors of their}
{bf:difference: all stated standard} {bf:errors of the totals were}
{bf:multiplied by #}{p_end}
{pmore}
The two sums differ by more than the stated errors allow. The stated errors are
too small, or a total is wrong.{p_end}

{phang}
{bf:Note: standard errors rest on #} {bf:earlier updates instead of 3},
{bf:Note: no earlier update can be} {bf:judged: no standard errors},
{bf:Note: earlier table # could not be} {bf:updated to the next one and was}
{bf:left out}{p_end}
{pmore}
Less history than the method can use. The standard errors are less certain or
missing.{p_end}

{phang}
{bf:Note: the last earlier table} {bf:predicts the older table without}
{bf:error: phi was set to its lower} {bf:limit},
{bf:Note: an earlier table predicts} {bf:the next one without error: phi}
{bf:was set to its lower limit}{p_end}
{pmore}
There are no update errors to learn from, for example because one table was
computed from the other.{p_end}

{phang}
{bf:Note: no known older cell and no} {bf:earlier update tells the size of}
{bf:the update errors: phi is unknown}{p_end}
{pmore}
All cells of the older table are missing, and there is only one earlier table.
Give a second one if you have it.{p_end}

{phang}
{bf:Note: the missing cells were} {bf:filled in by TMPinvi ...: no}
{bf:standard errors}, {bf:Note: the earlier tables were not}
{bf:used: they need arow() and acol()}{p_end}
{pmore}
Give the totals of the older table ({cmd:arow()}, {cmd:acol()}) and
{cmd:history()}.{p_end}

{phang}
{bf:Note: subtotals and updated table} {bf:disagree more than the standard}
{bf:errors allow, most of all for} {bf:subtotal #: ...}{p_end}
{pmore}
The subtotals contradict the updated table. A subtotal or a total may be wrong,
standard errors may be too small, or the cells have really changed. Check the
source of the named subtotal first. {cmd:doubt} enlarges the standard errors
where the answer is open.{p_end}

{phang}
{bf:Note: doubtful subtotals (report} {bf:or table wrong with a probability}
{bf:above 50%): ...}{p_end}
{pmore}
Only with {cmd:doubt}. Either the report or the updated table is probably wrong
there; {cmd:p_report} and {cmd:p_table} say how probable each is. A person
should look at these figures.{p_end}

{phang}
{bf:Note: doubt: there is no subtotal} {bf:with a standard error, nothing was}
{bf:changed}{p_end}
{pmore}
{cmd:doubt} judges only subtotals with a standard error. Totals and exact
subtotals are taken as right.{p_end}

{phang}
{bf:Note: doubt: too many subtotals} {bf:depend on each other to add up all}
{bf:patterns of wrong figures, the} {bf:probabilities are approximate}{p_end}
{pmore}
Only the most probable combinations of wrong figures were used. {cmd:p_report},
{cmd:p_table} and the standard errors are approximate; the table is not
affected.{p_end}

{marker limitations}{...}
{title:Limitations}

{phang2}{c -} {bf:Totals, not accuracy.} A balanced table meets its totals;
it is not therefore a better estimate of the true table.{p_end}
{phang2}{c -} {bf:Ungrouped equality totals.} Inequality and grouped totals
are not supported.{p_end}
{phang2}{c -} {bf:Bounds are checked only.} Only fixed cells and an exact
zero diagonal are imposed during balancing, unless an option of version
2.0 is used.{p_end}
{phang2}{c -} {bf:Zeros cannot become nonzero.} A total that needs a cell
that is zero in the seed cannot be met.{p_end}
{phang2}{c -} {bf:Relative tolerance.} Small totals of large cells are met
only to the precision of the cells.{p_end}
{phang2}{c -} {bf:Slow convergence.} Nearly decomposable tables can need
many thousands of sweeps.{p_end}

{pstd}
With the options of version 2.0:

{phang2}{c -} {bf:Stated errors.} The standard errors and intervals are valid
only if the stated standard errors of the totals and subtotals are. Byron
(1978) doubted the meaning of such standard errors if the reliabilities are
guesses.{p_end}
{phang2}{c -} {bf:Approximation.} The standard errors come from a linear
approximation of GRAS and from at most three earlier updates. The estimates of
steps 2 and 4 are optimal only for this linearized model with known
variances.{p_end}
{phang2}{c -} {bf:Gross errors.} {cmd:reports(gls)} is sensitive to a wrong
subtotal. {cmd:reports(huber)} is less sensitive but not immune, and its
standard errors are approximate, because the final weights are treated as
known. {cmd:reports(bounded)} limits the harm of a precise wrong subtotal
further, but a right one that shows a real change of the cells loses weight in
the same way, and it does not help where two subtotals contradict each other. A
subtotal with the standard error 0 has no limit. These settings concern the
subtotals only: a wrong total is noticed only if the two grand totals disagree
or if the subtotals contradict the updated table.{p_end}
{phang2}{c -} {bf:Doubt.} {cmd:doubt} does not make the table more exact. It
does not see a wrong subtotal near the updated table, it believes two subtotals
with the same mistake, and its probabilities are rough.{p_end}
{phang2}{c -} {bf:Cells at a limit} have no standard error and no
interval.{p_end}
{phang2}{c -} {bf:Earlier tables} must be complete, have the same rows and
columns and be equally spaced in time. If none of the earlier updates has an
error, {it:a} = {it:b} = 0, and the standard errors contain only the errors of
the totals and subtotals.{p_end}
{phang2}{c -} {bf:Length of the update.} The standard errors are meant for a
new table that is about as far from the older one as the earlier tables are
from each other. In a test with yearly tables the 95% intervals of the cells
held in 91% of the cases for a new table three years away and in 86% for five
years. Earlier tables as far apart as the new one did not help: the intervals
held in 97 to 98% of the cases, but they were two to three times as wide, and
the table did not become more exact.{p_end}
{phang2}{c -} {bf:Signs and zeros} are those of the older table and do not
change.{p_end}
{phang2}{c -} {bf:Small units.} The tolerance of GRAS is relative to at least
1. Tables whose cells are far below 1 need larger units or a smaller
{cmd:grastolerance()}.{p_end}

{marker certification}{...}
{title:Certification}

{pstd}
The dataset {cmd:igras_checks.dta} contains the inputs and expected
results of 233 calls. The variable {cmd:suite} identifies the set of
checks and {cmd:test_id} the call. Run {cmd:igras_certification.do}
in an empty session with the package directory on the ado path.
{p_end}

{marker whatsnew}{...}
{title:What's new in version 2.3.0}

{pstd}
{helpb igras_dynamic} estimates the changes in related cells from earlier
tables. It allows a cell to become zero, take a nonzero value or change
sign. The current row and column totals must be exact. For each proposed
measurement, the command also gives the expected reduction in WAPE
per unit of cost.{p_end}

{pstd}
{cmd:igras} keeps the results of both stages. A replay shows the balanced
table, and {cmd:estat balance} and {cmd:estat change} describe the
balancing. {cmd:igras, firststage} replays the estimates of
{helpb tmpinvi}, {cmd:igras, firststage(}{it:name}{cmd:)} stores them
after the fit, and the other {cmd:estat} subcommands are passed to
{cmd:tmpinvi}. The new stored results are {cmd:e(X_first)},
{cmd:e(gras_brow)}, {cmd:e(gras_bcol)}, {cmd:e(seed_cmdline)} and, also
after {cmd:noimpute}, {cmd:e(estat_cmd)}.{p_end}

{title:What's new in version 2.2.0}

{pstd}
{helpb igras_bayes} combines prior information with reports on totals and
subtotals. The estimate minimizes posterior expected WAPE subject to the
exact reports, signs and bounds. For completion and GRAS in blocks without
a posterior calculation, use {helpb igras_reduced}.{p_end}

{title:What's new in version 2.1.0}

{pstd}
Version 2.1.0 adds two options for subtotals that may be wrong. The default
settings are the same: calls without the new options return the same tables and
the same standard errors as version 2.0.2. Only some intervals are shorter,
because they now end at zero or at a bound, and an error with very precise
subtotals that contradict each other is corrected.

{p 8 10 2}
- {bf:Doubtful subtotals} ({cmd:doubt}). If a subtotal and the updated table
are far apart, one of the two is probably wrong. With this option the standard
errors also cover the doubt which one it is, and every subtotal gets two
probabilities: that the report is wrong and that the table is wrong there. The
table does not change. The option is off by default.{p_end}
{p 8 10 2}
- {bf:{cmd:reports(bounded)}.} This third setting for the weights of the
subtotals limits the pull of a subtotal that is more precise than the updated
table more strictly than {cmd:reports(huber)}.{p_end}
{p 8 10 2}
- {bf:A new note.} If the subtotals contradict the updated table more than all
standard errors allow, a note names the subtotal with the largest distance in
standard errors, given all others.{p_end}
{p 8 10 2}
- {bf:Intervals.} The interval of a cell no longer crosses zero or a bound,
because the sign of the cell is known. The standard errors are the same.{p_end}
{p 8 10 2}
- {bf:Very precise subtotals.} If subtotals with very small standard errors
contradict each other, their large forces hold each other. The rounding of
these numbers moved the table, or the call stopped because the weights did not
settle. Both are corrected.{p_end}
{p 8 10 2}
- {bf:Units and exact sums.} With {cmd:reports(huber)} a subtotal in a wrong
unit could give a misleading message about the exact totals. The call now names
the subtotal if its distance or standard error is too large for the
calculation. The absolute value of a subtotal cannot exceed 1e+200. Exact
subtotals of very different sizes keep their values and have zero standard
errors.{p_end}
{p 8 10 2}
- {bf:Level.} {cmd:level()} takes every value between 0 and 100, before only 10
to 99.99.{p_end}
{p 8 10 2}
- {bf:Speed.} The exact sums of the balancing are calculated for all rows at
once. The results are the same; large tables need less time.{p_end}
{p 8 10 2}
- {bf:Documentation.} The new section "Doubtful subtotals", how to get standard
errors from past revisions, and what the standard errors mean if the new table
is several years away.{p_end}

{title:What's new in version 2.0.2}

{pstd}
Version 2.0.2 corrects errors that further tests of version 2.0.0 have found.
The method and the options are the same, and calls that version 2.0.0 solved
correctly return the same results up to rounding. The errors concerned rare
tables, most of them with very small numbers beside very large ones or with
very precise figures beside uncertain ones. There is no version 2.0.1.

{p 8 10 2}
- {bf:Very small numbers beside very} {bf:large ones.} Small known cells, small
uncertain totals and small totals of earlier tables could be taken for rounding
noise: they were set to zero, or the call stopped with an error. Now every
number is judged by the size of its own cell, row or column. For known cells
this also concerns calls written for version 1.0.{p_end}
{p 8 10 2}
- {bf:Very precise figures.} If subtotals or totals with very small standard
errors depended on each other, or if a bound lay beside such a subtotal, the
weights could be wrong, or the call stopped although there was a solution. Step
4 now keeps errors apart that differ by many orders of size.{p_end}
{p 8 10 2}
- {bf:Bounds and exact totals.} If a bound contradicted exact totals by less
than about one millionth of the cell, the cell was moved to the bound, and the
total was missed without a message. Now the call stops, unless the difference
is only rounding.{p_end}
{p 8 10 2}
- {bf:Missing cells of the older table.} In rare cases the search for them
stopped although there was a solution. A new algorithm finds it. Small rounding
differences between the totals of the older table and separate groups of
missing cells no longer stop the call. If no cell of the older table is known,
the size of the update errors comes from the update before; version 2.0.0 took
the last update as almost free of errors, so that uncertain subtotals had
hardly any weight.{p_end}
{p 8 10 2}
- {bf:Unknown totals.} If several totals have a very large standard error,
their estimates no longer lose digits.{p_end}
{p 8 10 2}
- {bf:Standard errors.} A cell that fills its row and its column almost alone
no longer counts for the variance law: its update error is only rounding noise.
If totals differ by many orders of size, small shares are no longer cut
off.{p_end}
{p 8 10 2}
- {bf:Inputs.} A matrix in place of a vector of totals, empty totals and
standard errors that cannot be squared give a clear message.{p_end}
{p 8 10 2}
- {bf:All variables.} {cmd:ival(*)} and {cmd:ival(_all)} stopped with an error
together with {cmd:get()}, {cmd:by}, {cmd:noimpute} or an option of version
2.0, because they also found the temporary variables of the program. Now they
work.{p_end}
{p 8 10 2}
- {bf:Documentation.} The new section "Rules in detail" has all rules of the
method, among them those that were missing: which totals count for their
growth, how the variance law is fitted, and the smallest size of a cell.{p_end}

{title:What's new in version 2.0.0}

{pstd}
Version 2.0.0 adds uncertain data and standard errors. Calls written for
version 1.0 return the same tables as before, up to rounding.

{p 8 10 2}
- {bf:Standard errors of the totals} ({cmd:serow()}, {cmd:secol()}). The totals
may disagree and are reconciled before the update.{p_end}
{p 8 10 2}
- {bf:Subtotals} ({cmd:bsub()}, {cmd:sesub()}, {cmd:sub()}). Known sums of any
cells, exact or with standard errors. With {cmd:reports(huber)} (default) a
subtotal that does not fit loses weight; with {cmd:reports(gls)} the stated
errors are taken literally.{p_end}
{p 8 10 2}
- {bf:Earlier tables} ({cmd:history()}). Their updates show how large the
errors are. Each cell, total and subtotal gets a standard error and an interval
({cmd:e(se)}, {cmd:e(lower)}, {cmd:e(upper)}, {cmd:e(rec_*)},
{cmd:level()}).{p_end}
{p 8 10 2}
- {bf:Totals of the older table} ({cmd:arow()}, {cmd:acol()}). Together with
earlier tables, the missing cells of the older table are completed to its own
totals.{p_end}
{p 8 10 2}
- {bf:{cmd:conflict(rescale)}} moves exact totals that disagree to their
mean.{p_end}
{p 8 10 2}
- {bf:Bounds} are imposed, not only checked, if one of the new options is
used.{p_end}
{p 8 10 2}
- {bf:Rounding noise of the first stage.} Values of at most 1e-12 times the
largest cell of the first-stage table are now set to zero, also in calls
written for version 1.0. Before, their sign could decide whether a call was
solved or stopped with an error.{p_end}
{p 8 10 2}
- {bf:Documentation.} A chapter on the new method with formulas and advice,
Example 9, new messages and limitations, and a longer bibliography.{p_end}

{title:What's new in version 1.0.4}

{pstd}
Version 1.0.4 changes the documentation only: the citation below points to
the entry of {cmd:igras} in RePEc. The results are those of version 1.0.2.

{title:What's new in version 1.0.2}

{p 8 10 2}
- Documentation and layout only; numerical results are unchanged.{p_end}
{p 8 10 2}
- Help files in the layout of the sibling commands, with a plain-language
account of imputation and GRAS, a worked example, runnable examples,
stored results, messages and limitations.{p_end}
{p 8 10 2}
- Sections on the relation to RAS and IPF and on applications, and an
example with an occupational mobility table.{p_end}
{p 8 10 2}
- Code wrapped at 79 columns; comments in US English.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
    Thanks for citing this software and the methods:

{p 8 8 2}
Bolotov, I. (2026). IGRAS: Stata module for Imputation-Initialized
    Generalized RAS. Available from
    {browse "https://ideas.repec.org/c/boc/bocode/s460101.html"}.

{p 8 8 2}
Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the
    GRAS method. Economic Systems Research, 25(3), 361-367. Available from
    {browse "https://doi.org/10.1080/09535314.2012.746645"}.

{p 8 8 2}
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13(21), 3476. Available from
    {browse "https://doi.org/10.3390/math13213476"}.

{marker references}{...}

{title:References}

{p 8 8 2}
Bacharach, M. (1965). Estimating nonnegative matrices from marginal data.
    International Economic Review, 6(3), 294-310. Available from
    {browse "https://doi.org/10.2307/2525582"}.

{p 8 8 2}
Bacharach, M. (1970). Biproportional Matrices and Input-Output Change.
    Cambridge University Press.

{p 8 8 2}
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step
    Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics,
    13(21), 3476. Available from
    {browse "https://doi.org/10.3390/math13213476"}.

{p 8 8 2}
Byron, R. P. (1978). The estimation of large social account matrices. Journal
    of the Royal Statistical Society. Series A (General), 141(3), 359-367.
    Available from {browse "https://doi.org/10.2307/2344807"}.

{p 8 8 2}
de la Torre Cuevas, F., Pereira López, X., & López Iglesias, E. (2024). A new
    alternative for matrix balancing under conflicting information. Economic
    Systems Research, 36(2), 265-291. Available from
    {browse "https://doi.org/10.1080/09535314.2023.2170217"}.

{p 8 8 2}
Deming, W. E., & Stephan, F. F. (1940). On a least squares adjustment of a
    sampled frequency table when the expected marginal totals are known. The
    Annals of Mathematical Statistics, 11(4), 427-444. Available from
    {browse "https://doi.org/10.1214/aoms/1177731829"}.

{p 8 8 2}
Fernandez-Vazquez, E. (2026). Balancing matrices with both positive and
    negative entries: A generalized cross-entropy solution. Economic Systems
    Research, 38(4), 570-583. Available from
    {browse "https://doi.org/10.1080/09535314.2026.2710608"}.

{p 8 8 2}
Glass, D. V. (Ed.). (1954). Social Mobility in Britain. Routledge & Kegan Paul.

{p 8 8 2}
Golan, A., Judge, G., & Robinson, S. (1994). Recovering information from
    incomplete or partial multisectoral economic data. The Review of Economics
    and Statistics, 76(3), 541-549. Available from
    {browse "https://doi.org/10.2307/2109978"}.

{p 8 8 2}
Goodman, L. A. (1979). Simple models for the analysis of association in
    cross-classifications having ordered categories. Journal of the American
    Statistical Association, 74(367), 537-552. Available from
    {browse "https://doi.org/10.1080/01621459.1979.10481650"}.

{p 8 8 2}
Harrison, P. J., & Stevens, C. F. (1976). Bayesian forecasting. Journal of the
    Royal Statistical Society. Series B (Methodological), 38(3), 205-228.
    Available from
    {browse "https://doi.org/10.1111/j.2517-6161.1976.tb01586.x"}.

{p 8 8 2}
Huang, W., Kobayashi, S., & Tanji, H. (2008). Updating an input-output matrix
    with sign-preservation: Some improved objective functions and their
    solutions. Economic Systems Research, 20(1), 111-123. Available from
    {browse "https://doi.org/10.1080/09535310801892082"}.

{p 8 8 2}
Huber, P. J. (1964). Robust estimation of a location parameter. The Annals of
    Mathematical Statistics, 35(1), 73-101. Available from
    {browse "https://doi.org/10.1214/aoms/1177703732"}.

{p 8 8 2}
Junius, T., & Oosterhaven, J. (2003). The solution of updating or regionalizing
    a matrix with both positive and negative entries. Economic Systems
    Research, 15(1), 87-96. Available from
    {browse "https://doi.org/10.1080/0953531032000056954"}.

{p 8 8 2}
Lenzen, M., Gallego, B., & Wood, R. (2009). Matrix balancing under conflicting
    information. Economic Systems Research, 21(1), 23-44. Available from
    {browse "https://doi.org/10.1080/09535310802688661"}.

{p 8 8 2}
McNeil, S., & Hendrickson, C. (1985). A regression formulation of the matrix
    estimation problem. Transportation Science, 19(3), 278-292. Available from
    {browse "https://doi.org/10.1287/trsc.19.3.278"}.

{p 8 8 2}
Mínguez, R., Oosterhaven, J., & Escobedo, F. (2009). Cell-corrected RAS method
    (CRAS) for updating or regionalizing an input-output matrix. Journal of
    Regional Science, 49(2), 329-348. Available from
    {browse "https://doi.org/10.1111/j.1467-9787.2008.00594.x"}.

{p 8 8 2}
Mosteller, F. (1968). Association and estimation in contingency tables. Journal
    of the American Statistical Association, 63(321), 1-28. Available from
    {browse "https://doi.org/10.1080/01621459.1968.11009219"}.

{p 8 8 2}
Robinson, S., Cattaneo, A., & El-Said, M. (2001). Updating and estimating a
    social accounting matrix using cross entropy methods. Economic Systems
    Research, 13(1), 47-64. Available from
    {browse "https://doi.org/10.1080/09535310120026247"}.

{p 8 8 2}
Stone, R. (1961). Input-Output and National Accounts. Organisation for European
    Economic Co-operation.

{p 8 8 2}
Stone, R., Champernowne, D. G., & Meade, J. E. (1942). The precision of
    national income estimates. The Review of Economic Studies, 9(2), 111-125.
    Available from {browse "https://doi.org/10.2307/2967664"}.

{p 8 8 2}
Taplin, R. H., & Raftery, A. E. (1994). Analysis of agricultural field trials
    in the presence of outliers and fertility jumps. Biometrics, 50(3),
    764-781. Available from {browse "https://doi.org/10.2307/2532790"}.

{p 8 8 2}
Temursho, U., Oosterhaven, J., & Cardenete, M. A. (2021). A multi-regional
    generalized RAS updating technique. Spatial Economic Analysis, 16(3),
    271-286. Available from
    {browse "https://doi.org/10.1080/17421772.2020.1825782"}.

{p 8 8 2}
Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS
    method. Economic Systems Research, 25(3), 361-367. Available from
    {browse "https://doi.org/10.1080/09535314.2012.746645"}.

{p 8 8 2}
van der Ploeg, F. (1984). Generalized least squares methods for balancing large
    systems and tables of national accounts. Review of Public Data Use, 12(1),
    17-33.
