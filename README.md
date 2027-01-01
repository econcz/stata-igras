# igras

Imputation-Initialized Generalized RAS (iGRAS): the missing cells of a table are estimated by [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) and the whole table is then balanced to its row and column totals by generalized RAS (GRAS), keeping its zeros and the signs of its cells.

[SSC](https://ideas.repec.org/c/boc/bocode/s460101.html) · [Conda](https://anaconda.org/ilyabolotov/stata-igras) · [Releases](https://github.com/econcz/stata-igras/releases) · [License](#license)

This page is the help file of the command (`help igras` in Stata). Underlined letters in the names of options are the shortest abbreviation.

**Further pages:** [Monte Carlo comparison of all versions and tests on published use tables](MONTECARLO.md) · [Bayesian estimation and reduced models](BAYES.md) · [Dynamic estimation](DYNAMIC.md)

**Imputation stage:** convex least squares programming with prior information (CLSP-PI) is documented in the README of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi#readme), the command called by `igras`, and in those of the underlying estimators [`clsp`](https://github.com/econcz/stata-clsp#readme) and [`clspl2`](https://github.com/econcz/stata-clspl2#readme).

## Contents

[Installation](#installation) · [Requirements](#requirements) · [Syntax](#syntax) · [Description](#description) · [Methods](#methods) · [Uncertain totals, subtotals and standard errors (version 2.0)](#uncertain-totals-subtotals-and-standard-errors-version-20) · [Postestimation](#postestimation) · [Remarks](#remarks) · [Examples](#examples) · [Stored results](#stored-results) · [Warnings and troubleshooting](#warnings-and-troubleshooting) · [Limitations](#limitations) · [Certification](#certification) · [What's new in version 2.3.0](#whats-new-in-version-230) · [What's new in version 2.2.0](#whats-new-in-version-220) · [What's new in version 2.1.0](#whats-new-in-version-210) · [What's new in version 2.0.2](#whats-new-in-version-202) · [What's new in version 2.0.0](#whats-new-in-version-200) · [What's new in version 1.0.4](#whats-new-in-version-104) · [What's new in version 1.0.2](#whats-new-in-version-102) · [Author](#author) · [References](#references) · [License](#license)

## Installation

From SSC, in Stata:

```stata
ssc install igras, replace
```

From Conda, in a terminal:

```sh
conda install -c ilyabolotov stata-igras
```

Then add the folder of the package to the search path of Stata, with the path of the Conda environment in place of `prefix`:

```stata
adopath ++ "prefix/share/stata/ado"
```

Or copy the files of the [latest release](https://github.com/econcz/stata-igras/releases/latest) into a folder on the `adopath`, e.g., the PERSONAL folder. The version on SSC can be older than the one here.

## Requirements

Stata 16 or later.

[`tmpinvi`](https://github.com/econcz/stata-tmpinvi) (version **2.1.0** or later) for the imputation, with [`tmpinvl2`](https://github.com/econcz/stata-tmpinvl2) (Mata, *α* = 1) or [`tmpinv`](https://github.com/econcz/stata-tmpinv) (Python) as the backend. Not needed with `noimpute`, which only balances, and with the options of version 2.0 if the older table is complete or is completed from earlier tables.

`igras_balance` (part of this package): the GRAS stage, which can also be used on its own for a matrix.

## Syntax

<pre><b>igras</b> {<b>full</b> | <i>block_rows block_cols</i>} [<i>if</i>] [<i>in</i>]<b>, brow(</b><b><i>vector</i></b><b>)</b> <b>bcol(</b><b><i>vector</i></b><b>)</b> [<i>options</i>]</pre>

<pre><b>igras</b> (replay of the balanced table)</pre>

<pre><b>igras,</b> <b><ins>first</ins></b><b>stage</b> [<b><ins>red</ins></b><b>uced(</b><b><i>#</i></b><b>)</b> <b>l2</b> | <b><ins>py</ins></b><b>thon</b>] (replay of the first stage)</pre>

<pre><b>igras,</b> <b><ins>first</ins></b><b>stage(</b><b><i>name</i></b><b>)</b> (store the first stage)</pre>

<pre><b>estat</b> <b><ins>bal</ins></b><b>ance</b> [<b>,</b> <b><ins>noli</ins></b><b>st</b> <b><ins>for</ins></b><b>mat(</b><b><i>%fmt</i></b><b>)</b>]</pre>

<pre><b>estat</b> <b><ins>ch</ins></b><b>ange</b> [<b>,</b> <b><ins>li</ins></b><b>st</b> <b><ins>for</ins></b><b>mat(</b><b><i>%fmt</i></b><b>)</b>]</pre>

<pre><b>estat</b> <i>subcommand</i> [<b>,</b> <i>options</i>] (postestimation of <b>tmpinvi</b>)</pre>

| Option | Description |
|:---|:---|
| **Problem definition** | |
| **full** \| *# #* | Model of the first stage: **full** – the full model (default); *# #* – a reduced model of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) with the given block dimensions (each at least 3). |
| <code>brow(<i>vector</i>)</code> | Row totals: a column vector (matrix) or a variable in the estimation sample (required). |
| <code>bcol(<i>vector</i>)</code> | Column totals: a row vector (matrix) or a variable (required). Exact totals must have the same grand total; totals with standard errors may disagree. |
| <code>ival(<i>varlist</i>)</code> | Prior table, one variable per column and one observation per row; a missing value is an unknown cell, not a structural zero. Known cells are soft observations in the first stage. With the options of version 2.0 it is the table of the older year. |
| **Stage 1 (imputation)** | |
| `l2` | Call [`tmpinvl2`](https://github.com/econcz/stata-tmpinvl2) (Mata, *α* = 1). |
| <code><ins>py</ins>thon</code> | Call [`tmpinv`](https://github.com/econcz/stata-tmpinv) (Python) regardless of `alpha()`. `alpha(1)` selects L2 unless `python` is specified. |
| <code><ins>first</ins>stage(<i>name</i>)</code> | Store the estimates of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) under a new name of at most 27 characters before posting the balanced table. Leave `_est_`*name* free. Requires an imputation. May not be combined with `by:`. The same can be done after the fit; see [**Postestimation**](#postestimation). |
| *tmpinvi_options* | Other options of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) (e.g. `r()`, `alpha()`, `preestimation()`, `postestimation()`, `ilowerbound()`, `iupperbound()`, `loop`), passed unchanged to its single call. `i()` and `j()` other than 1, `slackvars()`, `z()` and `symmetric` are not allowed. |
| <code><ins>noimp</ins>ute</code> | Skip the first stage and balance the complete table in `ival()` itself (pure GRAS); [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) is then not needed. |
| **Stage 2 (GRAS)** | |
| <code><ins>grastol</ins>erance(<i>#</i>)</code> | Relative stopping tolerance of GRAS in (0, 1); default **1e-10**. See *Precision* in [**Methods**](#methods). |
| <code><ins>grasiter</ins>ations(<i>#</i>)</code> | Maximum number of GRAS sweeps; default **1000**. |
| <code><ins>lower</ins>bound(<i>numlist</i>)</code> | Lower bounds: one for all cells or one per cell, row by row; a dot is unbounded. Passed to the first stage and checked after balancing; with the options of version 2.0 imposed on the new table. |
| <code><ins>upper</ins>bound(<i>numlist</i>)</code> | Upper bounds, as `lowerbound()`. Equal finite bounds fix a cell in both stages. |
| <code><ins>exact</ins>diagonal</code> | Fix the diagonal at zero in both stages. |
| **Uncertain totals, subtotals and earlier tables (version 2.0)** | |
| <code>arow(<i>vector</i>)</code> <code>acol(<i>vector</i>)</code> | Row and column totals of the older table in `ival()`. Give them if `ival()` has missing cells and `history()` is given: without them the cells are filled in as in version 1.0 and the earlier tables are not used. A complete `ival()` has its own totals. |
| <code>serow(<i>vector</i>)</code> <code>secol(<i>vector</i>)</code> | Standard errors of the new totals, in the units of the table; one number for all is enough. 0 or no option means exact. |
| <code>bsub(<i>vector</i>)</code> | Subtotals: known sums of some cells of the new table. |
| <code>sesub(<i>vector</i>)</code> | Standard errors of the subtotals; one number for all is enough. 0 or no option means exact. |
| <code>sub(<i>matrix</i>)</code> | Cells of each subtotal: one row per subtotal and one column per cell (row by row, as in `lowerbound()`), with 1 for the cells that belong to it and 0 for the others. |
| <code><ins>hist</ins>ory(<i>matrices</i>)</code> | Earlier complete tables with the same rows and columns, oldest first and equally spaced in time; the last one is one step before `ival()`. The last three are used. |
| <code><ins>report</ins>s(<i>huber &#124; gls &#124; bounded</i>)</code> | Weights of the subtotals with standard errors. With `huber` (default) a subtotal that is far from the rest of the information loses weight; with `gls` the stated standard errors are taken literally; `bounded` (version 2.1) also limits the pull of very precise subtotals. |
| <code><ins>confl</ins>ict(<i>error &#124; rescale</i>)</code> | What to do if all totals are exact but their two sums differ: stop with an error (default), or move both sums to their mean. |
| <code><ins>lev</ins>el(<i>#</i>)</code> | Level of the intervals in percent, between 0 and 100; default `level(95)` or as set by `set level`. |
| `doubt` or <code>doubt(<i># &#91;#&#93;</i>)</code> | The standard errors also cover the doubt whether a subtotal or the updated table is wrong where the two are far apart (version 2.1); the table does not change. `doubt` alone sets the prior probabilities of a wrong report and of a wrong sum of the table to .02 and .02. Two numbers from 0 to 0.5 replace them, one number replaces both; 0 means that this figure is never wrong. |
| | In `arow()` to `sesub()` a *vector* is a matrix, a variable in the estimation sample or the numbers themselves, for example `serow(4 3 1)`. These options start the four steps of **Uncertain totals, subtotals and standard errors**. |
| **Output** | |
| <code>get(<i>stub &#124; namelist</i>)</code> | Export the balanced columns to new variables *stub*1, *stub*2, ... (or one name per column) after success. |
| `double` | Store the exported variables as `double`. |
| <code><ins>up</ins>date</code> | Fill only the missing cells of existing variables; the observed values may then break the totals of the export. |
| `replace` | Overwrite the selected observations of existing variables. |
| `force` | Allow nonconformable matrices. Requires `get()`. |
| <code><ins>for</ins>mat(<i>%fmt</i>)</code> | Numeric *format* of new variables. Requires `get()`. |

`by` is allowed; `weight`s are not allowed.

See [**Postestimation**](#postestimation) for features available after estimation.

## Description

`igras` completes and balances tables with known row and column totals, such as input-output tables, supply and use tables, social accounting matrices and transaction matrices. It works in two stages: [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) first estimates the missing cells of a table (the *seed*), and the generalized RAS method (GRAS) of Temurshoev, Miller and Bouwmeester (2013) then rescales the whole seed so that it meets the totals exactly within a tolerance, keeping its zeros and the signs of its cells. Version 2.3.0 implements the methodology of version 2.3.0 of the Python package **pyigras**.

Version 2.0 also works with uncertain data. The new totals may have standard errors and may disagree, sums of some cells (*subtotals*) may be known, and tables of earlier years show how much such tables change. iGRAS reconciles this information, updates the table and, if earlier tables are given, returns a standard error and an interval for every cell, total and subtotal (see **Uncertain totals, subtotals and** **standard errors**). Version 2.1 adds the option `doubt` for subtotals that may be wrong. Calls written for version 1.0 return the same tables as before, up to rounding.

**In plain terms.** You have a table whose row and column totals are known, but some cells are missing or out of date.

1. **Stage 1 (imputation)** guesses the missing cells from the totals and the cells you know: TMPinvi finds the table that comes closest to the totals and to your known cells at the same time. The result, the seed `e(X_seed)`, is complete, but its totals are usually not exactly right.
2. **Stage 2 (GRAS)** makes the totals exact. It goes through the rows one by one and stretches or shrinks each row so that it adds up to its total: the positive cells are multiplied by one factor and the negative cells are divided by the same factor. Then it does the same for the columns. Fixing the columns spoils the rows a little, so it repeats rows and columns (one round is a *sweep*) until every row and column is within the tolerance. The result is `e(X)`.

Three properties matter most in practice:

- **The pattern of the seed is preserved.** GRAS only rescales cells: an empty cell stays empty, and no cell changes its sign. Large cells absorb larger changes than small ones.
- **Every cell moves in proportion.** The balanced table is a row factor times a column factor times the seed cell (divided by them for negative cells), so the relative structure within each row and column is kept as far as the totals allow.
- **The totals are met, the seed is not reproduced.** If the seed and the totals disagree a lot, the balanced cells may be far from the seed; GRAS does not say which of them is right.

**An example.** Take the observed cells (2.59, -2.53, 3.59) in row 1 and (., -4.91, .) in row 2, row totals (8.9, -6.2) and column totals (5.4, -6, 3.3). The TMPinvi seed with `r(1)` is (4, -1.21, 5 \\ 1.1, -5, -2): it fills the two unknown cells, but row 1 adds up to 7.79 instead of 8.9. GRAS returns (4.4, -1, 5.5 \\ 1, -5, -2.2), which meets every total. Row 1, for instance, has the positive mass 9 and the negative mass 1.21: its factor *z* solves 9*z* - 1.21/*z* = 8.9, and the column sweeps that follow refine the factors until all totals hold.

## Methods

**The two stages.** Stage 1 calls [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) exactly once per sample, with the totals, the prior `ival()` and all solver options passed through unchanged. Its fitted table becomes `e(X_seed)`, with values of at most 1e-12 times the largest cell set to zero: they are rounding noise, and their sign could otherwise decide whether a call is solved. A known cell that is itself that small is kept. The stage 1 results of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) remain in `e()`. Stage 2 applies `igras_balance` once to the whole fitted table, observed and imputed cells alike. The `preestimation()` hook precedes the evaluation of the `ilowerbound()` and `iupperbound()` string scalars; `postestimation()` and `loop` refer to the solver fit.

**Notation.** Let **A** = (*a_ij*) be the *m* × *n* seed, **u** the row totals and **v** the column totals, with sum(**u**) = sum(**v**). A cell is *fixed* if its lower and upper bounds coincide, *l_ij* = *h_ij* = *c_ij* (`exactdiagonal` sets *c_ii* = 0); the other cells form the free set *F*. The free cells are split into *p_ij* = max(*a_ij*, 0) and *n_ij* = max(-*a_ij*, 0), and the residual targets are *u\~\_i* = *u_i* - (sum of the fixed cells of row *i*) and *v\~\_j* likewise.

**Problem.** GRAS (Temurshoev, Miller and Bouwmeester 2013) seeks row multipliers *r_i* &gt; 0 and column multipliers *s_j* &gt; 0 such that

> *x_ij* = *r_i* *s_j* *p_ij* - *n_ij* / (*r_i* *s_j*) for (*i*,*j*) in *F*, and *x_ij* = *c_ij* otherwise,

meets every row total *u_i* and every column total *v_j*. The solution minimizes the information loss sum |*a_ij*| *z_ij* ln(*z_ij*/e) over the ratios *z_ij* = *x_ij*/*a_ij* subject to the totals; hence *x_ij* = 0 whenever *a_ij* = 0, and every free cell keeps its sign.

**Algorithm.** Each sweep consists of a row step and a column step. In the row step, with *P_i* and *N_i* the sums of *p_ij* and *n_ij* in row *i*, the factor *rho_i* &gt; 0 is the positive root of *P_i rho* - *N_i*/*rho* = *u\~\_i*,

> *rho_i* = (*u\~\_i* + sqrt(*u\~\_i*^2 + 4 *P_i* *N_i*)) / (2 *P_i*) if *P_i* &gt; 0, and *rho_i* = -*N_i*/*u\~\_i* if *P_i* = 0,

and the cells are updated as *p_ij* &lt;- *rho_i* *p_ij* and *n_ij* &lt;- *n_ij*/*rho_i*. The column step is the same with the column sums, the targets *v\~\_j* and factors *sigma_j*. A row or column is feasible only if its free cells can reach the residual target with their signs (*u\~\_i* &gt; 0 requires *P_i* &gt; 0, *u\~\_i* &lt; 0 requires *N_i* &gt; 0, and a line without free nonzero cells requires a zero residual target); otherwise the problem is rejected before the first sweep.

**Stopping rule.** For each row, the gap is *e_i* = |sum_j *x_ij* - *u_i*| and the scale *w_i* = max(1, |*u_i*|, max over free cells |*x_ij*|), and likewise for each column. The iterate is accepted when *e* &lt;= *tau* *w* for every row and column, *tau* being the tolerance. The test is made on the seed (sweep 0) and after every completed sweep, in unrounded double precision; the reported error is max *e*/*w*, and a run that has not met the test after the sweep limit is an error. The returned table therefore satisfies the totals within *tau* *w*, not exactly.

**Precision.** The test is made at the start (sweep 0) and after every completed sweep, on unrounded values. A row or column is accepted when its absolute gap is at most `grastolerance()` times its scale: the largest of 1, the absolute target and the largest absolute free cell of that row or column (fixed cells do not count). The tolerance is therefore relative to the size of the data. **A small net total of large cells can be missed completely or have the opposite sign**, even when the supplied table is returned unchanged: with cells near 1e6 and a target near 0, the gap can reach about 1e-4 at the default 1e-10 and about 1 at 1e-6. A warning is displayed when a nonzero target is missed by at least its own size. Check `e(gras_row_error)` and `e(gras_col_error)` against the precision you need. A looser tolerance such as `grastolerance(1e-6)` needs fewer sweeps; tolerances below about 1e-14 may be unattainable in double precision. The tolerance is read at double precision; GRAS tolerance and sweeps are independent of the solver's `tolerance()` and `iterationlimit()`.

**Relation to RAS and iterative proportional fitting.** For a nonnegative seed, GRAS reduces to the classical RAS method of input-output analysis (Stone 1961; Bacharach 1970), which is the same algorithm as iterative proportional fitting (IPF) in statistics (Deming and Stephan 1940). The solution is then the biproportional table diag(**r**) **A** diag(**s**): it minimizes the Kullback-Leibler divergence from the seed subject to the totals and preserves every cross-product (odds) ratio of the seed. This solution is unique, and the iteration reaches it if and only if the grand totals agree and no block of zero cells makes the totals unattainable (Bacharach 1965). Classical RAS fails for tables with negative entries, such as changes in inventories, net taxes on products, subsidies and the balancing items of social accounting matrices; Junius and Oosterhaven (2003) generalized it by treating the positive and negative parts separately, and Temurshoev, Miller and Bouwmeester (2013) gave the closed-form multipliers used here. `igras` adds a first stage: classical RAS and GRAS need a complete seed, whereas `igras` estimates the missing cells by TMPinvi from the totals and the observed cells before balancing.

**Applications.** Typical uses are the updating of input-output tables and social accounting matrices to the totals of a later year (pure GRAS with the base-year table as the seed); the completion of partially observed supply and use tables, regional tables and bilateral trade matrices; the regionalization or disaggregation of a national table; and the adjustment of contingency tables to known marginal distributions (raking). Pure GRAS is appropriate when a complete and trusted seed is available and only the totals have changed; the imputation stage is appropriate when cells are missing. In either case the balanced table reproduces the totals; its quality depends on the quality of the seed.

**Zeros, signs, fixed cells and bounds.** A zero cell of the seed stays zero, and free cells keep their signs. Equal finite bounds and `exactdiagonal` fix cells in both stages; other bounds are checked on the balanced table, not imposed. With the options of version 2.0 they are imposed in step 4 (see below). See `igras_balance` for the rounding safeguards.

**Pure GRAS.** With `noimpute` the complete table in `ival()` is balanced directly; its zeros are structural. Bounds, `exactdiagonal`, the GRAS controls, `get()` and `by:` still apply. Block dimensions, `i()`, `j()`, `update`, hooks and solver options are errors; `replace` overwrites existing export variables.

**Export.** `get()` writes the balanced columns after success; `update` fills only missing cells of existing variables (observed values may break the totals of the export); `replace` overwrites the selected observations. Neither changes `e(X)`. If a new estimation fails, `e()` is cleared so that neither a previous result nor an intermediate fit can be mistaken for the requested table.

## Uncertain totals, subtotals and standard errors (version 2.0)

This section describes the additions of versions 2.0 and 2.1. They start only if one of the options `arow()`, `acol()`, `serow()`, `secol()`, `bsub()`, `sesub()`, `sub()` or `history()` is given, or with `conflict(rescale)`; `reports()`, `level()` and `doubt` alone do not start them. All other calls run the code of version 1.0 and return the same tables up to rounding.

### What is new in plain terms

- You have a table of an older year and want the table of a new year. The new row and column totals are themselves estimates: they contain errors, and the two sets of totals may not even have the same sum. You may also know the sum of a few cells (a *subtotal*), for example from a survey, and you may have tables of the years before.
- Version 1.0 needs exact totals. Version 2.0 takes totals and subtotals with their standard errors and finds one table that takes all of them into account: a figure with a small standard error counts for more than a figure with a large one.
- It works in four steps: it completes the older table, reconciles the new totals, updates the table by GRAS and combines the result with the subtotals.
- A subtotal that is far from all other information loses weight, so that a wrong figure does less harm.
- If a subtotal and the updated table are far apart, the numbers alone cannot show which of the two is wrong. The option `doubt` (version 2.1) then makes the standard errors larger and returns the probabilities of both explanations.
- The earlier tables show how much such tables change from one year to the next. With them, each cell, total and subtotal gets a standard error and an interval.
- Use the new options if your totals are uncertain or disagree, if you know subtotals, or if you want to know how uncertain the cells are. If your totals are exact and you know nothing else, leave them out.

Example 9 in [**Examples**](#examples) shows all of this for a small table.

### The four steps

**Notation.** Tables are written as vectors of their cells, row by row: **a** is the older table (`ival()`) and **x** the unknown new one. The matrix **B** adds up the cells to the row and column totals, the matrix **L** (`sub()`) adds them up to the subtotals. A cell with a negative older value enters with its absolute value and with the opposite sign in **B** and **L**; a zero cell stays zero and takes no part. ' is the transpose, ^+ the pseudoinverse, diag(.) a diagonal matrix and |.| the absolute value of each cell. The symbols are independent of those in [**Methods**](#methods).

**Step 1: complete the older table.** If cells of the older table are missing, they are estimated first, so that the table meets its own totals (`arow()`, `acol()`). GRAS updates the last earlier table to these totals; its cells are the start values *q_e*. The estimates of the missing cells minimize sum_e (*z_e* - *q_e*)^2 / |*q_e*| subject to the older totals, while the known cells and the signs of the last earlier table are kept. A missing cell that is alone in its row or column follows directly from the total. Without earlier tables or without older totals, TMPinvi fills in the missing cells as in version 1.0. The result is the complete older table **z** (`e(X_seed)`).

**Step 2: reconcile the new totals.** **b** holds the reported totals (`brow()`, then `bcol()`), *s_k* is the standard error of total *k* (`serow()`, `secol()`; 0 means exact) and **S** = diag(*s_k*^2).

- *Check.* *d* is the sum of the row totals minus the sum of the column totals. If *d*^2 / sum_k *s_k*^2 is larger than 3.84 (= 1.96^2), the stated errors are too small for this gap. All *s_k*^2 are then multiplied by this ratio (`e(rec_factor)`), and a note says so.
- *What the last two tables show.* *tau_1*^2 and *tau_2*^2 are the variances of the logarithmic growth of the row totals and of the column totals from the last earlier table to the older one, weighted by size (`e(rec_tau_row)` and `e(rec_tau_col)` hold *tau_1* and *tau_2*); only totals that are positive in both years count. *phi* = sum_e (*a_e* - *f_e*)^2 / sum_e |*f_e*| (`e(rec_phi)`) is the size of the update errors: **f** is the GRAS update of the last earlier table to the older totals, and the sums run over the known cells.
- *Estimate.* **w** is |**z**| scaled to the mean of the two new grand totals, **m** = **B** **w**, **H** = **B** diag(**w**) **B**', **T** is the diagonal matrix with *tau_1*^2 for rows and *tau_2*^2 for columns, **V_0** = **H** **T** **H** + *phi* **H** and **Q** = (**V_0** + **S**)^+. The common growth *g* and the reconciled totals **b^** are

> *g* = **m**' **Q** **b** / (**m**' **Q** **m**), **b^** = *g* **m** + **V_0** **Q** (**b** - *g* **m**).

> In words: the new totals are expected to be the older ones times a common growth factor, with deviations as large as those seen before. The estimate lies between this expectation and the reported totals; the smaller the standard error of a total, the closer it stays to its reported value.

- *Special cases.* Exact totals that agree are not changed. Exact totals that disagree are an error, unless `conflict(rescale)` moves both grand totals to their mean. Without earlier tables nothing is known about growth (*tau* goes to infinity): the estimate then only closes the gap and spreads it over the totals in proportion to their variances.

**Step 3: update the table.** **y** = GRAS(**z**, **b^**), with the balancing algorithm and the safeguards of version 1.0. Without subtotals and violated bounds this is the result.

**Step 4: combine the table with the** **subtotals.** **c** holds the reported subtotals (`bsub()`), *u_m* is the standard error of subtotal *m* (`sesub()`) and **U** = diag(*u_m*^2). **V** is the covariance matrix of the errors of **y**, if a cell of size |*y_e*| changes with the variance *phi* |*y_e*|, the totals have the errors of step 2 and GRAS is replaced by its linear approximation. The final table is

> **x** = **y** + **K** (**c** - **L** **y**), **K** = **V** **L**' (**L** **V** **L**' + **U**)^+.

- *Limits.* Every cell keeps its sign: |*x_e*| &gt;= 1e-4 |*y_e*|. Bounds given by the user are further limits. They are imposed here, while version 1.0 only checks them. If a limit is violated, the result is the closest table within all limits, with distances measured by the covariance matrix.
- `reports(huber)` (default). *e_m* = *c_m* - (**L x**)\_m is the distance of subtotal *m* from the final table. Its variance *u_m*^2 is replaced by *u_m*^2 max(1, |*e_m*| / (1.345 *u_m*)), the weights of Huber (1964). A subtotal within 1.345 standard errors counts as stated; one that is farther away loses weight, and its pull on the table no longer grows with the distance. The errors of the subtotals must be independent. Exact subtotals are met exactly.
- `reports(gls)`. The stated standard errors are taken literally (generalized least squares).
- `reports(bounded)` (version 2.1). As with `reports(huber)`, but a subtotal that is more precise than the updated table has a smaller constant than 1.345: *k_m* = min(1.345, 1.96 *u_m* sqrt(*p_m*)), where *p_m* is its diagonal element of **P** = (**L V** **L**' + **U**)^+. The pull of a single subtotal then grows only up to a distance of 1.96 joint standard errors of the report and the updated table. This limits the harm of a wrong figure with a very small standard error; a right one that shows a real change of the cells loses weight in the same way.
- *Subtotals that do not fit.* If **d**' **P** **d** is larger than 3.84 *r*, with **d** = **c** - **L** **y** and *r* independent subtotals, the subtotals contradict the updated table more than all standard errors allow. A note then names the subtotal with the largest distance in standard errors, given all other subtotals. It cannot tell whether a subtotal or a total is wrong, whether standard errors are too small, or whether the cells have really changed.

### Standard errors and intervals

- **Variance of a cell.** The error of an updated cell of size |*y*| has the variance *a* |*y*| + *b* |*y*|^2: large cells have larger errors, but smaller ones relative to their size. One pair *a*, *b* &gt;= 0 holds for all cells. It is fitted to up to three earlier updates: each known table is updated from the one before by GRAS with its true totals and compared with the truth.
- **Sources of error.** The variance of an estimate contains the error of this update, the error of the cells completed in step 1, and the errors of the totals and of the common growth. The subtotals then reduce it by the formulas of step 4.
- **Intervals.** `e(lower)` and `e(upper)` are the estimate +/- 1.96 standard errors for `level(95)`. The interval of a cell ends at zero or at a bound if it would cross it, because the sign of the cell is known. The intervals of totals and subtotals are not cut.
- **No standard error.** A cell held at a limit has none (`.`). Without earlier tables, or if no earlier update can be judged, there are no standard errors at all; with fewer than three earlier updates a note says so. Structural zeros, fixed cells, exact totals and all cells and sums that exact figures determine have the standard error 0.
- **Two variance laws.** Step 4 takes its weights from *phi* |*y*|, the standard errors use *a* |*y*| + *b* |*y*|^2. More information never increases a standard error under `reports(gls)` if both laws agree; otherwise small increases are possible. With `doubt` a subtotal that does not fit enlarges them on purpose.

### Doubtful subtotals

If a subtotal is far from the updated table, one of the two figures is probably wrong, and one report alone does not show which one. The standard errors of step 4 do not cover this doubt. The option `doubt` (version 2.1) adds it to them. It is off by default.

- **Three explanations** are weighed for every sum with a subtotal: both figures are as good as their standard errors say; the report is wrong; the updated table is wrong there, because the cells have really changed. A wrong figure has one more error with the variance 99 (*v* + *u*^2), where *v* is the variance of the updated sum in step 4 and *u*^2 the variance of the report; a distance of ten standard errors between the two figures is then a usual one. The prior probability is 0.02 for a wrong report and 0.02 for a wrong sum of the table, as in a model of Taplin and Raftery (1994). You can set other values, for example if your reports are wrong more often. A report and its sum of the table are never taken as wrong at the same time; the stated values are the probabilities before this case is left out.
- **Gross errors.** If the two figures are more than ten standard errors apart, the possible error of the wrong one is as large as their distance. A subtotal in a wrong unit can still affect the assessment of other reports of the same sum.
- **Subtotals that say little.** If the standard error of a report is more than ten times that of the updated sum, the report can hardly show that the table is wrong. The prior odds of a wrong sum of the table are then smaller, and a subtotal that says almost nothing changes almost nothing. If such a subtotal is far from the table, it is more probably the wrong one of the two figures. A table also counts as that precise if the earlier tables hardly changed.
- **All subtotals together.** The explanations of all sums are judged together. Two reports of one sum can therefore support each other. Sums that exact totals and exact subtotals tie together count as one sum. At most 10 reports of one sum are allowed.
- **A gross error beside other reports** **of the same sum.** If a report has a gross error, its sum of the table counts as right, because the two are never taken as wrong at the same time. Other reports of this sum that are far from the table are then called wrong, too, even if they agree with each other. Correct or leave out the report with the gross error, and repeat the call.
- **Many subtotals.** Up to 1,594,323 combinations of explanations are all calculated; 13 sums with one report each have as many. Of more combinations the most probable ones are searched for. If they do not hold practically all of the probability, a note says that the probabilities are approximate. Such calls can take a minute or longer.
- **The table does not change.** It stays that of `reports()`. The new variance of a cell or a sum is the variance of the average of all explanations plus the squared distance of this average from the table.
- **Two probabilities.** `p_report` is the probability that the report is wrong, `p_table` the probability that the updated table is wrong in this sum. A note names the subtotals for which the two add up to more than 50%.

**Example.** In the updated table a block of cells adds up to 400; the standard error of this sum in step 4 is 8.5. The reports of the sum have a stated standard error of 4. The table shows the results with `reports(huber)`; `doubt` changes the standard error, but not the estimate.

```text
                          Standard     With          Report   Table
Report         Estimate      error    doubt           wrong   wrong
-------------------------------------------------------------------
410               408.2        3.9      4.0              0%      0%
420               416.4        3.9      4.7              2%      2%
430               424.2        4.0     12.5             20%     20%
440               424.2        6.1     21.7             49%     49%
500               424.2        9.4     56.6             50%     50%
440 and 440       436.0        2.8      5.0       0% and 0%     97%
440 and 400       404.4        3.6      5.8     100% and 0%      0%
440 and 360       400.0        6.7     14.5     96% and 96%      0%
```

- **Near the updated table** (410 and 420) the option changes little.
- **One report far from the table** (440 and 500). Both explanations are about equally probable, and the interval now contains both figures. Without `doubt` it goes from 412 to 436 for the report 440 and contains neither 400 nor 440.
- **A second report decides.** If both reports are 440, the table is wrong there with a probability of 97%. If the second report is 400, the first one is wrong. If the two are far from the table on opposite sides, both are probably wrong.

In a simulation with subtotals wrong by 50%, the 95% intervals of these sums contained the true sum in 83% of the cases (46% without `doubt`). If the cells had really changed by 50%, it was 82% (39%), and if nothing was unusual, 96% (94%). The option does not make the table more exact: it is a warning, and a person should look at the report.

### Which setting to use

- **Standard errors of the totals are known, at least roughly.** Give `serow()` and `secol()` (one number for all rows or columns is enough) and, if you have earlier tables, `history()`.
- **Only past revisions of a figure** **are known.** The 90% quantile of the absolute revisions divided by 1.645 is a usable standard error. A revision is the distance between two editions and not from the truth, so this is a lower limit, and with few revisions it is uncertain.
- **A new total is not known.** Give a rough value with a very large standard error. The total then follows from the other totals and, with `history()`, from their common growth.
- **Some subtotals are doubtful.** Keep `reports(huber)`, the default. The final `weight` in `e(rec_subtotals)` and the notes show which subtotals do not fit; `doubt` also corrects the standard errors. `reports(bounded)` is a choice for precise subtotals if wrong reports are more likely than real changes of the cells.
- **All subtotals and their standard** **errors can be trusted.** `reports(gls)` takes them literally. If every subtotal lies within 1.345 standard errors of the table, both settings give the same result.
- **The totals disagree and no** **standard errors are known.** `conflict(rescale)` moves both grand totals to their mean. This is a convention, not an estimate. If one set of totals is better than the other, rough standard errors say so.
- **There are no earlier tables.** Totals with standard errors are still reconciled, but there are no standard errors of the results. Subtotals with standard errors need at least one earlier table; without it they are an error.
- **Cells of the older table are missing.** Give its own totals (`arow()`, `acol()`) and `history()`. The missing cells are then completed by least squares, and their error is part of the standard errors. Otherwise TMPinvi fills them in as in version 1.0, without standard errors.
- **The totals are exact, agree, and** **nothing else is known.** Leave the new options out: this is version 1.0. With a complete older table, `history()` alone adds standard errors to the result of pure GRAS.

### Rules in detail

The four steps leave some details open. All five packages follow the same rules:

- **Growth of the totals.** The growth of a row or column is the logarithm of a ratio: its older total divided by its total in the last earlier table. Only rows and columns whose two totals are positive count. *tau_1*^2 is the variance of the growth of the rows and *tau_2*^2 that of the columns, both weighted by the totals of the last earlier table.
- **Smallest update errors.** *phi* is at least 1e-8 times the mean size of the nonzero cells of **f**. This limit matters only if the last earlier table predicts the older one almost without error; a note then says so.
- **Older table without known cells.** If only the totals of the older table are known, *phi* comes from the latest update between two earlier tables. With only one earlier table it is unknown. Then subtotals with standard errors stop the call with an error, and so do subtotals or bounds that change cells if the totals are uncertain.
- **Fit of the variance law.** The errors of each update are measured in units of the mean size of its nonzero cells. *rho_e* is the size of the updated cell in these units, and *h_e* is its leverage: the share of its error variance that the true totals remove. The variance of an error is taken as *sigma*^2 \[(1 - *kappa*) *rho_e* + *kappa* *rho_e*^2\] (1 - *h_e*). For each *kappa* = 0, 0.05, 0.1, ..., 1, *sigma*^2 is the mean of the squared standardized errors. The *kappa* with the largest normal likelihood is used, and the smallest one if several are equally good. This is a working likelihood: it treats the errors of the cells as independent, although the totals connect them. Then *a* is *sigma*^2 (1 - *kappa*) times the mean size of the nonzero cells of **y**, and *b* is *sigma*^2 *kappa*.
- **Cells that do not count in this fit.** Cells that were completed in step 1 are left out, and so are cells that fill their row and their column almost alone (1 - *h_e* below 1e-8), because the totals determine them. An earlier table that GRAS cannot update to the next one is left out, too; a note says so.
- **Missing cells that were zero.** A missing cell that is zero in the last earlier table counts as positive. Its start value *q_e* is small: 1e-4 times its row total times its column total, divided by the grand total (absolute values of the older totals). If you know that the cell is negative, supply an estimate of it.
- **Separate parts of the table.** Zeros can divide a table into parts that share no row and no column. In each part, the row totals and the column totals must have the same sum. The gap is therefore closed in every part on its own, in proportion to the variances *s_k*^2 of its totals. The ratio that is compared with 3.84 uses all totals.
- **Smallest size of a cell.** A positive cell of **x** is at least 1e-4 |*y_e*| or 1% of its upper bound, whichever is smaller. For a negative cell, the lower bound takes the place of the upper one.
- **Cells at a limit.** A cell counts as held at a limit if its distance from the limit is at most 1e-6 of its size.
- **Bounds and exact figures.** Exact totals and subtotals can leave a cell only one value. If this value misses a bound by no more than the rounding of the totals (ten times the tolerance of GRAS), the cell is set to the bound; otherwise the call stops with an error.
- **Subtotals that do not fit.** The number *r* in the limit 3.84 *r* of step 4 is the rank of **P**; exact subtotals count, too. The note names the subtotal with the largest |(**P** **d**)\_m| / sqrt(*p_m*): its distance, in standard errors, from what the updated table and the other subtotals say about it. If *phi* is unknown, there is no such note.
- **Doubt.** Subtotals with standard errors that add up the same cells, or sums that the exact figures tie together, are reports of one sum. *u*^2 is then the harmonic mean of their variances, and at most 10 such reports are possible. A report and the sum of the table are not taken as wrong at the same time. If the exact figures determine a sum, only its reports can be wrong. If the squared distance *d_m*^2 of a report from the updated sum is larger than 100 (*v* + *u_m*^2), the excess is added to the variance of its additional error; for the sum of the table, the largest excess of its reports counts. If *u*^2 is larger than 100 *v*, the prior odds of a wrong sum of the table are multiplied by (100 *v* / *u*^2)^2. A standard error counts in this calculation as at least one millionth of the standard error of the updated sum and one millionth of the distance.
- **Combinations of explanations.** Up to 1,594,323 combinations are all weighed. If there are more than 177,147, the averages usually include at most the 177,147 most probable ones. Combinations with less than about 2e-9 of the largest probability are then left out. Ties at the largest probability are kept, even if they exceed the limit. If there are more than 1,594,323 combinations and at most 50 figures can be wrong, a search starts from the combination without a wrong figure and follows good combinations, again up to 1,594,323 of them. If more than 50 figures can be wrong, or if the search loses more than 0.001 of the probability, the sums are divided into groups with at most 1,594,323 combinations each. Sums that influence each other stay in one group if there is room. A note says that the probabilities are approximate if more than 0.001 is still lost or if sums of different groups influence each other.
- **Units and stated standard errors.** Give the table, the totals, the subtotals and their standard errors in the same unit. A standard error is 0 (exact) or between 1e-100 and 1e100, because its square is needed. The absolute value of a reported subtotal cannot exceed 1e200.
- **Rounding.** Whether a very small number is only rounding noise is judged by the size of its own cell, row or column, not by the largest number of the table. Errors that differ by many orders of size are kept apart in the calculation, so that very precise figures keep their weight. A standard error below about one millionth of its cell or total can be reported as 0.

### Monte Carlo comparison of iGRAS 1.0 to 2.3

**Which method to use.** Use Huber (the default) if the accuracy of the subtotals is uncertain. Use GLS if their stated standard errors are reliable, and bounded weights if large reporting errors are likely. Use the Bayesian method for prior information or dependent reports. Use the dynamic method to compare plausible changes over time or to select a further measurement, given complete past tables and exact current totals.

Mean weighted absolute percentage error (WAPE). On each draw, divide the sum of the absolute cell errors by the sum of the absolute true cell values and multiply by 100. Cases: (1) small errors as stated; (2) large errors as stated; (3) threefold error scale for totals; (4) one total raised by 50%; (5) threefold error scale for subtotals; (6) 30% of subtotals shifted by 50%; (7) exact totals.

```text
iGRAS             (1)   (2)   (3)   (4)   (5)   (6)   (7)
---------------------------------------------------------
1.0             32.59 34.80 39.99 36.59 33.70 33.69 32.48
2.0 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
2.0 GLS          8.60  9.95 11.10 10.94 10.28 12.86  8.41
2.1 Huber        8.63  9.96 11.18 10.96 10.00 10.50  8.45
2.1 bounded      8.64  9.97 11.20 10.97  9.93  9.93  8.46
2.2 Bayes        9.75 12.51 11.97 12.72 11.73 13.53  8.54
2.3 dynamic      9.41 11.06 12.62 12.10 10.55 10.30  9.24
```

The same 10,240 simulated tables were used for all versions. The table for 1.0 is obtained in one call (CLSP-PI + pure GRAS). Version 2.3 retains the Huber (default), GLS and bounded options of igras. They differ in the treatment of outlying subtotals. Bayes uses the stated standard errors and one historical regime. The dynamic method takes the completed older table and the working totals from steps 1 to 3 of iGRAS, then uses the reported subtotals once. Mean WAPE is calculated on the draws solved by all the methods in each case. The numbers of common draws in cases 1 to 7 are 10,239, 10,239, 10,239, 10,230, 10,239, 10,234, 10,239. GLS gave the lowest mean WAPE in cases 1 to 4 and 7. The bounded method gave the lowest mean in cases 5 and 6, where the errors in the subtotals were larger than stated. The nominal 95% intervals of the dynamic method covered 11.4% to 13.7% of the nonzero true values. They describe uncertainty among the candidate tables with the working totals held fixed. Of 112,640 Bayesian fits in version 2.2, 26 stopped. A separate check of these 26 inputs in version 2.3 gave 20 estimates. In six cases the bounds left too little probability for the approximation. The figures retain the original results.

### Monte Carlo comparison

How far are the estimated tables from the true ones if iGRAS 2.0, iGRAS 1.0 (CLSP-PI + pure GRAS) and other methods get the same information? The following simulation is a test for users, not a proof: its tables are simulated, and the results need not hold for a given real table. The design, the cases and the rule for ties were fixed before the final run; the number of draws was fixed during it, before any mean or difference was looked at.

- **Tables.** Every draw has five tables that follow each other in time: three earlier ones, the older one, in which 10% or 30% of the cells are missing, and the new one, which is to be estimated. They have 12 × 12 or 30 × 12 cells. About 15% of the cells are zero, and in half of the draws about 15% of the others are negative. From one table to the next every cell grows by 5%, times a random factor of its row and one of its column. The spread of these factors ranges from none to large, so that the mean growth is 5% to 12%. The cells also change at random: in half of the draws with a variance proportional to the cell, as iGRAS assumes in steps 2 and 4, in the other half with heavier tails.
- **Reported figures.** The totals of the new table and the sums of 25% or 60% of its blocks of 3 × 3 cells (the subtotals) are reported with random errors. The size of a figure is the sum of the absolute values of its cells. The stated standard errors of the totals are 0.2% or 2% (small errors) or 1% or 10% (large errors) of the reported size, those of the subtotals 5%. The reported size contains the error, as if an office states the error in percent of its own figure; a figure that is too low therefore looks more precise than it is.
- **Cases.** (1) The errors are as stated and small; (2) they are as stated and large; (3) the errors of all totals are 3 times larger than stated; (4) one total is too high by 50% of its size; (5) the errors of the subtotals are 3 times larger than stated; (6) 30% of the subtotals are too high or too low by 50% of their size; (7) the totals are exact. Cases 3 to 6 are the mean of small and large errors.
- **Measure.** WAPE, the sum of the absolute errors of all cells in percent of the sum of the absolute true values. Lower is better.
- **iGRAS 1.0 (CLSP-PI + pure GRAS).** Convex least squares programming with prior information (CLSP-PI) fills in the missing cells, and pure GRAS balances the completed table. It is used in one call: the missing cells are filled in from the new totals, because version 1.0 has no option for the totals of the older table; their signs are taken from the last earlier table. Its use in two calls, first to complete the older table to its own totals and then to update it by pure GRAS, is not in the tables.
- **Other methods.** GLS balancing (Stone, Champernowne and Meade 1942; Byron 1978; van der Ploeg 1984); entropy with errors in the totals and three support points (Golan, Judge and Robinson 1994; Robinson, Cattaneo and El-Said 2001), applied to the cells instead of the column coefficients; entropy with a quadratic cost of the errors and a weight learned from the last update, which is a variant made for this comparison and not a published method; generalized cross-entropy (Fernandez-Vazquez 2026); KRAS (Lenzen, Gallego and Wood 2009); MKRAS (de la Torre Cuevas, Pereira López and López Iglesias 2024); MR-GRAS (Temursho, Oosterhaven and Cardenete 2021).
- **Information.** Every method gets the same figures, as far as it can use them. iGRAS 1.0, generalized cross-entropy and MKRAS do not use subtotals, and MR-GRAS takes them as exact; these four methods need totals with equal sums and get them rescaled to their mean. The papers of the other methods do not say how to fill in missing cells, so these methods start from the older table completed by step 1 of iGRAS 2.0; the comparison with them is one of steps 2 to 4 only. GLS balancing and entropy with a learned weight also get the *phi* of step 2, but not the variances of the growth. Choices that were open for another method were made by a pilot in its favor. iGRAS runs with its defaults, with two exceptions: GRAS may use up to 20,000 sweeps, and the first stage of iGRAS 1.0 uses the solver CLARABEL, which gives the same tables as the default solver in much less time.
- **What the design leaves out.** Zeros and signs stay the same, the earlier tables are complete and equally spaced, cells are missing at random, and the reporting errors are independent of each other. There are no overlapping subtotals, no bounds, no revisions that concern several figures at once, and no tables larger than 30 × 12 or with very many zeros. For such data the results say nothing.

```text
Table 1. Mean WAPE in percent (lower is better)

Method                (1)    (2)    (3)    (4)    (5)    (6)    (7)
--------------------------------------------------------------------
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

Solved draws (lowest of the cases), cells with a wrong sign, seconds

Method                 solved, %  wrong signs      12 x 12      30 x 12
-----------------------------------------------------------------------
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
```

*Note.* Mean WAPE over the draws that all methods solved; lower is better. = marks a tie (the difference from iGRAS 2.0 with `reports(huber)` is within 2 Monte Carlo standard errors), &lt; a method that is more accurate than iGRAS 2.0 with `reports(huber)`. Wrong signs are counted in the tables with negative cells. Seconds: median on one core (Apple M5 Max); for iGRAS 2.0 they include the completion of the older table and the learning from the earlier ones, for the methods after iGRAS 1.0 they do not. Design: a new table is estimated from an older table with missing cells, three earlier tables, and totals and subtotals with errors; 10,240 draws, seed 62000000, December 26, 2026, rigras 2.0.0 on R 4.5.3. Results on simulated tables need not hold for a given real table.

```text
Table 2. Difference in WAPE from iGRAS 2.0, huber (standard error)

Method                 (1)     (2)     (3)     (4)     (5)     (6)     (7)
---------------------------------------------------------------------------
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
```

*Note.* Percentage points. A positive value means that iGRAS 2.0 with `reports(huber)` is more accurate. The differences are paired: they use the draws that both methods solved, so they can deviate slightly from the differences of the means in Table 1. In parentheses: the Monte Carlo standard error.

```text
Table 3. Coverage of the nominal 95% intervals in percent (width)

Method                 (1)     (2)     (3)     (4)     (5)     (6)     (7)
---------------------------------------------------------------------------
iGRAS 2.0, huber      95.4    95.3    93.2    94.1    94.5    93.4    95.3
                     (47.4)  (53.8)  (53.5)  (54.1)  (50.8)  (51.0)  (46.4)
iGRAS 2.0, gls        95.4    95.3    93.2    94.0    94.0    89.8    95.3
                     (47.3)  (53.8)  (53.4)  (54.0)  (50.5)  (50.5)  (46.4)
GLS balancing         90.3    88.5    88.0    87.5    88.6    85.8    90.8
                     (41.2)  (43.4)  (42.3)  (42.7)  (42.3)  (42.3)  (40.4)
Gen. cross-entropy    98.5    98.5    98.4    98.4    98.5    98.5    98.5
                     (4329)  (4337)  (4442)  (4494)  (4333)  (4333)  (4329)
```

*Note.* Coverage: share of the cells that lie inside their interval, among the cells that are not zero and have an interval. In parentheses: the sum of the widths in percent of the sum of the absolute true values. The intervals of generalized cross-entropy follow from Chebyshev's inequality, as in its paper, and become wider with the range of its support points. This range was chosen in every draw as the one that predicts the older table best; in 21% of the draws it was the widest one, 25 times the value of the cell on both sides, as in the application of that paper. These draws make the mean width so large.

What the tables show:

- **Accuracy.** In this simulation iGRAS 2.0 with `reports(huber)` has the lower WAPE in 55 of the 56 comparisons with other methods (8 methods, 7 cases). The other method is more accurate in 1 of them, and there are no ties.
- **Where another method is more accurate** (difference in percentage points). In case 7 entropy with a learned weight (by 0.022).
- **Parts of the design.** The means can hide losses. If the draws are split by one setting at a time (growth rates, number of rows, negative cells, share of missing cells, kind of change, share of blocks with a subtotal: 14 parts), another method is more accurate than iGRAS 2.0 with `reports(huber)` in 17 of the 784 comparisons, and 11 are ties. The largest difference of each method in each case: if all rows and columns grow at the same rate, in case 1 GLS balancing (by 0.030) and entropy with a learned weight (by 0.046), in case 7 GLS balancing (by 0.075), entropy with a learned weight (by 0.096) and generalized cross-entropy (by 0.05); if the growth rates differ little, in case 3 entropy with a learned weight (by 0.08); if the growth rates differ most, in case 6 MKRAS (by 0.57). If cases 3 to 6 are split into small and large errors of the totals, another method is more accurate in 2 of the 64 comparisons: with small errors, in case 5 MKRAS (by 0.069), in case 6 MKRAS (by 0.39). MKRAS does not use the subtotals, which are worse than stated in cases 5 and 6.
- **Choices for other methods.** For GLS balancing and for entropy with a learned weight the pilot chose between two estimates of *phi* by the mean WAPE over the seven cases. In the final run the chosen estimate has the lower mean, too, but the other one is more accurate in cases 1, 2 and 4 (by up to 1.3 and 1.4). With the other estimate both methods are less accurate than iGRAS 2.0 with `reports(huber)` in all seven cases.
- **The two settings of iGRAS 2.0.** With `reports(gls)` the WAPE is lower in case 1 (by 0.030), case 2 (by 0.019), case 3 (by 0.082), case 4 (by 0.026) and case 7 (by 0.035). With `reports(huber)` the WAPE is lower in case 5 (by 0.286) and case 6 (by 2.36).
- **iGRAS 1.0 (CLSP-PI + pure GRAS).** Its WAPE is high because of the missing cells: in one call they are filled in from the new totals, and the first stage also changes the known cells (by 10% of their sum). A check made after the run, with its first 640 draws in case 1, gives a mean WAPE of 32.8 in one call, 14.3 in two calls (the older table is completed to its own totals and then updated by pure GRAS) and 8.9 if no cell is missing; the standard errors are at most 0.45. In one call 16.5 cells per table get a wrong sign, in the other two uses none.
- **Intervals.** The nominal 95% intervals of iGRAS 2.0 contain 95.3 to 95.4% of the true cells with `reports(huber)` and 95.3 to 95.4% with `reports(gls)` if the errors are as stated or the totals exact (cases 1, 2 and 7), and 93.2 to 94.5% and 89.8 to 94.0% if some errors are larger than stated (cases 3 to 6).

The simulation was run in R. The packages for Python, Julia, MATLAB/Octave and Stata reproduce the results of iGRAS 2.0 for three of the draws up to rounding.

### Relation to other methods

Adjusting accounts by the reliability of their entries goes back to Stone, Champernowne and Meade (1942) and was extended to large systems by Byron (1978) and van der Ploeg (1984); McNeil and Hendrickson (1985) obtained intervals for the cells of a table from such a regression. Steps 2 and 4 of iGRAS belong to this family, with GRAS between them. Other methods for the same problem are entropy methods with errors in the totals (Golan, Judge and Robinson 1994; Robinson, Cattaneo and El-Said 2001) and their extension to signed tables with intervals (Fernandez-Vazquez 2026), KRAS for conflicting information (Lenzen, Gallego and Wood 2009) and its modification MKRAS (de la Torre Cuevas, Pereira López and López Iglesias 2024), GRAS with exact subtotals (MR-GRAS; Temursho, Oosterhaven and Cardenete 2021), and CRAS, which corrects RAS by the errors of past updates, cell by cell (Mínguez, Oosterhaven and Escobedo 2009).

The option `doubt` weighs a wrong figure against a real change. Models with both explanations exist in forecasting (Harrison and Stevens 1976) and for field trials (Taplin and Raftery 1994).

To the author's knowledge, one variance law *a* |*x*| + *b* |*x*|^2 for all cells, estimated from the errors of earlier updates, with the coverage of the intervals checked over many cells and tables, has not been used before for this purpose.

The name was used earlier: IGRAS of Huang, Kobayashi and Tanji (2008) means "Improved GRAS" and is a different method.

## Postestimation

`igras` keeps the results of both stages. The balanced table of stage 2 is the main result. The estimates of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) (stage 1) and its postestimation features remain available.

Stage 2 (GRAS). Typed without arguments, `igras` replays the result of the balancing and, with the options of version 2.0, the reconciliation. Two `estat` subcommands describe the balancing. Neither of them changes `e()`.

Totals of the seed and of the balanced table against their targets:<br>`estat balance` \[`,` *options*\]

| Option | Description |
|:---|:---|
| <code><ins>noli</ins>st</code> | Display the largest gaps only, without the totals of each row and column. |
| <code><ins>for</ins>mat(<i>%fmt</i>)</code> | Display format of the totals (default **%12.0g**). |

`r(rows)` and `r(cols)` have one line per row or column with the target, the total of the seed, the total of the balanced table and the gap (balanced minus target). `r(row_seed_error)`, `r(row_error)`, `r(col_seed_error)` and `r(col_error)` are the largest absolute gaps before and after the balancing. With the options of version 2.0, the targets are the reconciled totals that GRAS was given. Bounds and subtotals applied after GRAS can move the totals of the final table, which are in the column **estimate** of `e(rec_rows)` and `e(rec_cols)`; the gaps then differ from `e(gras_row_error)` and `e(gras_col_error)`.

Change of the seed by the balancing:<br>`estat change` \[`,` *options*\]

| Option | Description |
|:---|:---|
| <code><ins>li</ins>st</code> | Display the table of changes (balanced minus seed). |
| <code><ins>for</ins>mat(<i>%fmt</i>)</code> | Display format of the table (default **%12.0g**). |

`r(change)` is the balanced table minus the seed and `r(ratio)` the balanced table divided by the seed (missing where the seed is zero). The scalars are `r(cells)`, `r(zeros)` and `r(negative)` (zero and negative cells of the seed), `r(changed)` (changed cells), `r(signs)` (cells with a changed sign), `r(mean)` and `r(max)` (mean and largest absolute change), `r(max_relative)` (largest change relative to a nonzero cell of the seed) and `r(wape)` (sum of the absolute changes in percent of the sum of the absolute cells of the seed).

Stage 1 (TMPinvi). `igras, firststage` replays the estimation results of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi), followed by the result of the balancing. For a reduced model, `reduced(`<i>#</i>`)` loads the results of a fitted block of the first stage into `e()` without rebalancing; after the fit, `e()` holds the last block. The replay uses the original backend, and an explicit `l2` or `python` must match it. `reduced()`, `l2` and `python` imply `firststage`.

Every `estat` subcommand other than `balance` and `change` is passed to [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) and applies to the first stage: `estat corr`, `estat ttest` and, with the Python backend, `estat cvalpha`. For example, `estat corr, reduced(1)` selects the first block. Without `reduced()`, the last block is used, even after replay of another block. See [tmpinvi](https://github.com/econcz/stata-tmpinvi) for the options and stored results. The diagnostics refer to the fit of `tmpinvi`, before GRAS. Their results are added to `e()`; the whole tables and the results of the balancing remain there.

`igras, firststage(`*name*`)` stores the estimates of `tmpinvi` under a new name as estimation results of their own; the option `firststage(`*name*`)` of the fit does the same at estimation. The results of `igras` stay active. After `estimates restore` *name*, `e(cmd)` is the backend, `e(X)` is the original fitted table, and the replay and the postestimation commands of `tmpinvi` work as after its direct call. To return, store the balanced result before restoring the first stage. The usual requirements of `tmpinvi` apply. In particular, keep the file of the fitted blocks of a reduced L2 model. Storing the estimates does not copy this file.

If `e(seed_cmd)` is `none`, there was no imputation. This occurs with `noimpute` and, with the options of version 2.0, if the older table is complete or if `history()` together with both `arow()` and `acol()` supplies the missing cells. Only stage 2 is then available: the replay, `estat balance` and `estat change`.

## Remarks

The same estimator is available in Python ([pyigras](https://github.com/econcz/pyigras)), R ([rigras](https://github.com/econcz/rigras)), Julia ([ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)) and MATLAB and GNU Octave ([migras](https://github.com/econcz/migras)). They follow the same methodology and return the same tables up to rounding. Accounting balance does not establish predictive accuracy.

## Examples

```stata
* Quick start: a 2 x 3 table, two cells unknown (missing)
clear
input double(p1 p2 p3)
2.59 -2.53 3.59
   . -4.91    .
end
matrix br = (8.9 \ -6.2)
matrix bc = (5.4, -6, 3.3)
igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) grastol(1e-12)
matrix list e(X_seed)
matrix list e(X)

* Both stages after one call: GRAS, then the fit of tmpinvi
igras full, l2 brow(br) bcol(bc) ival(p1-p3) r(1)
igras
estat balance
estat change, list
igras, firststage
estat corr

* The estimates of tmpinvi as results of their own
igras, firststage(imputed)
estimates store balanced
estimates restore imputed
matrix list e(X)
tmpinvi
estat ttest
estimates restore balanced
matrix list e(X)

* 1. Pure GRAS: rebalancing a complete table
matrix A  = (4, -1, 3 \ 1, -5, -2)
matrix br = (13.75 \ -8.5)
matrix bc = (8.5, -5.25, 2)
igras_balance A, brow(br) bcol(bc)
matrix list r(X)
clear
svmat double A, names(a)
igras, noimpute brow(br) bcol(bc) ival(a1 a2 a3)
matrix list e(X)

* 2. Fixed cells, an exact zero diagonal and bounds
matrix S  = (1, 2, 3 \ 4, 1, 1 \ 2, 5, 1)
matrix br = (7 \ 6 \ 9)
matrix bc = (8, 9, 5)
igras_balance S, brow(br) bcol(bc) lowerbound(. . 3 . . . . . .) upperbound(. . 3 . . . . . .)
matrix list r(X)
igras_balance S, brow(br) bcol(bc) exactdiagonal
matrix list r(X)
capture noisily igras_balance S, brow(br) bcol(bc) lowerbound(0) upperbound(5)

* 3. Precision: small totals of large cells
matrix L  = (1e6, -1e6 \ 2, 3)
matrix br = (1 \ 5)
matrix bc = (1000003, -999997)
igras_balance L, brow(br) bcol(bc)
igras_balance L, brow(br) bcol(bc) tolerance(1e-4)

* 4. Convergence and the sweep limit
matrix A  = (4, -1, 3 \ 1, -5, -2)
matrix br = (13.75 \ -8.5)
matrix bc = (8.5, -5.25, 2)
```

> `capture noisily igras_balance A, brow(br) bcol(bc) tolerance(1e-12) iterations(5)`

```stata
igras_balance A, brow(br) bcol(bc) tolerance(1e-4)
display r(iterations), r(error)
igras_balance A, brow(br) bcol(bc) tolerance(1e-12)
display r(iterations), r(error)

* 5. update: restoring the observed cells
clear
input double(p1 p2 p3)
2.59 -2.53 3.59
   . -4.91    .
end
matrix br = (8.9 \ -6.2)
matrix bc = (5.4, -6, 3.3)
igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) get(p) update
list

* 6. Hooks and dynamic bounds
clear
input double(p1 p2 p3)
2.59 -2.53 3.59
   . -4.91    .
end
scalar lo = ". . . 0 . ."
scalar hi = ". . . . . 0"
igras full, l2 brow(br) bcol(bc) ival(p1 p2 p3) r(1) preestimation(replace p1 = 1 in 2) ilowerbound(lo) iupperbound(hi)
matrix list e(X)

* 7. Reading the diagnostics
display e(gras_converged), e(gras_iterations)
display e(gras_seed_error), e(gras_error)
display e(gras_row_error), e(gras_col_error)
matrix list e(gras_info)
display "`e(seed_cmd)'"

* 8. A larger table: occupational mobility in Britain, father's
* (rows) by son's (columns) status (Glass 1954; Goodman 1979)
matrix A = (50,19,26,8,7,11,6,2 \ 16,40,34,18,11,20,8,3 \ 12,35,65,66,35,88,23,21 \ 11,20,58,110,40,183,64,32 \ 2,8,12,23,25,46,28,12 \ 12,28,102,162,90,554,230,177 \ 0,6,19,40,21,158,143,71 \ 0,3,14,32,15,126,91,106)
matrix br = A*J(8,1,1)
matrix bc = J(1,8,1)*A
matrix ur = J(8,1,1)*(J(1,8,1)*br)/8
matrix uc = ur'
igras_balance A, brow(ur) bcol(uc)
matrix list r(X), format(%6.1f)
display (A[2,2]*A[7,7])/(A[2,7]*A[7,2])
display (r(X)[2,2]*r(X)[7,7])/(r(X)[2,7]*r(X)[7,2])
clear
svmat double A, names(a)
replace a1 = . in 1/2
replace a2 = . in 1/2
igras full, l2 brow(br) bcol(bc) ival(a1-a8) r(1) lowerbound(0)
matrix list e(X), format(%6.2f)

* 9. Uncertain totals that disagree, and one subtotal: a small use
* table (inputs in rows, sectors in columns) is updated to a new year
clear
input double(farming industry services)
23.8 100.2  48.1
13.0  56.1 114.0
-5.3  15.0  19.4
end
matrix year1 = (20, 90, 40 \ 10, 45, 100 \ -4, 12, 15)
matrix year2 = (21.3, 93, 41 \ 11.7, 50.3, 102.7 \ -4.3, 12.3, 16.3)
matrix year3 = (23, 97.8, 43 \ 11.6, 52.4, 110.5 \ -4.6, 13.2, 18.2)
matrix br = (191 \ 189 \ 31)
matrix bc = (34, 179, 192)
matrix labor = (0, 0, 0, 1, 1, 0, 0, 0, 0)
local year5 brow(br) bcol(bc) serow(4 3 1) secol(1 2 2) ival(farming industry services) history(year1 year2 year3) sub(labor) sesub(1)
* (a) the survey reports 70 for labor in farming and industry
igras, `year5' bsub(70)
matrix list e(rec_rows), format(%8.4g)
matrix list e(rec_cols), format(%8.4g)
matrix list e(rec_subtotals), format(%8.4g)
matrix list e(X), format(%8.2f)
matrix list e(lower), format(%8.1f)
matrix list e(upper), format(%8.1f)
* (b) the survey figure is wrong
foreach survey in 80 90 {
  foreach how in huber gls {
    quietly igras, `year5' bsub(`survey') reports(`how')
    matrix s = e(rec_subtotals)
    display "`survey' instead of 70, `how': estimate " %4.1f s[1,3] ", weight " %4.2f s[1,8]
  }
}
```

In the quick start, the two missing estimates are 1.1 and -2 before balancing and 1 and -2.2 afterward. Example 1 returns (8, -0.25, 6 \\ 0.5, -5, -4), the seed with the row factors (4, 1) and the column factors (0.5, 1, 0.5) applied. In example 2, the balanced cell (3,2) = 5.58 exceeds the upper bound 5, so error 459 is returned instead of a table. In example 3, the default tolerance meets the total of row 1 in two sweeps, whereas `tolerance(1e-4)` accepts the matrix unchanged at sweep 0 with a warning, since a gap of 1 is within 1e-4 x 1e6. Example 4 fails with error 430 after five sweeps and succeeds in 11 sweeps at 1e-4 and in 34 sweeps at 1e-12. In example 5, `e(X)` meets the totals, whereas the exported variables keep the observed cells. In example 6, the hook fills one unknown cell before the bounds are read, and the bounds keep the signs of the two remaining unknown cells. In example 8, the mobility table is standardized to uniform margins (Mosteller 1968) with its odds ratios intact (119.17 for classes 2 and 7), and the four unknown cells of classes 1 and 2 are estimated as 36.25, 32.75, 29.75 and 26.25 against the observed 50, 19, 16 and 40: the totals do not identify the strong diagonal of the block.

In example 9, the numbers are invented. The new totals come from different sources: the rows add up to 411 and the columns to 405, and each total has a standard error. A survey also reports the labor costs of farming and industry together: 70, with a standard error of 1. The output is:

```text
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
```

- **The totals are reconciled.** The gap of 6 is no larger than the stated errors suggest: its standard error is sqrt(4^2 + 3^2 + 1^2 + 1^2 + 2^2 + 2^2) = 5.9. The total of materials (row 1) has the largest standard error and takes most of the gap (191 becomes 185.1). Every other total changes by less than half a standard error, and both sets of totals now add up to 405.7.
- **The subtotal fits.** The estimate is 70.3, within 1.345 standard errors of the reported 70, so it keeps its full weight of 1.
- **Every estimate has its own uncertainty.** `change` is the change in stated standard errors and `se` the new standard error. For the subtotal it is 0.92 instead of the 1 of the survey, because the totals and the older table also say something about these cells.
- **A wrong figure does less harm with** `reports(huber)`<b>.</b> If the survey reports 80 or 90 instead of 70, the estimate is 74.6 in both cases: the pull of a subtotal that is far away no longer grows with its distance. It is not zero either, so the estimate is still 4.3 higher than with the correct figure. `reports(gls)` follows the wrong figure to 77.5 and 84.8. A weight far below 1 is a sign to check the source.

## Stored results

After [`tmpinvi`](https://github.com/econcz/stata-tmpinvi), `igras` keeps the first-stage results in `e()`. The command name, command line, title and `estat` handler refer to `igras`; the call of the first stage is in `e(seed_cmdline)`. The balanced table is `e(X)` and the original fitted table of `tmpinvi` is `e(X_first)`. The seed in `e(X_seed)` may differ from the original fit by the removal of rounding errors near zero. With `firststage()`, the original estimates are also stored under the specified name.

When there is no imputation, `igras` replaces any earlier estimates in `e()`. In all cases it stores the following results:

**Scalars**

| Result | Description |
|:---|:---|
| `e(gras_converged)` | 1 (failure is an error) |
| `e(gras_iterations)` | number of completed GRAS sweeps (0 if the seed already meets the totals) |
| `e(gras_seed_error)` | largest scaled gap of the seed |
| `e(gras_error)` | largest scaled gap of the balanced table |
| `e(gras_row_error)` | largest absolute row gap |
| `e(gras_col_error)` | largest absolute column gap |

**Macros**

| Result | Description |
|:---|:---|
| `e(cmd)` | `igras` |
| `e(cmdline)` | command as typed |
| `e(title)` | Imputation-Initialized Generalized RAS |
| `e(estat_cmd)` | `igras estat` |
| `e(seed_cmd)` | backend of stage 1: `tmpinvl2`, `tmpinv` or `none` (no imputation) |
| `e(seed_cmdline)` | call of the backend of stage 1, after an imputation |
| `e(firststage)` | name of the stored fit of `tmpinvi`, if requested |

**Matrices**

| Result | Description |
|:---|:---|
| `e(X)` | balanced table |
| `e(X_seed)` | seed passed to GRAS (imputed, supplied or completed from earlier tables) |
| `e(X_first)` | original fitted table of `tmpinvi`, after an imputation |
| `e(gras_brow)` | row targets of the balancing (column vector) |
| `e(gras_bcol)` | column targets of the balancing (row vector) |
| `e(gras_info)` | the six GRAS scalars above, in the order converged, iterations, seed error, row error, column error, error |

**Functions**

| Result | Description |
|:---|:---|
| `e(sample)` | marks the estimation sample |

Of the stage 1 results, `e(x)`, `e(replaced)`, `e(sweeps)`, `e(converged)`, `e(check_change)` and `e(check_residual)` describe the solver fit; see [`tmpinvi`](https://github.com/econcz/stata-tmpinvi).

With the options of version 2.0, `e(X_seed)` is the complete older table (step 1), `e(gras_*)` describes the balancing to the reconciled totals (step 3) and `e(X)` is the final table (step 4). `igras` also displays how the older table was completed, the largest changes of the totals and subtotals, the smallest weight of a subtotal, what was learned from the earlier tables, and a note for every fallback and for subtotals that do not fit. It adds to `e()`:

**Scalars**

| Result | Description |
|:---|:---|
| `e(rec_g)` | common growth of the totals |
| `e(rec_tau_row)` | standard deviation of the growth of the row totals |
| `e(rec_tau_col)` | standard deviation of the growth of the column totals |
| `e(rec_phi)` | size of the update errors, missing if it is unknown |
| `e(rec_a)`, `e(rec_b)` | variance law *a* \|*x*\| + *b* \|*x*\|^2 of a cell |
| `e(rec_factor)` | number by which the stated variances of the totals were multiplied (1 = not changed) |
| `e(rec_updates)` | earlier updates used |
| `e(rec_held)` | cells at a limit |
| `e(rec_rounds)` | rounds of the weights |
| `e(rec_level)` | level of the intervals in percent |

**Macros**

| Result | Description |
|:---|:---|
| `e(rec_reports)` | `huber`, `gls` or `bounded` |
| `e(rec_route)` | way the older table was completed: `complete`, `history` or `tmpinvi` |
| `e(rec_notes)` | a note for every fallback and for subtotals that do not fit |

**Matrices**

| Result | Description |
|:---|:---|
| `e(se)` | standard errors of the cells; missing for a cell at a limit and without earlier tables |
| `e(lower)`, `e(upper)` | intervals of the cells |
| `e(rec_rows)` | one line per row total: reported value (`given`), its stated standard error (`se_given`), the `estimate`, its `change` in stated standard errors, its new standard error (`se`) and its interval (`lower`, `upper`) |
| `e(rec_cols)` | the same for the column totals |
| `e(rec_subtotals)` | the same for the subtotals, with the final `weight` (1 = as stated) and, with `doubt`, the probabilities that the report (`p_report`) or the sum of the table (`p_table`) is wrong |
| `e(rec_doubt)` | the two prior probabilities, only with `doubt` |
| `e(rec_info)` | the scalars `e(rec_g)` to `e(rec_level)`, in this order |

## Warnings and troubleshooting

The errors and notes of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi) and its backends are displayed unchanged. The errors of the GRAS stage are listed in `igras_balance`; those specific to `igras` are:

**iGRAS requires ungrouped equality margins; no Z() or symmetric** (198)

Grouped totals, slack variables, `z()` and `symmetric` cannot be balanced by GRAS.

**noimpute does not accept blocks, i(), j(), update, preestimation() or postestimation()** (198)

Options that require the first stage, used without it.

**noimpute requires a complete table;** ***var*** **has missing values** (416)

Pure GRAS needs every cell; a missing cell is not a zero.

**iGRAS requires a complete fit without replaced cells** (459)

The first stage left missing or replaced cells; check its results.

**get() must be a stub or one name per column** (198)

Give a stub or as many names as columns.

**replay requires the backend used to estimate the seed** (198), **firststage and reduced() require an imputed seed** (198)

Replay the first stage with the original backend. Without an imputation there is no first stage to replay.

**estat ... requires a first stage; without an imputation use estat balance or estat change** (321)

The subcommand belongs to [`tmpinvi`](https://github.com/econcz/stata-tmpinvi), which was not called.

**firststage() requires an estimate by tmpinvi** (198), **firststage() allows names of at most 27 characters** (198), **firststage() does not allow the name \_all** (198), **estimates ... already stored** (110)

Give a new name. `estimates store` adds the variable `_est_`*name*, which limits the name to 27 characters, and reads **\_all** as every set of stored estimates.

**targets of the balancing not found** (301)

`estat balance` needs `e(gras_brow)` and `e(gras_bcol)`. Results saved by an earlier version lack them; estimate again.

**Warning: GRAS row/column ... misses its target**

A nonzero total missed by at least its own size, accepted because the cells of that line are large; tighten `grastolerance()`.

The options of version 2.0 add the following messages. Fallbacks that do not stop the calculation are displayed as notes and stored in `e(rec_notes)`.

**inconsistent grand totals: state** **the standard errors of the totals or use conflict(rescale)** (459)

The row and column totals are exact, but their sums differ. If they are uncertain, give their standard errors (`serow()`, `secol()`) or use `conflict(rescale)`.

**... must hold # numbers without** **missing values** (198), **...: the matrix ... must have one** **row or one column** (198), **... must not be negative** (198), **... must be 0 or between 1e-100 and 1e+100** (198), **bsub() must be between -1e+200 and 1e+200** (198), **ival() holds # x # cells, but the** **totals are those of a # x # table** (503), **history(): ... must be a complete** **# x # matrix** (503), **sub() must hold 0 and 1, with one** **row per subtotal and one column per cell (# x #)** (503), **subtotals need bsub() (values) and sub() (cells)** (198), **reports() must be huber, gls or bounded, conflict() must be error** **or rescale** (198), **doubt() must hold one or two** **numbers from 0 to 0.5** (198)

Check the size and values of the option. A standard error is 0 (exact) or between 1e-100 and 1e+100, because its square is needed. The absolute value of a subtotal cannot exceed 1e+200.

**subtotals with standard errors,** **and subtotals or bounds together with uncertain totals, need at** **least one earlier table in history(): without it the size of** **the update errors is unknown** (198), **... need a known older cell or one** **more earlier table: ...** (198)

The size of the update errors is unknown, so their weight against the other errors is, too. It is learned from `history()`; if no cell of the older table is known, this takes two earlier tables. Give them, or state the subtotals (and totals) as exact.

**exact subtotal # contradicts the** **totals or the other exact subtotals** (459), **no table meets the exact totals, exact subtotals and bounds** (459)

Give a standard error to the figures that may be wrong, or widen the bounds.

**grand totals of different sign** **cannot be rescaled** (459), **the grand totals of the older** **table and of the new totals must have the same sign** (459)

The growth of the totals must be a positive factor. Check the totals.

**the (exact) totals of a separate** **block of the table disagree** (459)

The zeros divide the table into blocks without common cells, and the totals of one block do not agree. Check them or give them standard errors.

**row/column # has no free cell but** **a nonzero exact total** (459), **row/column # cannot reach the** **total # with cells of one sign** (459)

The zeros and signs of the older table do not allow this total. Check the table and the total.

**the total of row/column # is lost** **in the rounding of much larger totals: state a smaller standard** **error for it** (459)

The other totals are larger by so many orders that the estimate of this total has no correct digit. With a smaller standard error it stays close to its reported value.

**bounds contradict the sign of a cell** (459)

Cells keep their sign, so a bound must leave room for it.

**arow() and acol() have different sums** (459), **arow() and acol() disagree with** **the known cells of ival()** (459), **ival() is complete, but its sums** **differ from arow() and acol()** (459)

The totals of the older table are exact and must agree with each other and with its known cells. For a complete `ival()` leave them out.

**the missing cells cannot meet the** **totals arow() and acol() with the signs of the last earlier table;** **supply a cell that changed its sign** (459)

The signs of missing cells come from the last earlier table. Give the value of a cell that changed its sign.

**the last earlier table cannot be** **updated to the older totals (igras_balance: error #)** (#)

GRAS failed for the reason given. Check the zeros and signs of this table.

**tmpinvi is not used here: remove** **its options, blocks, preestimation() and** **postestimation()** (198), **update needs missing cells in ival()** (198)

The older table is complete, or it is completed from an earlier table, so the first stage of version 1.0 is not called.

**the weights of the subtotals did** **not settle** (430)

More than 1,000 rounds. Use `reports(gls)` and check the subtotals.

**subtotal # is too far from the** **table to be used: check its value and its unit** (459), **doubt: subtotal # is too far from the table, check its value and its** **unit** (459), **doubt: the standard error of** **subtotal # is too large for the table, check its value and its** **unit** (459)

The distance or the standard error is too large for the calculation. Check that the subtotal and its standard error are in the same unit as the table.

**doubt: more than 10 subtotals** **report the same sum of cells, or sums that exact totals and** **subtotals tie together** (198)

The number of explanations doubles with every further report of the same sum. Combine some of these reports into one before the call.

**Note: the grand totals differ by #** **standard errors of their difference: all stated standard** **errors of the totals were multiplied by #**

The two sums differ by more than the stated errors allow. The stated errors are too small, or a total is wrong.

**Note: standard errors rest on #** **earlier updates instead of 3**, **Note: no earlier update can be** **judged: no standard errors**, **Note: earlier table # could not be** **updated to the next one and was left out**

Less history than the method can use. The standard errors are less certain or missing.

**Note: the last earlier table** **predicts the older table without error: phi was set to its lower** **limit**, **Note: an earlier table predicts** **the next one without error: phi was set to its lower limit**

There are no update errors to learn from, for example because one table was computed from the other.

**Note: no known older cell and no** **earlier update tells the size of the update errors: phi is unknown**

All cells of the older table are missing, and there is only one earlier table. Give a second one if you have it.

**Note: the missing cells were** **filled in by TMPinvi ...: no standard errors**, **Note: the earlier tables were not used: they need arow() and acol()**

Give the totals of the older table (`arow()`, `acol()`) and `history()`.

**Note: subtotals and updated table** **disagree more than the standard errors allow, most of all for** **subtotal #: ...**

The subtotals contradict the updated table. A subtotal or a total may be wrong, standard errors may be too small, or the cells have really changed. Check the source of the named subtotal first. `doubt` enlarges the standard errors where the answer is open.

**Note: doubtful subtotals (report** **or table wrong with a probability above 50%): ...**

Only with `doubt`. Either the report or the updated table is probably wrong there; `p_report` and `p_table` say how probable each is. A person should look at these figures.

**Note: doubt: there is no subtotal** **with a standard error, nothing was changed**

`doubt` judges only subtotals with a standard error. Totals and exact subtotals are taken as right.

**Note: doubt: too many subtotals** **depend on each other to add up all patterns of wrong figures, the** **probabilities are approximate**

Only the most probable combinations of wrong figures were used. `p_report`, `p_table` and the standard errors are approximate; the table is not affected.

## Limitations

- **Totals, not accuracy.** A balanced table meets its totals; it is not therefore a better estimate of the true table.
- **Ungrouped equality totals.** Inequality and grouped totals are not supported.
- **Bounds are checked only.** Only fixed cells and an exact zero diagonal are imposed during balancing, unless an option of version 2.0 is used.
- **Zeros cannot become nonzero.** A total that needs a cell that is zero in the seed cannot be met.
- **Relative tolerance.** Small totals of large cells are met only to the precision of the cells.
- **Slow convergence.** Nearly decomposable tables can need many thousands of sweeps.

With the options of version 2.0:

- **Stated errors.** The standard errors and intervals are valid only if the stated standard errors of the totals and subtotals are. Byron (1978) doubted the meaning of such standard errors if the reliabilities are guesses.
- **Approximation.** The standard errors come from a linear approximation of GRAS and from at most three earlier updates. The estimates of steps 2 and 4 are optimal only for this linearized model with known variances.
- **Gross errors.** `reports(gls)` is sensitive to a wrong subtotal. `reports(huber)` is less sensitive but not immune, and its standard errors are approximate, because the final weights are treated as known. `reports(bounded)` limits the harm of a precise wrong subtotal further, but a right one that shows a real change of the cells loses weight in the same way, and it does not help where two subtotals contradict each other. A subtotal with the standard error 0 has no limit. These settings concern the subtotals only: a wrong total is noticed only if the two grand totals disagree or if the subtotals contradict the updated table.
- **Doubt.** `doubt` does not make the table more exact. It does not see a wrong subtotal near the updated table, it believes two subtotals with the same mistake, and its probabilities are rough.
- **Cells at a limit** have no standard error and no interval.
- **Earlier tables** must be complete, have the same rows and columns and be equally spaced in time. If none of the earlier updates has an error, *a* = *b* = 0, and the standard errors contain only the errors of the totals and subtotals.
- **Length of the update.** The standard errors are meant for a new table that is about as far from the older one as the earlier tables are from each other. In a test with yearly tables the 95% intervals of the cells held in 91% of the cases for a new table three years away and in 86% for five years. Earlier tables as far apart as the new one did not help: the intervals held in 97 to 98% of the cases, but they were two to three times as wide, and the table did not become more exact.
- **Signs and zeros** are those of the older table and do not change.
- **Small units.** The tolerance of GRAS is relative to at least 1. Tables whose cells are far below 1 need larger units or a smaller `grastolerance()`.

## Certification

The dataset `igras_checks.dta` contains the inputs and expected results of 233 calls. The variable `suite` identifies the set of checks and `test_id` the call. Run `igras_certification.do` in an empty session with the package directory on the ado path. For the newer commands, run `igras_bayes_certification.do` and `igras_dynamic_certification.do` separately.

## What's new in version 2.3.0

`igras_dynamic` estimates the changes in related cells from earlier tables. It allows a cell to become zero, take a nonzero value or change sign. The current row and column totals must be exact. For each proposed measurement, the command also gives the expected reduction in WAPE per unit of cost.

`igras` keeps the results of both stages. A replay shows the balanced table, and `estat balance` and `estat change` describe the balancing. `igras, firststage` replays the estimates of [`tmpinvi`](https://github.com/econcz/stata-tmpinvi), `igras, firststage(`*name*`)` stores them after the fit, and the other `estat` subcommands are passed to `tmpinvi`. The new stored results are `e(X_first)`, `e(gras_brow)`, `e(gras_bcol)`, `e(seed_cmdline)` and, also after `noimpute`, `e(estat_cmd)`.

## What's new in version 2.2.0

`igras_bayes` combines prior information with reports on totals and subtotals. The estimate minimizes posterior expected WAPE subject to the exact reports, signs and bounds. For completion and GRAS in blocks without a posterior calculation, use `igras_reduced`.

## What's new in version 2.1.0

Version 2.1.0 adds two options for subtotals that may be wrong. The default settings are the same: calls without the new options return the same tables and the same standard errors as version 2.0.2. Only some intervals are shorter, because they now end at zero or at a bound, and an error with very precise subtotals that contradict each other is corrected.

- **Doubtful subtotals** (`doubt`). If a subtotal and the updated table are far apart, one of the two is probably wrong. With this option the standard errors also cover the doubt which one it is, and every subtotal gets two probabilities: that the report is wrong and that the table is wrong there. The table does not change. The option is off by default.
- <code><b>reports(bounded)</b></code><b>.</b> This third setting for the weights of the subtotals limits the pull of a subtotal that is more precise than the updated table more strictly than `reports(huber)`.
- **A new note.** If the subtotals contradict the updated table more than all standard errors allow, a note names the subtotal with the largest distance in standard errors, given all others.
- **Intervals.** The interval of a cell no longer crosses zero or a bound, because the sign of the cell is known. The standard errors are the same.
- **Very precise subtotals.** If subtotals with very small standard errors contradict each other, their large forces hold each other. The rounding of these numbers moved the table, or the call stopped because the weights did not settle. Both are corrected.
- **Units and exact sums.** With `reports(huber)` a subtotal in a wrong unit could give a misleading message about the exact totals. The call now names the subtotal if its distance or standard error is too large for the calculation. The absolute value of a subtotal cannot exceed 1e+200. Exact subtotals of very different sizes keep their values and have zero standard errors.
- **Level.** `level()` takes every value between 0 and 100, before only 10 to 99.99.
- **Speed.** The exact sums of the balancing are calculated for all rows at once. The results are the same; large tables need less time.
- **Documentation.** The new section "Doubtful subtotals", how to get standard errors from past revisions, and what the standard errors mean if the new table is several years away.

## What's new in version 2.0.2

Version 2.0.2 corrects errors that further tests of version 2.0.0 have found. The method and the options are the same, and calls that version 2.0.0 solved correctly return the same results up to rounding. The errors concerned rare tables, most of them with very small numbers beside very large ones or with very precise figures beside uncertain ones. There is no version 2.0.1.

- **Very small numbers beside very** **large ones.** Small known cells, small uncertain totals and small totals of earlier tables could be taken for rounding noise: they were set to zero, or the call stopped with an error. Now every number is judged by the size of its own cell, row or column. For known cells this also concerns calls written for version 1.0.
- **Very precise figures.** If subtotals or totals with very small standard errors depended on each other, or if a bound lay beside such a subtotal, the weights could be wrong, or the call stopped although there was a solution. Step 4 now keeps errors apart that differ by many orders of size.
- **Bounds and exact totals.** If a bound contradicted exact totals by less than about one millionth of the cell, the cell was moved to the bound, and the total was missed without a message. Now the call stops, unless the difference is only rounding.
- **Missing cells of the older table.** In rare cases the search for them stopped although there was a solution. A new algorithm finds it. Small rounding differences between the totals of the older table and separate groups of missing cells no longer stop the call. If no cell of the older table is known, the size of the update errors comes from the update before; version 2.0.0 took the last update as almost free of errors, so that uncertain subtotals had hardly any weight.
- **Unknown totals.** If several totals have a very large standard error, their estimates no longer lose digits.
- **Standard errors.** A cell that fills its row and its column almost alone no longer counts for the variance law: its update error is only rounding noise. If totals differ by many orders of size, small shares are no longer cut off.
- **Inputs.** A matrix in place of a vector of totals, empty totals and standard errors that cannot be squared give a clear message.
- **All variables.** `ival(*)` and `ival(_all)` stopped with an error together with `get()`, `by`, `noimpute` or an option of version 2.0, because they also found the temporary variables of the program. Now they work.
- **Documentation.** The new section "Rules in detail" has all rules of the method, among them those that were missing: which totals count for their growth, how the variance law is fitted, and the smallest size of a cell.

## What's new in version 2.0.0

Version 2.0.0 adds uncertain data and standard errors. Calls written for version 1.0 return the same tables as before, up to rounding.

- **Standard errors of the totals** (`serow()`, `secol()`). The totals may disagree and are reconciled before the update.
- **Subtotals** (`bsub()`, `sesub()`, `sub()`). Known sums of any cells, exact or with standard errors. With `reports(huber)` (default) a subtotal that does not fit loses weight; with `reports(gls)` the stated errors are taken literally.
- **Earlier tables** (`history()`). Their updates show how large the errors are. Each cell, total and subtotal gets a standard error and an interval (`e(se)`, `e(lower)`, `e(upper)`, `e(rec_*)`, `level()`).
- **Totals of the older table** (`arow()`, `acol()`). Together with earlier tables, the missing cells of the older table are completed to its own totals.
- <code><b>conflict(rescale)</b></code> moves exact totals that disagree to their mean.
- **Bounds** are imposed, not only checked, if one of the new options is used.
- **Rounding noise of the first stage.** Values of at most 1e-12 times the largest cell of the first-stage table are now set to zero, also in calls written for version 1.0. Before, their sign could decide whether a call was solved or stopped with an error.
- **Documentation.** A chapter on the new method with formulas and advice, Example 9, new messages and limitations, and a longer bibliography.

## What's new in version 1.0.4

Version 1.0.4 changes the documentation only: the citation below points to the entry of `igras` in RePEc. The results are those of version 1.0.2.

## What's new in version 1.0.2

- Documentation and layout only; numerical results are unchanged.
- Help files in the layout of the sibling commands, with a plain-language account of imputation and GRAS, a worked example, runnable examples, stored results, messages and limitations.
- Sections on the relation to RAS and IPF and on applications, and an example with an occupational mobility table.
- Code wrapped at 79 columns; comments in US English.

## Author

**Ilya Bolotov**<br>Prague University of Economics and Business<br>Prague, Czech Republic<br>[ilya.bolotov@vse.cz](mailto:ilya.bolotov@vse.cz)

Thanks for citing this software and the methods:

> Bolotov, I. (2026). IGRAS: Stata module for Imputation-Initialized Generalized RAS. Available from <https://ideas.repec.org/c/boc/bocode/s460101.html>.

> Temurshoev, U., Miller, R. E., &amp; Bouwmeester, M. C. (2013). A note on the GRAS method. Economic Systems Research, 25(3), 361-367. Available from <https://doi.org/10.1080/09535314.2012.746645>.

> Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics, 13(21), 3476. Available from <https://doi.org/10.3390/math13213476>.

## References

> Bacharach, M. (1965). Estimating nonnegative matrices from marginal data. International Economic Review, 6(3), 294-310. Available from <https://doi.org/10.2307/2525582>.

> Bacharach, M. (1970). Biproportional Matrices and Input-Output Change. Cambridge University Press.

> Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. Mathematics, 13(21), 3476. Available from <https://doi.org/10.3390/math13213476>.

> Byron, R. P. (1978). The estimation of large social account matrices. Journal of the Royal Statistical Society. Series A (General), 141(3), 359-367. Available from <https://doi.org/10.2307/2344807>.

> de la Torre Cuevas, F., Pereira López, X., &amp; López Iglesias, E. (2024). A new alternative for matrix balancing under conflicting information. Economic Systems Research, 36(2), 265-291. Available from <https://doi.org/10.1080/09535314.2023.2170217>.

> Deming, W. E., &amp; Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. The Annals of Mathematical Statistics, 11(4), 427-444. Available from <https://doi.org/10.1214/aoms/1177731829>.

> Fernandez-Vazquez, E. (2026). Balancing matrices with both positive and negative entries: A generalized cross-entropy solution. Economic Systems Research, 38(4), 570-583. Available from <https://doi.org/10.1080/09535314.2026.2710608>.

> Glass, D. V. (Ed.). (1954). Social Mobility in Britain. Routledge &amp; Kegan Paul.

> Golan, A., Judge, G., &amp; Robinson, S. (1994). Recovering information from incomplete or partial multisectoral economic data. The Review of Economics and Statistics, 76(3), 541-549. Available from <https://doi.org/10.2307/2109978>.

> Goodman, L. A. (1979). Simple models for the analysis of association in cross-classifications having ordered categories. Journal of the American Statistical Association, 74(367), 537-552. Available from <https://doi.org/10.1080/01621459.1979.10481650>.

> Harrison, P. J., &amp; Stevens, C. F. (1976). Bayesian forecasting. Journal of the Royal Statistical Society. Series B (Methodological), 38(3), 205-228. Available from <https://doi.org/10.1111/j.2517-6161.1976.tb01586.x>.

> Huang, W., Kobayashi, S., &amp; Tanji, H. (2008). Updating an input-output matrix with sign-preservation: Some improved objective functions and their solutions. Economic Systems Research, 20(1), 111-123. Available from <https://doi.org/10.1080/09535310801892082>.

> Huber, P. J. (1964). Robust estimation of a location parameter. The Annals of Mathematical Statistics, 35(1), 73-101. Available from <https://doi.org/10.1214/aoms/1177703732>.

> Junius, T., &amp; Oosterhaven, J. (2003). The solution of updating or regionalizing a matrix with both positive and negative entries. Economic Systems Research, 15(1), 87-96. Available from <https://doi.org/10.1080/0953531032000056954>.

> Lenzen, M., Gallego, B., &amp; Wood, R. (2009). Matrix balancing under conflicting information. Economic Systems Research, 21(1), 23-44. Available from <https://doi.org/10.1080/09535310802688661>.

> McNeil, S., &amp; Hendrickson, C. (1985). A regression formulation of the matrix estimation problem. Transportation Science, 19(3), 278-292. Available from <https://doi.org/10.1287/trsc.19.3.278>.

> Mínguez, R., Oosterhaven, J., &amp; Escobedo, F. (2009). Cell-corrected RAS method (CRAS) for updating or regionalizing an input-output matrix. Journal of Regional Science, 49(2), 329-348. Available from <https://doi.org/10.1111/j.1467-9787.2008.00594.x>.

> Mosteller, F. (1968). Association and estimation in contingency tables. Journal of the American Statistical Association, 63(321), 1-28. Available from <https://doi.org/10.1080/01621459.1968.11009219>.

> Robinson, S., Cattaneo, A., &amp; El-Said, M. (2001). Updating and estimating a social accounting matrix using cross entropy methods. Economic Systems Research, 13(1), 47-64. Available from <https://doi.org/10.1080/09535310120026247>.

> Stone, R. (1961). Input-Output and National Accounts. Organisation for European Economic Co-operation.

> Stone, R., Champernowne, D. G., &amp; Meade, J. E. (1942). The precision of national income estimates. The Review of Economic Studies, 9(2), 111-125. Available from <https://doi.org/10.2307/2967664>.

> Taplin, R. H., &amp; Raftery, A. E. (1994). Analysis of agricultural field trials in the presence of outliers and fertility jumps. Biometrics, 50(3), 764-781. Available from <https://doi.org/10.2307/2532790>.

> Temursho, U., Oosterhaven, J., &amp; Cardenete, M. A. (2021). A multi-regional generalized RAS updating technique. Spatial Economic Analysis, 16(3), 271-286. Available from <https://doi.org/10.1080/17421772.2020.1825782>.

> Temurshoev, U., Miller, R. E., &amp; Bouwmeester, M. C. (2013). A note on the GRAS method. Economic Systems Research, 25(3), 361-367. Available from <https://doi.org/10.1080/09535314.2012.746645>.

> van der Ploeg, F. (1984). Generalized least squares methods for balancing large systems and tables of national accounts. Review of Public Data Use, 12(1), 17-33.

## License

GNU General Public License, version 3 (GPL-3.0-only). See [LICENSE](LICENSE).
