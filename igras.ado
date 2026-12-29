*! version 2.3.0  29dec2026  I I Bolotov
program define igras, eclass byable(recall)
	version 16.0
	/*
		igras estimates Imputation-Initialized Generalized RAS (iGRAS). Stage 1
		fits the incomplete table once with tmpinvi (backend tmpinvl2 or
		tmpinv); stage 2 balances the whole fitted table to the row and column
		totals with igras_balance, the generalized RAS method of Temurshoev,
		Miller and Bouwmeester (2013), which keeps zeros and signs. With
		noimpute, stage 1 is skipped and the complete table in ival() is
		balanced directly (pure GRAS).

		With arow(), acol(), serow(), secol(), bsub(), sesub(), sub(),
		history() or conflict(rescale), igras completes the older table with
		an earlier one, reconciles uncertain new totals and subtotals and
		estimates standard errors (_igras_reconcile below). With doubt, they
		also cover the doubt whether a subtotal or the updated table is wrong
		where the two are far apart.

		The balanced table is the main result: e(X), with the seed, the
		targets and the GRAS diagnostics in e(X_seed), e(gras_brow),
		e(gras_bcol) and e(gras_*), and the results of version 2.0 in e(se),
		e(lower), e(upper) and e(rec_*). The stage 1 results of tmpinvi stay
		in e(), its fitted table as e(X_first) and its call as
		e(seed_cmdline). igras, firststage replays them, firststage(name)
		stores them as estimates of their own. estat balance and estat change
		describe stage 2; other estat subcommands are passed to tmpinvi.

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 29 December 2026
	*/
	tempname seed fit info hold
	gettoken sub args : 0, parse(" ,")
	local estat = "`sub'"=="estat"
	// noimpute and ival() always ask for an estimation, even if the margins
	// are missing.
	if `estat' | replay() &                                                 ///
		!ustrregexm(`"`0'"', "b(row|col)[(]|ival[(]|(^|[ ,])noimp") {
		if _by() error 190
		if "`e(cmd)'" != "igras" error 301
		if `estat' {
			// balance and change describe stage 2 and leave e() alone.
			gettoken what rest : args, parse(" ,")
			local n = strlen(`"`what'"')
			if `n'>=3 & `"`what'"'==substr("balance",1,`n') {
				_igras_estat_balance `rest'
				exit
			}
			if `n'>=2 & `"`what'"'==substr("change",1,`n') {
				_igras_estat_change `rest'
				exit
			}
			// Every other subcommand belongs to the first stage.
			if "`e(seed_cmd)'"=="none" {
				di as err "estat `what' requires a first stage; without "   ///
					"an imputation use estat balance or estat change"
				exit 321
			}
		}
		else if ustrregexm(`"`0'"', "first[a-z]*[(]") {
			// Store the estimates of tmpinvi after the fit.
			syntax , FIRSTstage(name)
			_igras_first `firststage'
			exit
		}
		else syntax [, FIRSTstage REDuced(numlist int max=1) PYthon L2]
		if ("`python'"!="" & "`e(seed_cmd)'"!="tmpinv") |                   ///
		   ("`l2'"!="" & "`e(seed_cmd)'"!="tmpinvl2") {
			di as err "replay requires the backend used to estimate the seed"
			exit 198
		}
		// The L2 backend loads a saved block on replay. Keep the two
		// whole tables and diagnostics across that change of estimates.
		if "`e(seed_cmd)'"=="none" & "`firststage'`reduced'"!="" {
			di as err "firststage and reduced() require an imputed seed"
			exit 198
		}
		// The balanced table is the main result. A plain replay shows
		// stage 2 and leaves e() as it is.
		if !`estat' & "`firststage'`reduced'`python'`l2'"=="" {
			_igras_replay
			exit
		}
		matrix `seed' = e(X_seed)
		matrix `fit' = e(X)
		matrix `info' = e(gras_info)
		local backend `e(seed_cmd)'
		local firststage `e(firststage)'
		// Read the two command lines without expanding their macros.
		mata: st_local("cmdline",st_global("e(cmdline)"))
		mata: st_local("seedline",st_global("e(seed_cmdline)"))
		local route `e(rec_route)'
		local reports `e(rec_reports)'
		local notes `"`e(rec_notes)'"'
		foreach s in se lower upper rec_rows rec_cols rec_subtotals         ///
			rec_info rec_doubt gras_brow gras_bcol X_first {
			tempname `s'
			capture confirm matrix e(`s')
			if !_rc matrix ``s'' = e(`s')
		}
		if "`reduced'" != "" local options reduced(`reduced')
		// Loading a block replaces e(). Restore the fit on error. On
		// success keep the block diagnostics and both whole tables.
		_est hold `hold', copy restore
		// The backend works on its own results: its table, names and call.
		mata: _igras_strip()
		if `estat' {
			`backend' estat `args'
			local quietly quietly
		}
		else {
			di as txt "Stage 1: TMPinvi seed (before balancing)"
			`backend', `options'
		}
		`quietly' _igras_post `seed' `fit' `info' `backend'
		_igras_keep `gras_brow' `gras_bcol' `X_first'
		ereturn local seed_cmdline `"`macval(seedline)'"'
		if "`route'"!="" {
			`quietly' _igras_report `se' `lower' `upper' `rec_rows'         ///
				`rec_cols' `rec_subtotals' `rec_info' `rec_doubt' `route'   ///
				`reports' `"`notes'"'
		}
		ereturn local cmdline `"`macval(cmdline)'"'
		ereturn local firststage `firststage'
		_est drop `hold'
		exit
	}
	// Failed estimation must not expose a prior result or an intermediate
	// TMPinvi fit. Replay above still operates on the last successful fit.
	local group 0
	if "`_byvars'"!="" local group `=_byindex()' `_byindex'
	capture noisily _igras_estimate `group' `0'
	if _rc {
		local rc = _rc
		ereturn clear
		exit `rc'
	}
	local line = strltrim(`"`macval(0)'"')
	local sep = cond(substr(`"`macval(line)'"',1,1)==",",""," ")
	ereturn local cmdline `"igras`sep'`macval(line)'"'
end

program define _igras_estimate, eclass
	version 16.0
	gettoken group 0 : 0
	if `group' gettoken index 0 : 0
	tempname seed fit info se lower upper rec_rows rec_cols rec_subtotals   ///
		rec_info rec_doubt trow tcol first
	tempvar id es
	tempfile output
	syntax [anything] [if] [in], BROW(string) BCOL(string) [                ///
		GRASTOLerance(string) GRASITERations(integer 1000)                  ///
		Get(namelist) DOUBLE UPdate REPLACE FORCE FORmat(string)            ///
		PREestimation(string asis) ILOWERbound(name) IUPPERbound(name)      ///
		POSTestimation(string asis)                                         ///
		LOWERbound(string) UPPERbound(string) EXACTdiagonal                 ///
		i(string) j(string) Slackvars(string) Z(name) SYMmetric             ///
		noIMPute AROW(string) ACOL(string) SEROW(string) SECOL(string)      ///
		BSUB(string) SESUB(string) SUB(name) HISTory(namelist)              ///
		REPORTs(string) CONFLict(string) LEVel(string) DOUBT                ///
		DOUBTs(string) FIRSTstage(name) *]
	if "`firststage'"!="" {
		if `group' error 190
		// Check the sample variable before get() can replace data.
		_igras_name `firststage'
	}
	if (`"`i'"'!="" & real(`"`i'"')!=1) | (`"`j'"'!="" & real(`"`j'"')!=1)  ///
		| "`slackvars'`z'`symmetric'"!="" {
		di as err "iGRAS requires ungrouped equality margins; "             ///
			"no Z() or symmetric"
		exit 198
	}
	if "`impute'"!="" & (!inlist(`"`anything'"',"","full") |                ///
		trim(`"`preestimation'`postestimation'`i'`j'`update'"')!="") {
		di as err "noimpute does not accept blocks, i(), j(), update, "     ///
			"preestimation() or postestimation()"
		exit 198
	}
	if `"`reports'"'=="" local reports huber
	if `"`conflict'"'=="" local conflict error
	if !inlist(`"`reports'"',"huber","gls","bounded") |                     ///
		!inlist(`"`conflict'"',"error","rescale") {
		di as err "reports() must be huber, gls or bounded, conflict() "    ///
			"must be error or rescale"
		exit 198
	}
	// Every level between 0 and 100 counts, not only those of cilevel.
	if `"`level'"'=="" local level = c(level)
	if !(real(`"`level'"')>0 & real(`"`level'"')<100) {
		di as err "level() must be a number between 0 and 100"
		exit 198
	}
	// doubt and doubt(numbers) are one option for the user.
	mata: (void) _igras_shares()
	// Without a new option the code of version 1.0 runs.
	local extended = "`conflict'"=="rescale" |                              ///
		`"`arow'`acol'`serow'`secol'`bsub'`sesub'`sub'`history'"'!=""
	// Keep the decimal literal intact: syntax's real option shortens it.
	if `"`grastolerance'"'=="" local grastolerance 1e-10
	confirm number `grastolerance'
	if !inrange(`grasiterations',1,2147483647) | real("`grastolerance'")<=0 ///
		| real("`grastolerance'")>=1 {
		di as err "iGRAS requires positive grasiterations() and "           ///
			"grastolerance() in (0,1)"
		exit 198
	}
	if "`format'"!="" confirm format `format'
	if "`anything'"=="" local anything full
	if "`anything'"!="full" {
		numlist "`anything'", integer min(2) max(2) range(>=3)
	}
	// As in tmpinvi, retain original observation order through get() and by:.
	// Names in ival() are written out before temporary variables exist: *
	// would find them, too.
	if "`get'"!="" | `group' {
		capture _igras_known, `options'
		quietly generate long `id' = _n
		preserve
	}
	if `group' quietly keep if `index' == `group'
	if trim(`"`preestimation'"')!="" {
		`preestimation'
	}
	// Resolve dynamic string scalars once, after the preparatory hook.
	local constraints `exactdiagonal'
	foreach side in lowerbound upperbound {
		if "`i`side''"!="" {
			confirm scalar `i`side''
			local `side' = `i`side''
		}
		if "``side''"!="" local constraints `constraints' `side'(``side'')
	}
	// A postestimation hook can change a control matrix or variable.
	// Keep the values supplied to the solver, selecting rows by e(sample).
	local targetrow `brow'
	local targetcol `bcol'
	if trim(`"`postestimation'"')!="" {
		foreach side in row col {
			capture confirm matrix `b`side''
			if !_rc {
				tempname target`side'
				matrix `target`side'' = `b`side''
			}
			else {
				tempvar target`side'
				quietly clonevar `target`side'' = `b`side''
			}
		}
		local options `"`options' postestimation(`postestimation')"'
	}
	local known
	capture _igras_known, `options'
	if "`impute'"!="" | `extended' {
		// Observations without a total leave the table, as in tmpinvi.
		mark `es' `if' `in'
		foreach side in row col {
			capture confirm matrix `b`side''
			if _rc markout `es' `b`side''
		}
		local full0 `"`0'"'
		local 0 `", `options'"'
	}
	if "`impute'"!="" {
		// Pure GRAS: the complete table in ival() is the seed. Only ival()
		// may remain among the options meant for the solver.
		syntax , IVAL(varlist numeric)
		local options
		local 0 `"`full0'"'
		foreach v of local ival {
			quietly count if `es' & missing(`v')
			if r(N) {
				di as err "noimpute requires a complete table; "            ///
					"`v' has missing values"
				exit 416
			}
		}
		quietly count if `es'
		if !r(N) error 2000
	}
	if `extended' {
		if "`impute'"=="" {
			syntax [, IVAL(varlist numeric) *]
			local 0 `"`full0'"'
		}
		foreach side in lowerbound upperbound {
			_igras_numbers `side' ``side''
		}
		local solver = "`anything'"!="full" |                               ///
			trim(`"`preestimation'`options'"')!=""
		local prior = cond("`ival'"=="","","ival(`ival')")
		local seedcmd `"tmpinvi `anything' if `es', `prior' `options'"'
		mata: _igras_reconcile("`es'")
		local backend = cond("`route'"=="tmpinvi","`e(cmd)'","none")
		// _igras_reconcile left the targets given to GRAS in trow, tcol.
	}
	else if "`impute'"!="" {
		mkmat `ival' if `es', matrix(`seed')
		local backend none
	}
	else {
		di as txt "Stage 1: TMPinvi seed (before balancing)"
		// The known cells tell small values from rounding noise of the fit.
		// They are copied, because a postestimation hook can change them.
		foreach v of local known {
			tempvar copy
			quietly generate double `copy' = `v'
			local copies `copies' `copy'
		}
		tmpinvi `anything' `if' `in', brow(`brow') bcol(`bcol')             ///
			`constraints' `options'
		local backend `e(cmd)'
		mata: st_local("seedline",st_global("e(cmdline)"))
		matrix `seed' = e(X)
		matrix `first' = e(X)
		mata: st_local("bad", strofreal(any(st_matrix("e(replaced)"):!=0)))
		if `bad' {
			di as err "iGRAS requires a complete fit without replaced cells"
			exit 459
		}
		quietly generate byte `es' = e(sample)
		mata: st_replacematrix("`seed'",_igras_fit(st_matrix("`seed'"),     ///
			"`copies'"=="" ? J(0,0,.) :                                     ///
			st_data(.,tokens("`copies'"),"`es'")))
	}
	if !`extended' {
		igras_balance `seed' if `es', brow(`targetrow') bcol(`targetcol')   ///
			tolerance(`grastolerance') iterations(`grasiterations')         ///
			`constraints'
		matrix `fit' = r(X)
		matrix `info' = r(info)
		// The targets as igras_balance read them: a matrix or a variable.
		foreach side in row col {
			capture confirm matrix `target`side''
			if !_rc matrix `t`side'' = `target`side''
			else quietly mkmat `target`side'' if `es', matrix(`t`side'')
		}
	}
	matrix `trow' = vec(`trow')
	matrix `tcol' = vec(`tcol')'
	local names : rowfullnames `fit'
	matrix rownames `trow' = `names'
	matrix colnames `trow' = target
	local names : colfullnames `fit'
	matrix colnames `tcol' = `names'
	matrix rownames `tcol' = target
	if "`firststage'"!="" & "`backend'"=="none" {
		di as err "firststage() requires an estimate by tmpinvi"
		exit 198
	}
	// Only a successfully balanced table can reach getmata.
	if "`get'"!="" {
		local n : word count `get'
		if `n'>1 & `n'!=colsof(`fit') {
			di as err "get() must be a stub or one name per column"
			exit 198
		}
		if `n'==1 {
			mata: st_local("get", invtokens("`get'" :+                      ///
				strofreal(1..cols(st_matrix("`fit'")))))
		}
		if "`firststage'"!="" {
			local sample _est_`firststage'
			if `: list sample in get' {
				di as err "get() would overwrite `sample'"
				exit 110
			}
		}
		if `group'>1 & "`update'`replace'"=="" local update update
		quietly keep if `es'
		tempname solution
		mata: `solution' = st_matrix("`fit'")
		capture noisily getmata (`get')=`solution', `double' `update'       ///
			`replace' `force'
		local rc = _rc
		mata: mata drop `solution'
		if `rc' exit `rc'
		if "`format'"!="" format `format' `get'
	}
	if "`get'"!="" | `group' {
		quietly keep `id' `es' `get'
		quietly save `output', replace
		restore
		if "`replace'"!="" local update update
		quietly merge 1:1 `id' using `output', `update' `replace' nogen
		quietly replace `es'=0 if missing(`es')
	}
	if "`backend'"=="none" ereturn post, esample(`es')
	else ereturn repost, esample(`es')
	// Store the original fit, with its own e(X) and estimation sample.
	if "`firststage'"!="" estimates store `firststage'
	_igras_post `seed' `fit' `info' `backend'
	_igras_keep `trow' `tcol' `first'
	ereturn local seed_cmdline `"`macval(seedline)'"'
	ereturn local firststage `firststage'
	if `extended' {
		_igras_report `se' `lower' `upper' `rec_rows' `rec_cols'            ///
			`rec_subtotals' `rec_info' `rec_doubt' `route' `reports'        ///
			`"`notes'"'
	}
end

program define _igras_known
	version 16.0
	// Variables of ival() among the options of tmpinvi, with full names.
	syntax [, IVAL(varlist numeric) *]
	if "`ival'"=="" exit
	c_local known `ival'
	c_local options `"ival(`ival') `options'"'
end

program define _igras_post, eclass
	version 16.0
	args seed fit info backend
	local j 0
	foreach s in converged iterations seed_error row_error col_error error {
		local ++j
		ereturn scalar gras_`s' = el(`info',1,`j')
	}
	ereturn matrix X_seed = `seed'
	ereturn matrix X = `fit'
	ereturn matrix gras_info = `info'
	ereturn local seed_cmd `backend'
	ereturn local estat_cmd igras estat
	ereturn local cmd igras
	ereturn local title Imputation-Initialized Generalized RAS
	if "`backend'"!="none" di
	_igras_show
end

program define _igras_show
	version 16.0
	// The two lines of stage 2, after the fit and on replay.
	local stage = cond("`e(seed_cmd)'"=="none","","Stage 2: ")
	di as txt "`stage'GRAS converged in " as res e(gras_iterations)         ///
		as txt " sweeps; max scaled margin error "                          ///
		as res e(gras_seed_error)                                           ///
		as txt " -> " as res e(gras_error)
	di as txt "Final max absolute errors: rows " as res e(gras_row_error)   ///
		as txt ", columns " as res e(gras_col_error)
end

program define _igras_keep, eclass
	version 16.0
	// Targets of the balancing and the original fitted table of tmpinvi.
	args brow bcol first
	foreach s in brow bcol {
		capture confirm matrix ``s''
		if !_rc ereturn matrix gras_`s' = ``s''
	}
	capture confirm matrix `first'
	if !_rc ereturn matrix X_first = `first'
end

program define _igras_replay
	version 16.0
	// The main result: stage 2 and, with the options of version 2.0, the
	// reconciliation. e() is not changed.
	di as txt "`e(title)'"
	if "`e(seed_cmd)'"!="none" {
		di as txt "Stage 1: seed imputed by " as res "`e(seed_cmd)'"        ///
			as txt " (replay: {bf:igras, firststage})"
	}
	_igras_show
	if "`e(rec_route)'"!="" {
		mata: _igras_summary()
		local notes `"`e(rec_notes)'"'
		foreach note of local notes {
			di as txt "{p 0 6 2}Note: `note'{p_end}"
		}
	}
end

program define _igras_name
	version 16.0
	// A new name for stored estimates and a free sample variable.
	args name
	if "`name'"=="_all" {
		di as err "firststage() does not allow the name _all"
		exit 198
	}
	capture confirm name _est_`name'
	if _rc {
		di as err "firststage() allows names of at most 27 characters"
		exit 198
	}
	quietly estimates dir
	local names `r(names)'
	if `: list name in names' {
		di as err "estimates `name' already stored"
		exit 110
	}
	confirm new variable _est_`name'
end

program define _igras_first, eclass
	version 16.0
	// Store the results of tmpinvi under a new name after the fit. The
	// results of igras come back as they were.
	args name
	if "`e(seed_cmd)'"=="none" {
		di as err "firststage() requires an estimate by tmpinvi"
		exit 198
	}
	_igras_name `name'
	tempname hold
	_estimates hold `hold', copy restore
	mata: _igras_strip()
	estimates store `name'
	_estimates unhold `hold'
	ereturn local firststage `name'
end

program define _igras_estat_balance, rclass
	version 16.0
	// estat balance: the totals of the seed and of the balanced table.
	syntax [, noLIst FORmat(string)]
	if "`format'"=="" local format %12.0g
	confirm numeric format `format'
	tempname rows cols info
	mata: _igras_margins("`rows'","`cols'","`info'")
	di as txt _n "Totals before and after balancing (GRAS)"
	if "`list'"=="" {
		matlist `rows', format(`format') title("Rows") names(all)
		matlist `cols', format(`format') title("Columns") names(all)
		di
	}
	di as txt "Largest absolute gap, rows:    seed " as res el(`info',1,1)  ///
		as txt ", balanced " as res el(`info',1,2)
	di as txt "Largest absolute gap, columns: seed " as res el(`info',1,3)  ///
		as txt ", balanced " as res el(`info',1,4)
	local j 0
	foreach s in row_seed_error row_error col_seed_error col_error {
		local ++j
		return scalar `s' = el(`info',1,`j')
	}
	return matrix rows = `rows'
	return matrix cols = `cols'
end

program define _igras_estat_change, rclass
	version 16.0
	// estat change: the balanced table compared with the seed.
	syntax [, LIst FORmat(string)]
	if "`format'"=="" local format %12.0g
	confirm numeric format `format'
	tempname change ratio info
	mata: _igras_changes("`change'","`ratio'","`info'")
	di as txt _n "Change of the seed by balancing (GRAS)" _n
	local j 0
	foreach s in cells zeros negative changed signs {
		local ++j
		return scalar `s' = el(`info',1,`j')
	}
	foreach s in mean max max_relative wape {
		local ++j
		return scalar `s' = el(`info',1,`j')
	}
	di as txt "  Cells                        = " as res %10.0g return(cells)
	di as txt "  Zero cells of the seed       = " as res %10.0g return(zeros)
	di as txt "  Negative cells of the seed   = " as res %10.0g             ///
		return(negative)
	di as txt "  Changed cells                = " as res %10.0g             ///
		return(changed)
	di as txt "  Changed signs                = " as res %10.0g return(signs)
	di as txt "  Mean absolute change         = " as res %10.0g return(mean)
	di as txt "  Largest absolute change      = " as res %10.0g return(max)
	di as txt "  Largest relative change      = " as res %10.0g             ///
		return(max_relative)
	di as txt "  WAPE (percent of the seed)   = " as res %10.0g return(wape)
	if "`list'"!="" {
		matlist `change', format(`format') names(all)                       ///
			title("Balanced table minus seed")
	}
	return matrix change = `change'
	return matrix ratio = `ratio'
end

program define _igras_numbers
	version 16.0
	// Expand number lists without rounding literal double-precision numbers.
	gettoken name 0 : 0
	foreach token of local 0 {
		if real("`token'")<. | ustrregexm("`token'","^\.[a-z]?$") {
			local numbers `numbers' `token'
		}
		else {
			numlist "`token'", miss
			local numbers `numbers' `r(numlist)'
		}
	}
	c_local `name' `numbers'
end

program define _igras_report, eclass
	version 16.0
	// Post and show what the options of version 2.0 did.
	args se lower upper rows cols subtotals info doubt route reports notes
	local j 0
	foreach s in g tau_row tau_col phi a b factor updates held rounds level {
		local ++j
		ereturn scalar rec_`s' = el(`info',1,`j')
	}
	foreach s in rows cols subtotals info doubt {
		capture confirm matrix ``s''
		if !_rc ereturn matrix rec_`s' = ``s''
	}
	foreach s in se lower upper {
		ereturn matrix `s' = ``s''
	}
	ereturn local rec_notes `"`notes'"'
	ereturn local rec_reports `reports'
	ereturn local rec_route `route'
	mata: _igras_summary()
	foreach note of local notes {
		di as txt "{p 0 6 2}Note: `note'{p_end}"
	}
end

* iGRAS 2.0 ***************
/*
	Older totals, uncertain new totals, subtotals and standard errors. igras
	comes here only if one of the new options is used. The four steps are
	separate functions: _igras_older(), _igras_totals(), igras_balance and
	_igras_subtotals(). All of them work on the whole table, one vector entry
	per cell (row by row). The weight of a cell is its size w = |y|; zero and
	fixed cells have weight 0 and drop out, and the signs of the cells
	cancel. A cell without a limit has the limits -1e300 and 1e300.
*/
version 16.0
mata:
mata set matastrict on

// What the earlier tables teach (on = 0: nothing).
struct _igras_learned {
	real scalar on, phi, size, updates
	real colvector tau2
	real rowvector law
}

// Result of step 1: the completed older table Z. u: weights of its missing
// cells, open: missing cells that no total determines.
struct _igras_old {
	string scalar route
	string rowvector notes
	real matrix prior, Z, lo, hi, u, open
	struct _igras_learned scalar learned
}

// Result of step 2: estimate = gain * given totals. S: variances of the
// given totals, grow*grow': covariance of the growth of the totals, rest:
// share of the prior estimate, I - gain before the gaps are closed.
struct _igras_total {
	real colvector estimate, S
	real matrix gain, rest, grow
	real scalar g, factor
}

// An independent source of error of the balanced table. kind 1: update of
// the table (o: variances of its cells), 2: new totals and their growth, 3:
// completion of the older table (o: variances of its missing cells, u:
// their weights, D: new over older size). cell, line, group: variances of
// the cells, totals and subtotals, size: of the cells before their errors
// cancel. V: covariances of cells and subtotals, G: of the subtotals. H:
// what the totals have of their own errors. The other matrices belong to the
// products in _igras_times().
struct _igras_source {
	real scalar kind, nr
	real colvector w, o, u, D, size, cell, line, group
	real matrix P, J, rest, R, Q, V, G, H, N
}

// Errors of the balanced table as sums of independent ones of variance 1: u
// of the update (root: their sizes in the cells), t of the totals (H: what
// the totals have of them). A sum x of cells is a column (x \ m): it is
// written as x + B'm, where x is 0 in the cells of the tree. N: connected
// parts of the table, last: their least precise lines, side: their signs in
// N, size: size of the errors that an entry of such a column brings, free:
// cells that can move, number: number of the errors, miss: what the table
// misses of its totals.
struct _igras_noise {
	real scalar nr, number
	real colvector w, root, last, side, size, free, miss
	real matrix P, H, rest, N, tree
}

// Conditions of step 4 after _igras_settle(): own errors s of the first
// ones, steps S of the elimination, the largest error of each (row), and
// independent combinations Y with their coefficients Q on all errors.
struct _igras_settled {
	real colvector s, size, row
	real matrix S, Q, Y
}

// Result of _igras_pulled(): sums without what the conditions carry, change
// of the errors, and what the conditions lose of their own forces (with the
// forces f: all changes together, and the shares times f).
struct _igras_pull {
	real matrix a, e, share
}

// Problem of step 4: balanced table y, subtotals b (standard errors s, cells
// L, as sums A), limits, their tolerances. lines: variances of the totals, gap:
// what the subtotals miss, size: size of the values in it, rough: their
// rounding, most: sizes of the subtotals, use: those that exact information
// does not determine, absurd: those that would move the table absurdly far,
// limit: distance in standard errors from which on their pull is constant.
struct _igras_problem {
	struct _igras_noise scalar noise
	real colvector y, b, s, lo, hi, tol, slack, lines, size, gap, rough, most
	real colvector use, absurd, limit
	real matrix L, A
}

// Result of step 4: table x, gain K of the subtotals, their variances s1,
// number of rounds. exact: cells, totals and subtotals that exact information
// determines, one below the other, worst: subtotal that fits least (0 if the
// table and the subtotals agree within their errors).
struct _igras_step {
	real colvector x, s1, exact
	real matrix K
	real scalar rounds, worst
}

// Option doubt: a pattern says which figures are wrong. It changes the flags U
// of another one, the base. l: its log weight against the base, b, N: what it
// does to the errors of the flags, see _igras_changed().
struct _igras_pattern {
	real scalar l
	real colvector U, b
	real matrix N
}

// Patterns x with their probabilities p, counted several times.
struct _igras_some {
	pointer(struct _igras_pattern scalar) colvector x
	real colvector p
	real scalar times
}

// Flags of the figures and states of the sums, see _igras_model(). reports,
// tables: number of the flags of both kinds, odds, C, X: see the option doubt
// below. flags, states: flags of a sum and its states (one per row), size,
// start: number of states of a sum and place of the first one but one in the
// list of all states, whose sums and numbers are of and no. at: subtotal of a
// flag, same: sum that a subtotal reports, more, jump: additional standard
// errors of a wrong report and of a wrong value of the table. The others are
// only set by _igras_rough().
struct _igras_flags {
	real scalar reports, tables
	real colvector odds, size, start, of, no, at, coef, more, jump, same
	real colvector v, rest
	real matrix C, X, M, R, member, effect
	pointer(real matrix) colvector flags, states
}

// One pattern as the base (at: state of every sum, z: its flags), see
// _igras_rebase().
struct _igras_base {
	real scalar l
	real colvector at, z, a, w, cost, rest
	real matrix O, J, back, effect
	pointer(real colvector) colvector sets
}

// Result of _igras_search(). one: patterns that change one sum (all states of
// all sums), two: those that change two sums (a list for each of the pairs),
// ends: other patterns where the search ended (states of all sums, one row
// each).
struct _igras_found {
	struct _igras_base scalar base
	pointer(struct _igras_pattern scalar) colvector one
	pointer(pointer(struct _igras_pattern scalar) colvector) colvector two
	real matrix pairs, ends
}

// Tree of the patterns, see _igras_patterns(): a level for each of the n flags
// (odds: their log odds). way: for every flag a matrix with a row for every
// node. It holds the node to which the way without the flag leads, and the one
// with it, or 0 if no pattern takes this way. V: vectors at the root (m rows),
// N: covariance matrices of the units.
struct _igras_branches {
	real scalar n, m
	real colvector odds
	pointer(real matrix) rowvector way, N
	pointer(real matrix) colvector V
}

// A flag that is set in some nodes: its errors a in the vectors, d, and what
// it leaves of the vectors, see _igras_set().
struct _igras_flag {
	real colvector d
	real matrix a
	pointer(real matrix) colvector V
}

// Averages over the patterns behind some nodes, a row for every node: log
// weight l, probabilities p of the f later flags, their errors M in the vectors
// h and units (first all of the first flag), and A: products of their gains
// for all matrices N (which run fastest), flag by flag.
struct _igras_level {
	real colvector l
	real matrix p, M, A
}

// Patterns that have been weighed, see _igras_probable(): numbers no, log
// weights logs, done: all near ones were weighed, too, peak: none of them is
// better. key, place: table to find them, see _igras_find(). size, bits, unit:
// states and flags of the sums, and what a state adds to the number, near:
// near states of the states of a sum, of: sum that a near pattern changes.
struct _igras_weighed {
	real colvector no, logs, done, peak, key, place, size, bits, unit, of
	pointer(real matrix) colvector near
}

// Averages over the patterns, see _igras_weigh() and _igras_average().
struct _igras_mean {
	real scalar lost, near
	real colvector p, a
	real matrix T, more
	pointer(real matrix) rowvector A
}

// Result of the option doubt: probabilities that a report or the value of the
// table is wrong, mean x of all patterns, and the standard errors s of the
// subtotals that belong to it, gain K. row, coef, T, A: what the errors of the
// flags do, see _igras_weigh() and _igras_spread(). near: the averages are only
// approximate.
struct _igras_doubts {
	real scalar near
	real colvector report, table, s, x, row, coef
	real matrix K, T
	pointer(real matrix) rowvector A
}

void _igras_stop(real scalar rc, string scalar message)
{
	errprintf("%s\n",message)
	exit(rc)
}

real matrix _igras_larger(real matrix a, real matrix b)
{
	return(a:*(a:>=b) + b:*(a:<b))
}

real matrix _igras_smaller(real matrix a, real matrix b)
{
	return(a:*(a:<=b) + b:*(a:>b))
}

// Places that are not 0, always one below the other.
real colvector _igras_which(real colvector v)
{
	real matrix k
	k = selectindex(v)
	return(length(k) ? colshape(k,1) : J(0,1,.))
}

// First place of the largest number.
real scalar _igras_first(real colvector v)
{
	return(selectindex(v:==max(v))[1])
}

// x without the entries that are only rounding noise of their terms (size).
real matrix _igras_trim(real matrix x, real matrix size, real scalar tol)
{
	return(x:*(abs(x):>tol*size))
}

// A fit of TMPinvi without rounding noise: a cell of at most 1e-12 of the
// largest one gets its known value (prior), if the fit has not changed it, and
// is zero otherwise.
real matrix _igras_fit(real matrix fit, real matrix prior)
{
	real colvector x, y, k
	real scalar none
	x = colshape(fit,1)
	none = 1e-12*max(abs(x))
	y = J(rows(x),1,0)
	if (length(prior)==length(x)) {
		y = colshape(prior,1)
		y = editmissing(y:*(abs(x-y):<=none),0)
	}
	k = selectindex(abs(x):<=none)
	if (length(k)) x[k] = y[k]
	return(colshape(x,cols(fit)))
}

// ---- Row and column sums of a table and what is needed of their matrix B

// B x for every column of x: row sums, then column sums.
real matrix _igras_of(real matrix x, real scalar nr)
{
	real matrix a, y
	real scalar k
	y = J(nr+rows(x)/nr,cols(x),0)
	for (k=1; k<=cols(x); k++) {
		a = colshape(x[.,k],rows(x)/nr)
		y[.,k] = rowsum(a) \ colsum(a)'
	}
	return(y)
}

// B'm for every column of m: m[i] + m[nr+j] at cell (i, j).
real matrix _igras_back(real matrix m, real scalar nr)
{
	return(m[|1,1 \ nr,cols(m)|]#J(rows(m)-nr,1,1) +
	       J(nr,1,1)#m[|nr+1,1 \ rows(m),cols(m)|])
}

// B diag(v) B'.
real matrix _igras_gram(real colvector v, real scalar nr)
{
	real matrix a
	a = colshape(v,rows(v)/nr)
	return((diag(rowsum(a)),a) \ (a',diag(colsum(a))))
}

// b'Mb, where b is the column of B that belongs to the cell.
real colvector _igras_quad(real matrix M, real scalar nr)
{
	real scalar n
	n = rows(M)
	return(_igras_back(diagonal(M),nr) + colshape(M[|1,nr+1 \ nr,n|],1) +
	       colshape(M[|nr+1,1 \ n,nr|]',1))
}

// Generalized inverse V*V' of a symmetric matrix: _igras_root() is V,
// _igras_pinv() the product. The matrix is scaled to a unit diagonal first,
// so that lines of very different size are treated alike.
real matrix _igras_root(real matrix G, real scalar tol)
{
	real matrix V
	real colvector d
	real rowvector e, k
	if (hasmissing(G)) {
		_igras_stop(504,"the tables or totals are too large or too small")
	}
	d = sqrt(_igras_larger(diagonal(G),0))
	d = d + (d:==0)
	symeigensystem((G+G'):/(2*d*d'),V=.,e=.)
	k = selectindex(e:>tol*max((e,0)))
	if (!length(k)) return(J(rows(G),0,0))
	return(V[.,k]:/d:/sqrt(e[k]))
}

real matrix _igras_pinv(real matrix G, real scalar tol)
{
	real matrix V
	V = _igras_root(G,tol)
	return(V*V')
}

// Variances v, computed as the difference of variances of a given size:
// what is below 1e-10 of this size is rounding noise.
real colvector _igras_clean(real colvector v, real colvector size)
{
	return(abs(v):*(size:>0):*(v:>1e-10*size))
}

// The smaller one of the numbers v of its row and its column at every cell.
real colvector _igras_both(real colvector v, real scalar nr)
{
	return(_igras_smaller(v[|1 \ nr|]#J(rows(v)-nr,1,1),
		J(nr,1,1)#v[|nr+1 \ rows(v)|]))
}

// This size for b'P*N*P*b (N: variances, not negative) at every cell. If it
// is itself zero but for rounding, the sum without signs gives the limit.
real colvector _igras_size(real matrix P, real matrix N, real scalar nr)
{
	return(_igras_larger(_igras_quad(P*N*P,nr),
		1e-4*_igras_quad(abs(P)*N*abs(P),nr)))
}

// ---- Step 1: complete the older table and learn from earlier ones --------

// GRAS through igras_balance; rc is its return code.
real matrix _igras_gras(real matrix x, real colvector b,
                        string scalar options, real scalar quietly,
                        real scalar rc)
{
	string rowvector t
	t = st_tempname(3)
	st_matrix(t[1],x)
	st_matrix(t[2],b[|1 \ rows(x)|])
	st_matrix(t[3],b[|rows(x)+1 \ rows(b)|])
	rc = _stata("igras_balance " + t[1] + ", brow(" + t[2] + ") bcol(" +
	            t[3] + ") " + options,quietly)
	if (rc==1) exit(1)
	return(rc ? J(0,0,.) : st_matrix("r(X)"))
}

// GRAS update of an earlier table. A line of one sign whose new total is
// zero becomes zero, the limit of the GRAS factor. Zero but for rounding is
// judged within the line: by its cells in x and by the known cells behind
// the new total (size: their sizes, added up by row and by column). A total
// of the other sign can only be rounding: there the largest total counts,
// too.
real matrix _igras_update(real matrix x, real colvector r, real colvector c,
	real colvector size, string scalar options, real scalar rc)
{
	real matrix z
	real colvector total, plus, minus, near, zero
	real scalar nr, most
	z = x
	nr = rows(x)
	total = r \ c
	most = max(abs(total))
	while (1) {
		plus = _igras_of(colshape(z:>0,1),nr):>0
		minus = _igras_of(colshape(z:<0,1),nr):>0
		near = _igras_larger(most*(total:*(plus-minus):<=0),
			_igras_larger(size,_igras_of(colshape(abs(z),1),nr)))
		zero = (plus:!=minus) :& (abs(total):<=1e-12*near)
		if (!any(zero)) break
		z = z:*!zero[|1 \ nr|]:*!zero[|nr+1 \ rows(zero)|]'
		total = total:*!zero
	}
	return(_igras_gras(z,total,options,1,rc))
}

// Takes the difference between the rows and the columns of each part (the
// columns of M) out of v, most of it from the large lines (size).
real colvector _igras_even(real colvector v, real matrix M,
                           real colvector size)
{
	return(v - size:*(M*((M'*v):/(abs(M)'*size))))
}

// min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0. The cells are
// z = max(y, 0) with y - q = u sg (m[i] + m[j]), one multiplier m per line,
// and the function of m to be minimized consists of quadratic pieces: Newton
// steps, each to the exact minimum along its direction, end after a few
// steps. Kept is y and not m, which can be larger by many orders. N: separate
// blocks of missing cells, see _igras_parts(); in each of them the totals d
// of the rows and of the columns agree. The gap of a line is compared with
// its size: a small line must not be lost beside a large one. whole: size of
// the lines with their known cells; a line may miss 1e-6 of it, because its
// total or its known cells are rounded.
real colvector _igras_nonnegative(real colvector q, real colvector u,
	real colvector sg, real colvector d, real matrix N,
	real colvector whole, real scalar nr)
{
	real matrix M, G
	real colvector line, size, limit, y, terms, best, total, z, sums, g, e
	real colvector use, p, v, most, w, turn, at, opens, closes, curve, slope
	real colvector change, lines
	real scalar n, k, least, idle, gap, apart, i, s
	n = rows(d)
	line = rowsum(abs(N)):>0
	size = _igras_larger(abs(d),_igras_of(q,nr))
	limit = _igras_larger(1e-6*whole,1e-8*max(size))
	y = terms = best = q
	total = d
	least = .
	idle = 0
	for (k=1; k<=500; k++) {
		z = _igras_larger(y,0)
		sums = _igras_of(z,nr)
		// Parts of a block that are connected by free cells; a line without
		// a free cell is a part of its own.
		M = _igras_parts(colshape(z:>0,n-nr))
		M = M,select(I(n),(line :& (rowsum(abs(M)):==0))')
		// Gaps of the lines, without the rounding noise in the sums of a
		// block and of a part. Free cells cannot close a gap between parts
		// (apart).
		g = _igras_even(_igras_of(sg:*z,nr)-total,N,size)
		e = M'*g
		apart = any(abs(e):>1e-14*(abs(M)'*_igras_larger(size,sums)))
		if (!apart) g = _igras_even(g,M,size)
		gap = max(select(abs(g):/_igras_larger(size,1e-4*sums),line))
		if (gap<least) {
			best = z
			least = gap
			idle = 0
		}
		else idle++
		if (least<=1e-15 | (idle>=5 & least<=1e-10)) break
		// Newton step with the free cells, or the parts move against each
		// other until cells at zero open.
		use = (z:>0):!=apart
		G = _igras_gram(u:*use,nr)
		p = apart ? -M*(_igras_pinv(M'*G*M,1e-14)*e) :
		            -_igras_pinv(G,1e-14)*g
		v = u:*sg:*_igras_back(p,nr)
		most = u:*_igras_back(abs(p),nr)
		v = v:*(abs(v):>1e-14*most)
		// The slope along p rises with the curvature sum(v^2/u) of the free
		// cells.
		w = editmissing(v:*v:/u,0)
		slope = -sum(w:*use)
		if (slope==0) break
		curve = sum(w:*(y:>0):*(v:>0))
		at = 0
		turn = selectindex((v:!=0) :& ((y:>0):==(v:<0)))
		i = rows(turn)
		if (i) {
			turn = turn[order((-y[turn]:/v[turn],turn),(1,2))]
			at = 0 \ -y[turn]:/v[turn]
			opens = w[turn]:*(v[turn]:>0)
			closes = (w[turn]-opens) \ 0
			curve = curve :+ runningsum(0 \ opens) +
				runningsum(closes[(i+1)::1])[(i+1)::1]
			slope = slope :+ (0 \ runningsum(curve[|1 \ i|]:*
				(at[|2 \ i+1|]-at[|1 \ i|])))
		}
		i = max(selectindex(slope:<0))
		if (curve[i]>0) s = at[i]-slope[i]/curve[i]
		else {
			// No cells with these signs have the totals: p proves it. If
			// only rounding is the cause, the smallest change of the totals
			// helps.
			if (sum(p:*d)>sum(abs(p):*limit)) break
			s = at[i]
			change = _igras_even(size:*p,N,size)
			total = total + slope[i]*change/sum(change:*p)
		}
		y = y + s*v
		terms = _igras_larger(_igras_larger(terms,abs(y)),s*most)
	}
	if (any(abs(_igras_of(sg:*best,nr)-d):>limit)) {
		_igras_stop(459,"the missing cells cannot meet the totals arow() " +
			"and acol() with the signs of the last earlier table; supply " +
			"a cell that changed its sign")
	}
	// Rounding noise in cells that are zero: small beside both of their
	// lines (with the known cells) and beside the start value of the cell or
	// the values that it has passed through.
	size = _igras_larger(whole,size)
	lines = _igras_smaller(size[|1 \ nr|]#J(n-nr,1,1),
		J(nr,1,1)#size[|nr+1 \ n|])
	return(best:*(best:>_igras_smaller(1e-12*lines,
		_igras_larger(1e-10*terms,1e-6*q))))
}

// Missing cells of the older table with totals r and c. G is the last
// earlier table, updated to these totals: it gives the signs and sizes.
void _igras_complete(struct _igras_old scalar old, real matrix unknown,
                     real matrix G, real colvector r, real colvector c)
{
	real matrix A, miss, sg, q, N
	real colvector a, size, d, n, plus, minus, zero, full, gap, rest
	real scalar nr, nc, big, least, whole, most, i, j, found
	A = editmissing(old.prior,0)
	miss = unknown
	nr = rows(A)
	nc = cols(A)
	a = r \ c
	big = max(abs(a))
	least = 1e-9*sum(abs(G))
	sg = (G:>=0) - (G:<0)
	// A cell that is zero in the earlier table starts from a small value.
	whole = max((abs(sum(r)),1e-9*sum(abs(r))))
	q = (G:==0):*(1e-4*_igras_larger(abs(r*c')/(whole>0 ? whole : 1),
		least)) + abs(G)
	while (1) {
		// What the known cells leave of the totals. Zero but for rounding
		// is judged by the total and the known cells of the line.
		size = _igras_larger(abs(a),_igras_of(colshape(abs(A),1),nr))
		d = a - _igras_of(colshape(A,1),nr)
		d = d:*(abs(d):>1e-10*size)
		// A cell that is alone in its row or column is given by the
		// total, and so is its sign.
		n = _igras_of(colshape(miss,1),nr)
		found = 0
		for (j=1; j<=nc & !found; j++) {
			for (i=1; i<=nr & !found; i++) {
				if (!miss[i,j] | (n[i]!=1 & n[nr+j]!=1)) continue
				A[i,j] = n[i]==1 ? d[i] : d[nr+j]
				miss[i,j] = 0
				found = 1
			}
		}
		if (found) continue
		// Cells of one sign that must add up to zero are zero.
		plus = _igras_of(colshape(miss:&(sg:>0),1),nr)
		minus = _igras_of(colshape(miss:&(sg:<0),1),nr)
		zero = (d:==0) :& ((plus:==0):!=(minus:==0))
		if (!any(zero)) break
		miss = miss :& (colshape(_igras_back(zero,nr),nc):==0)
	}
	// The totals may be rounded: a line without missing cells (full) may
	// miss its total, and so the rests of a separate block of missing cells
	// may disagree. Their difference is spread in proportion to them; no sign
	// changes.
	full = plus+minus:==0
	N = _igras_parts(miss)
	q = miss:*q
	gap = N'*d
	rest = abs(N)'*abs(d)
	most = max(!full:*_igras_larger(abs(d),_igras_of(colshape(q,1),nr)))
	if (any(full :& (abs(d):>1e-6*big)) | any(abs(gap):>
		_igras_larger(_igras_smaller(1e-2*rest,1e-6*big),1e-8*most))) {
		_igras_stop(459,"arow() and acol() disagree with the known cells " +
			"of ival()")
	}
	old.open = miss
	old.u = miss:*_igras_larger(q,least)
	old.Z = A
	if (any(miss)) {
		d = d - abs(d):*(N*(gap:/(rest+(rest:==0))))
		old.Z = A + sg:*colshape(_igras_nonnegative(colshape(q,1),
			colshape(old.u,1),colshape(sg,1),d:*!full,N,size,nr),nc)
	}
}

// Size-weighted variance of the log growth of the totals; below 1e-24 it is
// rounding noise.
real scalar _igras_growth(real colvector u, real colvector v)
{
	real colvector k, w, l
	real scalar tau2
	k = selectindex((u:>0) :& (v:>0))
	if (!length(k)) return(0)
	w = u[k]/sum(u[k])
	l = ln(v[k]:/u[k])
	l = l:-sum(w:*l)
	tau2 = sum(w:*l:*l)
	return(tau2>1e-24 ? tau2 : 0)
}

// Errors of a GRAS update g of a table that is known (x): errors and sizes
// relative to the mean size, and leverages. A cell that fills its row and
// its column almost alone follows from their totals (leverage 1 but for
// rounding): it says nothing about the errors.
real matrix _igras_errors(real matrix g, real matrix x, real matrix skip)
{
	real colvector w, h, u
	real scalar m
	w = colshape(abs(g),1)
	if (!any(w)) return(J(0,3,.))
	m = mean(select(w,w:>0))
	h = w:*_igras_quad(_igras_pinv(_igras_gram(w,rows(g)),1e-10),rows(g))
	u = colshape(g-x,1)
	u = u:*(abs(u):>1e-12*w)
	return(select((u/m,w/m,h),
		(w:>0) :& (colshape(skip,1):==0) :& (h:<1-1e-8)))
}

// Variance law of these errors: a share c grows with the square of the
// size, the rest with the size. Most likely c on a grid; the smallest one
// if several are equally likely.
real rowvector _igras_law(real matrix d)
{
	real colvector v
	real rowvector law
	real scalar best, k, c, s, f
	best = .
	for (k=0; k<=20; k++) {
		c = k/20
		v = ((1-c)*d[.,2] + c*d[.,2]:*d[.,2]):*(1:-d[.,3])
		s = mean(d[.,1]:*d[.,1]:/v)
		if (s==0) return((0,0))
		f = rows(v)*ln(s) + sum(ln(v))
		if (f<best-1e-6) {
			best = f
			law = (s*(1-c),s*c)
		}
	}
	return(law)
}

// Size of the errors of the update g of a table to x in the cells on;
// missing if there is none.
real scalar _igras_share(real matrix g, real matrix x, real matrix on)
{
	return(sum(on:*(x-g):*(x-g))/sum(on:*abs(g)))
}

// tables: earlier tables, oldest first, then the older table A itself. G
// is the update of the last earlier table to the totals of A.
void _igras_learn(struct _igras_old scalar old,
                  pointer(real matrix) rowvector tables, real matrix G,
                  real matrix miss, string scalar options)
{
	struct _igras_learned scalar l
	real matrix A, O, known, d, e, g, x
	real scalar n, k, rc
	string rowvector notes
	n = length(tables)
	A = *tables[n]
	O = *tables[n-1]
	known = (!miss) :& (G:!=0)
	l.on = 1
	l.size = any(G) ? mean(select(colshape(abs(G),1),colshape(G,1):!=0)) : 0
	// If no cell of the older table is known, the latest update of an earlier
	// table tells the size of the errors.
	l.phi = any(G) ? _igras_share(G,A,known) : 0
	notes = J(1,0,"")
	d = _igras_errors(G,A,miss)
	l.updates = rows(d)>0
	for (k=n-2; k>=max((1,n-3)); k--) {
		x = *tables[k+1]
		g = _igras_update(*tables[k],rowsum(x),colsum(x)',
			_igras_of(colshape(abs(x),1),rows(x)),options,rc)
		if (rc) {
			notes = notes,sprintf("earlier table %g could not be updated " +
				"to the next one and was left out",k)
			continue
		}
		if (l.phi>=.) l.phi = _igras_share(g,x,g:!=0)
		e = _igras_errors(g,x,J(rows(x),cols(x),0))
		d = d \ e
		l.updates = l.updates + (rows(e)>0)
	}
	// Errors below 0.01% of a mean cell: a smaller phi would make step 4
	// almost singular, so that rounding decides.
	if (l.phi>=.) {
		notes = "no known older cell and no earlier update tells the size " +
			"of the update errors: phi is unknown",notes
	}
	else if (l.phi<1e-8*l.size) {
		l.phi = 1e-8*l.size
		notes = (any(known) ?
			"the last earlier table predicts the older table" :
			"an earlier table predicts the next one") +
			" without error: phi was set to its lower limit",notes
	}
	if (rows(d)) l.law = _igras_law(d)
	if (l.updates>0 & l.updates<3) {
		notes = notes,sprintf("standard errors rest on %g earlier update%s " +
			"instead of 3",l.updates,(l.updates>1 ? "s" : ""))
	}
	if (!length(l.law)) {
		notes = notes,"no earlier update can be judged: no standard errors"
	}
	old.notes = old.notes,notes
	l.tau2 = _igras_growth(rowsum(O),rowsum(A)) \
	         _igras_growth(colsum(O)',colsum(A)')
	old.learned = l
}

// ---- Step 2: reconcile the new totals ------------------------------------

// Connected parts of the table: one column per part, 1 for its rows and -1
// for its columns. Within a part both sums of totals must agree.
real matrix _igras_parts(real matrix live)
{
	real matrix N
	real colvector a, n, id
	real rowvector b
	real scalar i, j, k
	a = 1::rows(live)
	b = J(1,cols(live),.)
	while (1) {
		for (j=1; j<=cols(live); j++) b[j] = min(select(a,live[.,j]))
		n = a
		for (i=1; i<=rows(live); i++) {
			// min() inside: with one column an empty selection has no row.
			n[i] = min((a[i],min(select(b,live[i,.]))))
		}
		if (n==a) break
		a = n
	}
	// A row without cells belongs to no part.
	a = a:/(rowsum(live):>0)
	id = any(a:<.) ? uniqrows(select(a,a:<.)) : J(0,1,.)
	N = J(rows(live)+cols(live),rows(id),0)
	for (k=1; k<=rows(id); k++) {
		N[.,k] = (a:==id[k]) \ -(b':==id[k])
	}
	return(N)
}

string scalar _igras_line(real scalar k, real scalar nr)
{
	return(k<=nr ? sprintf("row %g",k) : sprintf("column %g",k-nr))
}

// Largest difference of both sums of totals within a part.
real scalar _igras_gap(real matrix N, real colvector b)
{
	return(cols(N) ? max(abs(N'*b)) : 0)
}

// Sums of cells of both signs can be zero but for rounding.
real scalar _igras_whole(real colvector x)
{
	return(abs(sum(x))>1e-12*sum(abs(x)) ? sum(x) : 0)
}

// z: older table without its fixed cells; b0, s0: new totals and standard
// errors, net of fixed cells; size: sizes of the totals with fixed cells.
struct _igras_total scalar _igras_totals(real colvector z,
	real colvector b0, real colvector s0, real colvector size,
	struct _igras_learned scalar l, string scalar conflict,
	real scalar tol, real scalar nr, string rowvector notes)
{
	struct _igras_total scalar t
	real matrix N, H, Q, S, C, M, close
	real colvector b, s, empty, gone, v, q, m, own, none, lost
	real rowvector sums, share
	real scalar n, i, ratio, gap, phi
	n = rows(b0)
	N = _igras_parts(colshape(z,n-nr):!=0)
	empty = rowsum(abs(N)):==0
	gone = selectindex(empty :& (abs(b0):>
		_igras_larger(tol*size,1e-14*max(abs(b0)))))
	for (i=1; i<=length(gone); i++) {
		if (s0[gone[i]]==0) {
			_igras_stop(459,_igras_line(gone[i],nr) +
				" has no free cell but a nonzero exact total")
		}
	}
	for (i=1; i<=length(gone); i++) {
		notes = notes,_igras_line(gone[i],nr) +
			" has no free cell; its total was not used"
	}
	b = b0:*!empty
	s = s0:*!empty
	sums = (_igras_whole(b[|1 \ nr|]),_igras_whole(b[|nr+1 \ n|]))
	t.gain = I(n)
	t.S = s:*s
	t.rest = t.grow = J(n,n,0)
	t.g = .
	t.factor = 1
	if (!any(s)) {
		if (_igras_gap(N,b)>tol*max(1 \ abs(b))) {
			if (conflict=="error") {
				_igras_stop(459,"inconsistent grand totals: state the " +
					"standard errors of the totals or use conflict(rescale)")
			}
			if (sums[1]*sums[2]<=0) {
				_igras_stop(459,"grand totals of different sign cannot be " +
					"rescaled")
			}
			b = b:*(J(nr,1,(sums[1]+sums[2])/2/sums[1]) \
			        J(n-nr,1,(sums[1]+sums[2])/2/sums[2]))
			if (_igras_gap(N,b)>tol*max(1 \ abs(b))) {
				_igras_stop(459,"the totals of a separate block of the " +
					"table disagree")
			}
			notes = notes,"both grand totals were rescaled to their mean"
		}
		t.estimate = b
		return(t)
	}
	// A difference that is only rounding says nothing about the errors.
	gap = sums[1]-sums[2]
	if (abs(gap)<=1e-14*sum(abs(b))) gap = 0
	t.factor = gap^2/sum(t.S)
	if (t.factor>3.84) {
		t.S = t.factor*t.S
		notes = notes,sprintf("the grand totals differ by %s standard " +
			"errors of their difference: all stated standard errors of " +
			"the totals were multiplied by %s",_igras_show(sqrt(t.factor)),
			_igras_show(sqrt(t.factor)))
	}
	else t.factor = 1
	// The remaining gap of a part is spread in proportion to the variances.
	v = colsum(N:*N:*t.S)'
	if (any((v:==0) :& (abs(N'*b):>tol*max(1 \ abs(b))))) {
		_igras_stop(459,"the exact totals of a separate block of the table " +
			"disagree")
	}
	// x/x and not x*(1/x): what exact totals determine has exactly no share.
	close = I(n) - (t.S:*N:/(v+(v:==0))')*N'
	if (!l.on) {
		t.gain = close
		notes = notes,"no earlier table: the growth of the totals is taken " +
			"as unknown"
	}
	else {
		ratio = (sums[1]+sums[2])/2*_igras_whole(z)
		if (ratio<=0) {
			_igras_stop(459,"the grand totals of the older table and of the " +
				"new totals must have the same sign")
		}
		ratio = (sums[1]+sums[2])/2/_igras_whole(z)
		m = _igras_of(z,nr)*ratio
		H = _igras_gram(abs(z)*ratio,nr)
		t.grow = H:*sqrt((J(1,nr,l.tau2[1]),J(1,n-nr,l.tau2[2])))
		// The gap says nothing about the growth and is closed first: with
		// it Q is almost singular if the errors of the totals are small.
		// The errors that are left have the covariance S. Its diagonal is
		// the sum of the other entries: a difference of variances would
		// lose digits.
		S = close:*t.S'
		_diag(S,0)
		_diag(S,rowsum(abs(S)))
		phi = l.phi<. ? l.phi : 1e-8*l.size
		C = t.grow*t.grow' + phi*H
		Q = _igras_pinv(C+S,1e-13)
		q = Q*m
		t.g = sum(q:*(close*b))/sum(q:*m)
		// Estimate: g m + C M b or, the same in exact arithmetic,
		// b - S M b. A line takes the form with the smaller variance: with
		// a stated error that is larger by many orders (an unknown total)
		// the other one has no digits.
		share = q'/sum(q:*m)
		M = Q - q*share
		t.gain = m*share + C*M
		t.rest = I(n) - t.gain
		own = selectindex(diagonal(S):<=diagonal(C))
		if (length(own)) {
			t.rest[own,.] = (S*M)[own,.]
			t.gain[own,.] = (I(n)-t.rest)[own,.]
		}
		t.gain = t.gain*close
	}
	t.estimate = close*(t.gain*b)
	// Zero but for rounding is judged by the terms of this total: others may
	// be larger by many orders.
	none = (s:>0) :& (abs(t.estimate):<=
		1e-14*(abs(close)*(abs(t.gain)*abs(b))))
	lost = selectindex(none :& (abs(b):>
		_igras_larger(s,1e-10*_igras_of(abs(z),nr))))
	if (length(lost)) {
		_igras_stop(459,"the total of " + _igras_line(lost[1],nr) + " is " +
			"lost in the rounding of much larger totals: state a smaller " +
			"standard error for it")
	}
	t.estimate = t.estimate:*!none
	return(t)
}

// ---- Covariance of the error of the balanced table -----------------------

// The errors have up to three independent sources: the update of the table,
// the new totals (errors S, growth of the totals grow) and the completion
// of the older table. Rounding noise is removed source by source: an error
// that is known and small, such as that of a rounded total, must not vanish
// beside a large one. This is the source of the totals.
struct _igras_source scalar _igras_covariance(real colvector w,
	struct _igras_total scalar t, real scalar nr)
{
	struct _igras_source scalar p
	real matrix gain, grow, of
	p.kind = 2
	p.nr = nr
	p.w = w
	p.P = _igras_pinv(_igras_gram(w,nr),1e-10)
	// Entries between different parts of the table are zero by construction.
	p.N = _igras_parts(colshape(w:>0,rows(p.P)-nr))
	if (cols(p.N)>1) p.P = p.P:*(p.N*p.N':!=0)
	gain = t.gain
	p.J = p.P*gain
	p.rest = t.rest
	grow = _igras_trim(p.rest*t.grow,abs(p.rest)*abs(t.grow),1e-10)
	p.H = gain:*sqrt(t.S'),grow
	of = gain*(t.S:*gain') + grow*grow'
	p.R = p.P*of*p.P
	p.size = w:*w:*_igras_size(p.P,diag(diagonal(of)),nr)
	p.cell = _igras_clean(w:*w:*_igras_quad(p.R,nr),p.size)
	p.line = diagonal(of)
	return(p)
}

// Source of the update with cell variances om. p: source of the totals.
struct _igras_source scalar _igras_updated(struct _igras_source scalar p,
	real colvector om)
{
	struct _igras_source scalar q
	real matrix G
	q = p
	q.kind = 1
	q.o = om
	q.size = om
	G = _igras_gram(om,p.nr)
	q.cell = _igras_clean(om - 2*p.w:*om:*_igras_quad(p.J,p.nr) +
		p.w:*p.w:*_igras_quad(p.J*G*p.J',p.nr),om)
	q.line = _igras_clean(rowsum((p.rest*G):*p.rest),
		rowsum((abs(p.rest)*G):*abs(p.rest)))
	return(q)
}

// Source of the completion of the older table. o: variances of the missing
// cells there, u: their weights, D: new over older size.
struct _igras_source scalar _igras_imputation(real colvector w,
	real matrix P, real colvector D, real colvector u, real colvector o,
	real scalar nr)
{
	struct _igras_source scalar p
	real matrix A, Go, Gd, N
	p.kind = 3
	p.nr = nr
	p.w = w
	p.P = P
	p.D = D
	p.u = u
	p.o = o
	p.Q = _igras_pinv(_igras_gram(u,nr),1e-10)
	A = _igras_gram(D:*u,nr)*p.Q
	Go = _igras_gram(o,nr)
	Gd = _igras_gram(D:*o,nr)
	N = _igras_gram(D:*D:*o,nr)
	p.size = D:*D:*o + w:*w:*_igras_size(P,N,nr)
	N = N - A*Gd - Gd*A' + A*Go*A'
	p.cell = _igras_clean(w:*w:*_igras_quad(P*N*P,nr) +
		D:*D:*(o - 2*u:*o:*_igras_quad(p.Q,nr) +
			u:*u:*_igras_quad(p.Q*Go*p.Q,nr)) -
		2*D:*w:*(o:*(D:*_igras_quad(P,nr)-_igras_quad(P*A,nr)) -
			u:*_igras_quad(p.Q*(Gd-Go*A')*P,nr)),p.size)
	p.line = J(rows(P),1,0)
	return(p)
}

// Covariance matrix of a source times x.
real matrix _igras_times(struct _igras_source scalar p, real matrix x)
{
	real matrix a
	if (p.kind==1) {
		a = p.o:*(x - _igras_back(p.J'*_igras_of(p.w:*x,p.nr),p.nr))
		return(a - p.w:*_igras_back(p.J*_igras_of(a,p.nr),p.nr))
	}
	if (p.kind==2) {
		return(p.w:*_igras_back(p.R*_igras_of(p.w:*x,p.nr),p.nr))
	}
	a = p.D:*(x - _igras_back(p.P*_igras_of(p.w:*x,p.nr),p.nr))
	a = p.o:*(a - _igras_back(p.Q*_igras_of(p.u:*a,p.nr),p.nr))
	a = p.D:*(a - p.u:*_igras_back(p.Q*_igras_of(a,p.nr),p.nr))
	return(a - p.w:*_igras_back(p.P*_igras_of(a,p.nr),p.nr))
}

// Sums of the cells x: 1 = the cells themselves, 2 = totals, 3 = subtotals.
real matrix _igras_part(real scalar part, real matrix x, real matrix L,
	real scalar nr)
{
	if (part==1) return(x)
	return(part==2 ? _igras_of(x,nr) : L*x)
}

// Variances of these sums before their errors cancel.
real colvector _igras_before(struct _igras_source scalar p,
	real scalar part, real matrix L)
{
	real colvector v
	if (p.kind==1) return(_igras_part(part,p.size,L,p.nr))
	v = _igras_part(part,sqrt(p.size),L,p.nr)
	return(v:*v)
}

// Covariances of cells and subtotals, and of the subtotals, by source.
void _igras_sources(struct _igras_source rowvector parts, real matrix L)
{
	real scalar i
	for (i=1; i<=length(parts); i++) {
		parts[i].V = J(cols(L),0,0)
		parts[i].G = J(0,0,0)
		parts[i].group = J(0,1,0)
		if (!rows(L)) continue
		parts[i].V = _igras_times(parts[i],L')
		parts[i].G = L*parts[i].V
		parts[i].group = _igras_clean(diagonal(parts[i].G),
			_igras_before(parts[i],3,L))
	}
}

// ---- Step 4: subtotals and limits of the cells ---------------------------

// Step 4 changes the table by conditions: its subtotals, whose own errors
// have the standard deviations s, and cells that are held at a limit (s = 0).
// Conditions can depend on each other but for errors that are smaller by many
// orders, such as those of precise subtotals and totals. These errors decide
// then, and must not be lost in the rounding of the larger ones. Which
// conditions depend on each other is therefore found with the sums of cells
// themselves: they consist of whole numbers, so that zero is easy to see.
// Every sum is written as x + B'm: m is the part that the totals determine.

// Tree of the largest cells of every connected part of the table, from the
// lines roots. Every row (line, start, cell) joins one more line to the line
// start by a cell.
real matrix _igras_tree(real matrix w, real colvector roots)
{
	real matrix tree
	real colvector most, near, inside, v
	real scalar nr, nc, k, line, i, j
	nr = rows(w)
	nc = cols(w)
	tree = J(0,3,.)
	most = near = inside = J(nr+nc,1,0)
	for (k=1; k<=rows(roots); k++) {
		line = roots[k]
		while (1) {
			inside[line] = 1
			v = line<=nr ? J(nr,1,0) \ w[line,.]' : w[.,line-nr] \ J(nc,1,0)
			near = near:*(v:<=most) + line*(v:>most)
			most = _igras_larger(most,v):*!inside
			line = _igras_first(most)
			if (!most[line]) break
			i = min((line,near[line]))
			j = max((line,near[line])) - nr
			tree = tree \ (line,near[line],(i-1)*nc+j)
		}
	}
	return(tree)
}

// Errors of the balanced table as independent ones. p: source of the totals,
// om: variances of the update, miss: what the table misses of its totals.
struct _igras_noise scalar _igras_independent(struct _igras_source scalar p,
	real colvector om, real colvector miss)
{
	struct _igras_noise scalar e
	real matrix w
	real colvector line, alone
	real scalar k
	e.nr = p.nr
	e.w = p.w
	e.P = p.P
	e.H = p.H
	e.rest = p.rest
	e.root = sqrt(om)
	e.miss = miss
	e.number = rows(e.w) + cols(e.H)
	// The totals of a part depend on each other: its least precise line
	// follows from the others, so that small errors stay apart.
	w = colshape(e.w,rows(e.P)-e.nr)
	e.N = p.N
	line = rowsum(e.H:*e.H) + rowsum((e.rest*_igras_gram(om,e.nr)):*e.rest)
	e.last = e.side = J(cols(e.N),1,.)
	for (k=1; k<=cols(e.N); k++) {
		e.last[k] = _igras_first(line:*(e.N[.,k]:!=0) - (e.N[.,k]:==0))
		e.side[k] = e.N[e.last[k],k]
	}
	e.tree = _igras_tree(w,e.last)
	e.size = e.root \ sqrt(line)
	// Exact totals can determine a cell.
	e.free = e.w:>0
	alone = _igras_which(e.free :& (1:-e.w:*_igras_quad(e.P,e.nr):<=1e-8))
	for (k=1; k<=rows(alone); k++) {
		e.free[alone[k]] = any(_igras_has(e,
			_igras_into(e,(1::rows(e.w)):==alone[k])))
	}
	return(e)
}

// The sums x of cells, one per column, as (x \ m).
real matrix _igras_into(struct _igras_noise scalar e, real matrix x)
{
	real matrix m
	real scalar k
	if (!cols(x)) return(J(rows(e.size),0,0))
	m = J(rows(e.P),cols(x),0)
	for (k=1; k<=rows(e.tree); k++) {
		m[e.tree[k,1],.] = x[e.tree[k,3],.] - m[e.tree[k,2],.]
	}
	return((x-_igras_back(m,e.nr)):*(e.w:>0) \ m)
}

// Rounding of the values of these sums, whose terms have this size. What the
// table misses of its totals belongs to it, because sums that the totals tie
// together differ by that much without reason.
real colvector _igras_rounding(struct _igras_noise scalar e, real matrix a,
	real colvector size)
{
	if (!cols(a)) return(J(0,1,0))
	return(1e-13*size +
		abs(a[|rows(e.w)+1,1 \ rows(e.size),cols(a)|])'*e.miss)
}

// What these sums have of the errors (u \ t).
real matrix _igras_has(struct _igras_noise scalar e, real matrix a)
{
	real matrix x, m
	if (!cols(a)) return(J(e.number,0,0))
	x = a[|1,1 \ rows(e.w),cols(a)|]
	m = e.P*_igras_of(e.w:*x,e.nr)
	m = m + e.P*_igras_of(e.w:*(x-_igras_back(m,e.nr)),e.nr)
	x = x - _igras_back(m,e.nr)
	m = a[|rows(e.w)+1,1 \ rows(e.size),cols(a)|] + m -
		e.N*(e.side:*m[e.last,.])
	return(e.root:*(x+_igras_back(e.rest'*m,e.nr)) \ e.H'*m)
}

// Change of the cells by these errors. Further rows of d are the own errors
// of the conditions.
real matrix _igras_out(struct _igras_noise scalar e, real matrix d)
{
	real matrix z, sums, more
	real scalar i
	if (!cols(d)) return(J(rows(e.w),0,0))
	z = e.root:*d[|1,1 \ rows(e.w),cols(d)|]
	sums = _igras_of(z,e.nr)
	more = e.rest*sums + e.H*d[|rows(e.w)+1,1 \ e.number,cols(d)|]
	more[e.last,.] = more[e.last,.] - e.side:*(e.N'*more)
	for (i=1; i<=2; i++) {
		z = z + e.w:*_igras_back(e.P*(more-sums),e.nr)
		sums = _igras_of(z,e.nr)
	}
	return(z:*e.free)
}

// What combinations of the conditions have of all errors: those of the table,
// then their own ones (s). x: (x \ m \ coefficients of the conditions).
real matrix _igras_all(struct _igras_noise scalar e, real colvector s,
	real matrix x)
{
	real matrix a
	real scalar n
	if (!cols(x)) return(J(e.number+rows(s),0,0))
	n = rows(e.size)
	a = _igras_has(e,x[|1,1 \ n,cols(x)|])
	return(rows(s) ? a \ s:*x[|n+1,1 \ n+rows(s),cols(x)|] : a)
}

// Independent combinations of the conditions a (one column each); the first
// ones have the own errors s. The combinations are uncorrelated errors of
// variance 1, so that Y*Y' is the inverse of the covariance matrix of the
// conditions. First elimination from the largest error down: it keeps apart
// what differs by many orders. Then the combinations are made orthogonal from
// the smallest up.
struct _igras_settled scalar _igras_settle(struct _igras_noise scalar e,
	real matrix a, real colvector s)
{
	struct _igras_settled scalar W
	real matrix whole, A, E, O, D, Z
	real colvector v, q, y, g, d, take
	real rowvector top, f
	real scalar n, k, i, j, unit
	n = rows(a)
	k = cols(a)
	W.s = s
	W.size = e.size \ s \ J(k-rows(s),1,0)
	W.row = J(0,1,.)
	W.S = J(n+k,0,0)
	whole = A = a \ I(k)
	while (cols(A)) {
		top = colmax(abs(A):*W.size)
		j = _igras_first(top')
		if (!top[j]) break
		v = A[.,j]
		i = _igras_first(abs(v):*W.size)
		W.S = W.S,v
		W.row = W.row \ i
		A = A[.,_igras_which((1::cols(A)):!=j)]
		if (!cols(A)) break
		f = A[i,.]/v[i]
		A = _igras_trim(A-v*f,abs(A)+abs(v)*abs(f),1e-10)
		A[i,.] = J(1,cols(A),0)
	}
	E = _igras_all(e,s,W.S)
	W.Q = J(rows(E),0,0)
	W.Y = J(k,0,0)
	for (j=rows(W.row); j>=1; j--) {
		q = E[.,j]
		y = W.S[|n+1,j \ n+k,j|]
		for (i=1; i<=2; i++) {
			g = W.Q'*q
			q = q - W.Q*g
			y = y - W.Y*g
		}
		unit = sqrt(sum(q:*q))
		W.Q = W.Q,q/unit
		W.Y = W.Y,y/unit
	}
	if (cols(A)) {
		// Exact conditions that depend on each other: contradictions are only
		// rounding and are averaged.
		d = sqrt(colsum(_igras_all(e,s,whole):^2))'
		D = A[|n+1,1 \ n+k,cols(A)|]
		// The projection removes every multiple of a column of D. Take out
		// large multiples first, so that a small exact sum keeps its digits.
		for (j=1; j<=cols(D); j++) {
			i = _igras_first(abs(D[.,j]):*d)
			v = D[.,j]/D[i,j]
			Z = W.Y - v*W.Y[i,.]
			take = _igras_which((colmax(abs(Z):*d):<.5*colmax(abs(W.Y):*d))')
			if (rows(take)) W.Y[.,take] = Z[.,take]
			if (j<cols(D)) {
				D[.,j+1..cols(D)] = D[.,j+1..cols(D)] - v*D[i,j+1..cols(D)]
			}
		}
		// As for Q above, start at the last column and orthogonalize twice.
		O = J(k,0,0)
		for (j=cols(D); j>=1; j--) {
			q = D[.,j]:*d
			for (i=1; i<=2; i++) q = q - O*(O'*q)
			O = O,q/sqrt(sum(q:*q))
		}
		W.Y = W.Y - (O*(O'*(W.Y:*d))):/d
	}
	return(W)
}

// Forces of 1 that pull at the sums a of cells. First what the conditions
// leave of the sums, then the conditions give way by their own errors. With
// forces f, the sums are added up in between, the largest force first: forces
// that hold each other must leave nothing, because the forces of precise
// subtotals are so large that their rounding alone would move the table.
struct _igras_pull scalar _igras_pulled(struct _igras_noise scalar e,
	struct _igras_settled scalar W, real matrix a, | real colvector f)
{
	struct _igras_pull scalar r, all
	real matrix R, g, on, part
	real colvector v, turn
	real scalar j, n
	r.a = a \ J(rows(W.Y),cols(a),0)
	n = rows(W.row)
	if (n) {
		R = W.S[W.row,.]
		g = r.a[W.row,.]
		for (j=1; j<=n; j++) {
			g[j,.] = g[j,.]/R[j,j]
			if (j==n) break
			on = (j+1,1 \ n,cols(a))
			part = R[|j+1,j \ n,j|]*g[j,.]
			g[|on|] = _igras_trim(g[|on|]-part,abs(g[|on|])+abs(part),1e-10)
		}
		r.a = _igras_trim(r.a-W.S*g,abs(r.a)+abs(W.S)*abs(g),1e-10)
		r.a[W.row,.] = J(n,cols(a),0)
	}
	_igras_give(e,W,r)
	if (args()<4) return(r)
	all.a = J(rows(r.a),1,0)
	turn = order((-abs(f),(1::rows(f))),(1,2))
	for (j=1; j<=rows(f); j++) {
		v = r.a[.,turn[j]]*f[turn[j]]
		all.a = _igras_trim(all.a+v,abs(all.a)+abs(v),1e-12)
	}
	_igras_give(e,W,all)
	all.share = r.share:*f'
	return(all)
}

// How the conditions give way to the sums r.a that they leave.
void _igras_give(struct _igras_noise scalar e, struct _igras_settled scalar W,
	struct _igras_pull scalar r)
{
	real matrix g, loss
	r.e = _igras_all(e,W.s,r.a)
	g = W.Q'*r.e
	r.e = r.e - W.Q*g
	r.share = J(0,cols(r.a),0)
	if (rows(W.Y)) {
		loss = r.a[|rows(r.a)-rows(W.Y)+1,1 \ rows(r.a),cols(r.a)|]
		r.share = _igras_trim(W.Y*g-loss,abs(W.Y)*abs(g)+abs(loss),1e-12)
	}
}

// Sums of the rows of v, the largest numbers first: numbers that cancel leave
// nothing, so that the small ones after them count.
real colvector _igras_added(real matrix v)
{
	real matrix x
	real colvector all, turn
	real scalar i, j
	x = v
	turn = 1::cols(v)
	for (i=1; i<=rows(v); i++) {
		x[i,.] = v[i,order((-abs(v[i,.])',turn),(1,2))']
	}
	all = J(rows(v),1,0)
	for (j=1; j<=cols(v); j++) {
		all = _igras_trim(all+x[.,j],abs(all)+abs(x[.,j]),1e-12)
	}
	return(all)
}

// W with one more condition, for which r is the result of _igras_pulled().
void _igras_add(struct _igras_settled scalar W, struct _igras_pull scalar r)
{
	real scalar unit
	unit = sqrt(sum(r.e:*r.e))
	W.row = W.row \ _igras_first(abs(r.a):*W.size)
	W.size = W.size \ 0
	W.S = (W.S,r.a) \ (J(1,cols(W.S),0),1)
	W.Q = W.Q,r.e/unit
	W.Y = (W.Y,-r.share/unit) \ (J(1,cols(W.Y),0),1/unit)
}

// Limits of the cells held: the lower one if they are pulled up (side 1).
real colvector _igras_limits(struct _igras_problem scalar q,
	real colvector held, real colvector side)
{
	return((side:>0):*q.lo[held,1] + (side:<0):*q.hi[held,1])
}

// Exact subtotals that the table x misses.
real colvector _igras_missed(struct _igras_problem scalar q, real colvector x)
{
	real colvector gap
	gap = abs(q.b-q.L*x)
	return(_igras_which((q.s:==0) :& (gap:<.) :& (gap:>1e-6*q.most)))
}

// Stops with this message. But an absurd subtotal that is not far leaves no
// digits for all the others.
void _igras_fail(struct _igras_problem scalar q, real colvector far,
	string scalar message)
{
	real colvector p
	p = _igras_which(q.absurd :& (far:==0))
	if (rows(p)) {
		_igras_stop(459,sprintf("subtotal %g is too far from the table to be " +
			"used: check its value and its unit",p[1]))
	}
	_igras_stop(459,message)
}

// Table x and forces from all conditions W: the subtotals near and the cells
// held; f: forces of the subtotals pulls. parts: forces that hold the gaps, and
// what every far subtotal adds to them.
void _igras_state(struct _igras_problem scalar q, real colvector near,
	real colvector pulls, real colvector f, real colvector held,
	real colvector side, real matrix cells, struct _igras_settled scalar W,
	real colvector x, real colvector force, real matrix parts)
{
	struct _igras_pull scalar r
	real colvector goal, rough, h, e, scale, both
	goal = _igras_limits(q,held,side)
	rough = q.rough[near,1] \
		_igras_rounding(q.noise,cells,abs(goal)+abs(q.y[held,1]))
	scale = abs(W.Y)'*rough
	h = _igras_trim(W.Y'*(q.gap[near,1] \ (goal-q.y[held,1])),scale,1)
	// When both products overflow, trim as for Inf <= Inf in R.
	both = _igras_which((h:>=.) :& (scale:>=.))
	if (rows(both)) h[both,1] = J(rows(both),1,0)
	e = W.Q*h
	parts = W.Y*h
	if (rows(pulls)) {
		r = _igras_pulled(q.noise,W,q.A[.,pulls],f)
		e = e + r.e
		parts = parts,-r.share
	}
	x = q.y + _igras_out(q.noise,e)
	force = _igras_added(parts)
}

// Lets the cell j of those at a limit go (nu: their forces).
void _igras_leave(real scalar j, real colvector held, real colvector side,
	real colvector nu, real matrix cells)
{
	real colvector keep
	keep = _igras_which((1::rows(held)):!=j)
	held = held[keep,1]
	side = side[keep,1]
	nu = nu[keep,1]
	cells = cells[.,keep]
}

// Calculates W, the table x and the forces anew. A cell that is pulled away
// from its limit is let go. v: standard errors of the subtotals.
void _igras_again(struct _igras_problem scalar q, real colvector v,
	real colvector near, real colvector pulls, real colvector f,
	real colvector tol, real colvector held, real colvector side,
	real colvector nu, real matrix cells, struct _igras_settled scalar W,
	real colvector x, real colvector force, real matrix parts)
{
	real colvector on, size, off
	real scalar j
	while (1) {
		W = _igras_settle(q.noise,(q.A[.,near],cells),v[near,1])
		_igras_state(q,near,pulls,f,held,side,cells,W,x,force,parts)
		if (!rows(held)) return
		on = rows(near):+(1::rows(held))
		nu = side:*force[on]
		size = rowsum(W.Y[on,.]:^2)
		off = _igras_ratio(-nu,size) - tol[held]
		j = _igras_first(off)
		if (off[j]<=0) break
		_igras_leave(j,held,side,nu,cells)
	}
	nu = _igras_larger(nu,0)
}

// a/b for b >= 0. Division by zero gives a number beyond all others, with the
// sign of a.
real colvector _igras_ratio(real colvector a, real colvector b)
{
	return((b:>0):*a:/(b+(b:==0)) + 1e300*(b:==0):*sign(a))
}

// Table for subtotals with the standard errors v. Those that are far pull it
// up (far 1) or down (-1) with the constant force limit/s instead. The limits
// follow by the dual active-set method of Goldfarb and Idnani (1983): the
// cell that misses its limit most is pulled there; a cell at a limit that
// loses its force on the way is let go. r: what the subtotals miss, free: what
// they would miss with the constant force, near: subtotals that are not far,
// first: they alone as conditions (known: it is set already).
real colvector _igras_solution(struct _igras_problem scalar q,
	real colvector v, real colvector far, real colvector r,
	real colvector free, real colvector near,
	struct _igras_settled scalar first, real scalar known)
{
	struct _igras_settled scalar W
	struct _igras_pull scalar z
	string scalar none
	real matrix cells, cell, parts
	real colvector pulls, f, held, side, nu, x, force, tol, over, way, loss
	real colvector keep
	real scalar n, judge, sure, stuck, wide, steps, p, up, own, full, step, i, j
	real scalar at
	none = "no table meets the exact totals, exact subtotals and bounds"
	near = _igras_which(q.use :& (far:==0))
	pulls = _igras_which(q.use :& (far:!=0))
	n = rows(near)
	f = q.limit[pulls,1]:*far[pulls,1]:/q.s[pulls,1]
	held = side = nu = J(0,1,.)
	cells = J(rows(q.A),0,0)
	if (!known) first = _igras_settle(q.noise,q.A[.,near],v[near,1])
	W = first
	_igras_state(q,near,pulls,f,held,side,cells,W,x=.,force=.,parts=.)
	// Whether exact information contradicts itself does not depend on the
	// pulls, which can move the table very far before they are settled.
	judge = !rows(pulls)
	if (judge) {
		keep = _igras_missed(q,x)
		if (rows(keep)) {
			_igras_fail(q,far,sprintf("exact subtotal %g contradicts the " +
				"totals or the other exact subtotals",keep[1]))
		}
	}
	// On the way table, forces and W are changed step by step (sure 0).
	// Nothing is concluded from them before they are calculated anew.
	sure = 1
	tol = q.tol
	steps = 20*rows(x) + 100
	while (1) {
		if (hasmissing(x)) _igras_fail(q,far,none)
		over = _igras_larger(q.lo-x,x-q.hi) - tol
		if (rows(held)) over[held] = J(rows(held),1,-1e300)
		wide = max(abs(x))>1e4*max(abs(q.y))
		p = _igras_first(over)
		stuck = 0
		if (over[p]>0) {
			if (!--steps) _igras_fail(q,far,none)
			up = q.lo[p]>x[p] ? 1 : -1
			own = 0
			cell = _igras_into(q.noise,(1::rows(x)):==p)
			z = _igras_pulled(q.noise,W,cell)
			// Use the limits directly when the held cells determine this one.
			// Two large pulls can otherwise exchange the same limits.
			if (sure & wide & !n & rows(held) & all(z.e:==0)) {
				at = q.y[p] + z.share'*(_igras_limits(q,held,side)-q.y[held,1])
				if (at<. & max((q.lo[p]-at,at-q.hi[p]))<=tol[p]) {
					x[p] = at
					continue
				}
			}
			while (1) {
				way = up*_igras_out(q.noise,z.e)
				full = up*way[p]>0 ?
					max((q.lo[p]-x[p],x[p]-q.hi[p]))/(up*way[p]) : .
				loss = J(0,1,.)
				if (rows(held)) {
					loss = up*side:*z.share[|n+1,1 \ n+rows(held),1|]
				}
				step = full
				j = 0
				for (i=1; i<=rows(held); i++) {
					if (loss[i]<=0) continue
					if (nu[i]/loss[i]<step) {
						step = nu[i]/loss[i]
						j = i
					}
				}
				stuck = step>=.
				if (stuck) break
				if (full<.) x = x + step*way
				nu = nu - step*loss
				own = own + step
				if (!j) break
				_igras_leave(j,held,side,nu,cells)
				W = _igras_settle(q.noise,(q.A[.,near],cells),v[near,1])
				sure = 0
				z = _igras_pulled(q.noise,W,cell)
			}
			if (!stuck) {
				_igras_add(W,z)
				held = held \ p
				side = side \ up
				nu = nu \ own
				cells = cells,cell
				sure = 0
				// Cells that come back from very far away have lost their
				// digits.
				if (!wide) continue
			}
		}
		if (!sure) {
			_igras_again(q,v,near,pulls,f,tol,held,side,nu,cells,W,x,force,
				parts)
			sure = 1
		}
		else if (stuck) {
			// Exact information determines this cell: it can only miss its
			// limit by rounding.
			if (judge & over[p]>q.slack[p]) _igras_fail(q,far,none)
			tol[p] = 1e300
		}
		else break
	}
	x = _igras_smaller(_igras_larger(x,q.lo),q.hi)
	if (rows(held)) x[held] = _igras_limits(q,held,side)
	if (judge) {
		if (rows(_igras_missed(q,x))) _igras_fail(q,far,none)
	}
	// A precise subtotal is missed by less than the rounding of its value.
	r = q.b - q.L*x
	free = abs(r)
	if (n) {
		keep = 1::n
		r[near] = v[near,1]:^2:*force[keep]
		// What the near ones would miss if they pulled with the constant
		// force: what is left of their force beside it decides, also if they
		// hold a far one with the same large force.
		loss = (q.s[near,1]:>0):*
			editmissing(q.limit[near,1]:/q.s[near,1],0)
		loss = _igras_added((-loss,sign(force[keep]):*parts[keep,.]))
		free[near] = q.limit[near,1]:*q.s[near,1] +
			_igras_ratio(loss,rowsum(W.Y[keep,.]:^2))
	}
	return(x)
}

// Move the balanced table y to the subtotals b (standard errors s) and into its
// limits. problem: the other data of step 4. A limit that is missed by at most
// tol counts as met; a cell that exact information determines may miss it by
// slack. A gap of a subtotal that is only the rounding of its values is none,
// however precise the subtotals are.
struct _igras_step scalar _igras_subtotals(
	struct _igras_problem scalar problem, real colvector y, real colvector b,
	real colvector s, string scalar reports)
{
	struct _igras_step scalar f
	struct _igras_problem scalar q
	struct _igras_settled scalar first
	real matrix seen
	real colvector r, free, v, near, far, edge, enter, wrong, back, own, part
	real colvector alone, fit, g
	real scalar fewest, tries
	q = problem
	q.y = y
	q.b = b
	q.s = v = s
	q.A = _igras_into(q.noise,q.L')
	q.gap = b - q.L*y
	q.rough = _igras_rounding(q.noise,q.A,q.size)
	q.most = _igras_larger(abs(b),q.L*abs(y))
	// Subtotals and cells without errors are determined by exact information:
	// they cannot move the table and cannot move.
	g = rows(b) ? colsum(_igras_has(q.noise,q.A):^2)' : J(0,1,0)
	q.use = g:>0
	q.absurd = (s:>0) :& q.use :& (abs(q.gap):*
		editmissing(g:/(g+s:*s),0):>1e6*max(abs(y)))
	q.limit = J(rows(b),1,1.345)
	// Y*Y' is the inverse of the covariance matrix of the gaps. Do the
	// subtotals fit the table? The squares of their m independent combinations
	// have the sum Q, with the mean m. fit: gap of a subtotal, given all
	// others, in standard errors.
	near = _igras_which(q.use)
	first = _igras_settle(q.noise,q.A[.,near],s[near,1])
	own = sqrt(rowsum(first.Y:*first.Y))
	part = _igras_trim(first.Y'*q.gap[near,1],abs(first.Y)'*q.rough[near,1],1)
	alone = (s:>0) :& !q.use
	fit = alone:*editmissing(_igras_trim(q.gap,q.rough,1):/s,0)
	f.worst = 0
	if (sum(part:*part,1)+sum(fit:*fit,1)>
	    3.84*(cols(first.Y)+sum(alone))) {
		if (rows(near)) {
			// A very precise Y could make the product too large.
			fit[near] = (first.Y:/_igras_larger(own,1e-300))*part
		}
		fit = abs(fit)
		f.worst = _igras_top(fit,1e-9*max(fit))
	}
	if (reports=="bounded" & rows(near)) {
		// The pull of a subtotal is at most that of a gap of 1.96 standard
		// errors.
		q.limit[near] = _igras_smaller(1.345,1.96*s[near,1]:*own)
		q.limit = q.limit:*(s:>0) + 1.345*(s:==0)
	}
	// A subtotal that would move the table absurdly far starts as a far one.
	far = (reports!="gls")*(sign(q.gap):*q.absurd)
	f.x = _igras_solution(q,v,far,r,free,near,first,!any(far))
	f.rounds = 1
	if (reports!="gls" & any(s)) {
		// A subtotal further than limit standard errors from the table is
		// far. The right ones are found by exchange: all wrong ones at once
		// as long as their number falls (with three more tries), otherwise
		// only the last one, which always ends. At the edge a subtotal counts
		// as far first. A miss that is only rounding does not count.
		edge = q.limit:*s
		enter = edge*(1-1e-9)
		fewest = .
		tries = 0
		seen = J(0,rows(b),.)
		while (1) {
			wrong = _igras_which(((far:==0) :& (s:>0) :&
				(free:>_igras_larger(enter,q.rough))) :| ((far:!=0) :&
				(far:*r:<_igras_larger(edge,q.rough)*(1-1e-9))))
			if (!rows(wrong)) break
			if (f.rounds==1000) {
				_igras_stop(430,"the weights of the subtotals did not settle")
			}
			if (rows(wrong)<fewest) {
				fewest = rows(wrong)
				tries = 3
			}
			else if (tries>0) tries = tries - 1
			else {
				wrong = wrong[rows(wrong)]
				// A state can only come again if rounding decides at the
				// edge: then the table is the same on both sides of it.
				if (anyof(rowsum(seen:!=far'),0)) {
					edge[wrong] = 2*edge[wrong] + q.rough[wrong]
				}
				seen = seen \ far'
			}
			back = select(wrong,far[wrong]:!=0)
			far[wrong] = sign(r[wrong])
			if (rows(back)) {
				far[back] = J(rows(back),1,0)
				enter[back] = edge[back]*(1+1e-9) + q.rough[back]
			}
			f.x = _igras_solution(q,v,far,r,free,near,first,0)
			f.rounds = f.rounds+1
		}
		if (any(far)) {
			// Their variances give the same table and the standard errors.
			v = sqrt(_igras_larger(s:*s,abs(far):*s:*abs(r):/q.limit))
			f.x = _igras_solution(q,v,0*far,r,free,near,first,0)
		}
	}
	f.s1 = v:*v
	f.K = J(rows(y),rows(b),0)
	if (rows(near)) f.K[.,near] = _igras_out(q.noise,first.Q)*first.Y'
	f.exact = (!q.noise.free) \ (q.lines:==0) \ (!q.use :| (s:==0))
	return(f)
}

// A table that fits the subtotals (standard errors s) for the option doubt: the
// cells of x beyond a limit are moved there, the others follow as in step 4. A
// table very far away leaves no digits for the totals. But if x moves away from
// y in one direction, its result moves along a straight line in the end, and
// two points of this line are enough.
real colvector _igras_within(struct _igras_problem scalar q, real colvector y,
	real colvector x, real colvector s)
{
	real colvector one, two, big
	real scalar far, most
	far = max(abs(x-y))
	most = max(abs(y))
	if (far<=2e4*most) return(_igras_moved(q,x,s))
	far = far/(1e4*most)
	one = _igras_moved(q,y+(x-y)/far,s)
	two = _igras_moved(q,y+2*(x-y)/far,s)
	big = 2e4*abs(y)+abs(x-y)/far+abs(one)+abs(two)
	return(_igras_smaller(_igras_larger(one+(far-1)*
		_igras_trim(two-one,big,1e-10),q.lo),q.hi))
}

real colvector _igras_moved(struct _igras_problem scalar q, real colvector x,
	real colvector s)
{
	struct _igras_step scalar f
	f.x = x
	if (any(_igras_larger(q.lo-x,x-q.hi):>q.tol)) {
		f = _igras_subtotals(q,x,q.L*x,s,"gls")
	}
	return(_igras_smaller(_igras_larger(f.x,q.lo),q.hi))
}

// Limits of the free cells: signs are kept (at least 1e-4 of the size of a
// cell, or 1% of a tighter bound) and the bounds of the user hold.
void _igras_cell_limits(real colvector y, real colvector lo,
                        real colvector hi)
{
	real colvector low
	if (any(((y:>0) :& (hi:<=0)) :| ((y:<0) :& (lo:>=0)) :|
	        ((y:==0) :& ((lo:>0) :| (hi:<0))))) {
		_igras_stop(459,"bounds contradict the sign of a cell")
	}
	low = (y:>0):*_igras_larger(lo,_igras_smaller(1e-4*y,1e-2*hi)) +
	      (y:<0):*lo
	hi = (y:<0):*_igras_smaller(hi,_igras_larger(1e-4*y,1e-2*lo)) +
	     (y:>0):*hi
	lo = low
}

// ---- Standard errors -----------------------------------------------------

// Standard errors after step 4: cells, totals and subtotals, one below the
// other. parts: sources with their covariances, see _igras_sources(), K: gain
// of the subtotals, s1: their variances in the last round. exact: what exact
// information determines, it has no error.
real colvector _igras_standard(struct _igras_source rowvector parts,
	real matrix L, real matrix K, real colvector s1, real colvector exact)
{
	real matrix k
	real colvector v, d, se
	real scalar nr, part, i
	if (!rows(L)) {
		v = J(rows(exact),1,0)
		for (i=1; i<=length(parts); i++) {
			v = v + (parts[i].cell \ parts[i].line)
		}
		return(sqrt(v):*!exact)
	}
	nr = parts[1].nr
	se = J(0,1,.)
	for (part=1; part<=3; part++) {
		k = _igras_part(part,K,L,nr)
		v = (k:*k)*s1
		for (i=1; i<=length(parts); i++) {
			d = part==1 ? parts[i].cell :
				(part==2 ? parts[i].line : parts[i].group)
			d = d + rowsum(k:*(k*parts[i].G -
				2*_igras_part(part,parts[i].V,L,nr)))
			v = v + _igras_clean(d,_igras_before(parts[i],part,L))
		}
		se = se \ sqrt(v)
	}
	return(se:*!exact)
}

// Interval of a given level around the estimates.
real matrix _igras_interval(real colvector x, real colvector se,
                            real scalar level)
{
	real scalar z
	// Not (1+level)/2, which can be 1 but for rounding
	z = -invnormal((1-level)/2)
	return((x-z*se,x+z*se))
}

// ---- Option doubt: which figure is wrong? --------------------------------

// A sum of cells with uncertain subtotals has several figures: its reports and
// the value of the table after step 3 (given the exact subtotals). Each of
// them can be wrong, with a small prior probability. A wrong figure has one
// more error. Its variance is 99 times that of the difference between report
// and table, g + s^2, so that a difference of ten standard errors is a usual
// one. If the difference is even larger, the error has its size.
//
// A report that says little cannot show that the table is wrong. If the
// standard error of the reports is more than ten times that of the table,
// sqrt(g), the prior odds of a wrong value of the table fall with the fourth
// power of this ratio. For several reports of a sum we use the harmonic mean
// of their variances, so even a very imprecise report can affect the ratio.
//
// Each figure has a flag, 1 if it is wrong. Reports of the same sum share the
// flag of the table. A report and the value of the table are not wrong at the
// same time, so a sum with one report has three states. A pattern is a state
// for every sum. It leads to a table as in step 4, and the result is the mean
// of these tables, weighted by the probabilities of the patterns.
//
// Y*Y' is the inverse of the covariance matrix of the gaps of the subtotals if
// all figures are right, and K the gain. C shows what the errors of the flags
// (variance 1) add to the gaps. With h = Y'gap and the columns X of Y'C for
// the flags that are set, these errors have the covariance matrix
// O = (I + X'X)^-1 and the mean a = O*X'h. The log weight of the pattern is
//     sum(log odds) - log|I + X'X|/2 - h'(I + X*X')^-1*h/2,
// and the gaps change by coef*a: coef is minus the additional standard error
// for a report, and this standard error times s^2/g for the value of the
// table.

// Prior probabilities of a wrong report and of a wrong value of the table,
// (0,0) if the option is off.
real rowvector _igras_shares()
{
	real rowvector v
	v = strtoreal(tokens(st_local("doubts")))
	if (!cols(v)) v = .02*(st_local("doubt")!="")
	if (cols(v)==1) v = v,v
	if (cols(v)!=2 | any(v:<0) | any(v:>.5)) {
		_igras_stop(198,"doubt() must hold one or two numbers from 0 to 0.5")
	}
	return(v)
}

// First place of the largest numbers. Equal values that differ only by
// rounding must not lead to different results in different programs.
real scalar _igras_top(real colvector x, real scalar step)
{
	return(_igras_which(x:>=max(x)-step)[1])
}

// First column of every row of x that is not 0.
real colvector _igras_column(real matrix x)
{
	real colvector i
	real scalar k
	i = J(rows(x),1,1)
	for (k=cols(x); k>=1; k--) i = i + (k:-i):*(x[.,k]:!=0)
	return(i)
}

// The states at with other states of some sums.
real colvector _igras_put(real colvector at, real colvector sums,
	real colvector states)
{
	real colvector to
	to = at
	to[sums] = states
	return(to)
}

// Log weights and probabilities of some patterns.
real colvector _igras_logs(pointer(struct _igras_pattern scalar) colvector x)
{
	real colvector l
	real scalar i
	l = J(rows(x),1,.)
	for (i=1; i<=rows(x); i++) l[i] = x[i]->l
	return(l)
}

real colvector _igras_chance(
	pointer(struct _igras_pattern scalar) colvector x)
{
	real colvector w
	w = _igras_logs(x)
	w = exp(w:-max(w))
	return(w/sum(w))
}

// Flags and states. G: covariance matrix of the sums, f: standard errors of
// the reports in this calculation, Y: their rows of Y, d: their distances from
// the table, s: their stated standard errors.
struct _igras_flags scalar _igras_model(real matrix G, real colvector f,
	real matrix Y, real rowvector share, real colvector d, real colvector s)
{
	struct _igras_flags scalar D
	real matrix x
	real colvector g, first, sums, far, less, own, its, i
	real scalar m, number, h, j, k
	m = rows(f)
	g = diagonal(G)
	// The same sum, or sums that exact information ties together
	first = J(m,1,.)
	for (j=1; j<=m; j++) {
		// First maximum, also when the smallest variances round to a tie.
		first[j] = _igras_first(abs(G[.,j]):>(1-1e-9)*(sqrt(g[j])*sqrt(g)))
	}
	sums = uniqrows(first)
	number = rows(sums)
	// Additional standard errors of a wrong report (more) and of a wrong value
	// of the table (jump). h: mean variance of the reports of a sum, far: what
	// a distance of more than ten standard errors adds
	far = _igras_larger(d:*d-100*(g+f:*f),0)
	D.same = D.more = D.jump = less = J(m,1,.)
	for (j=1; j<=number; j++) {
		i = _igras_which(first:==sums[j])
		if (rows(i)>10) {
			_igras_stop(198,"doubt: more than 10 subtotals report the same " +
				"sum of cells, or sums that exact totals and subtotals tie " +
				"together")
		}
		D.same[i] = J(rows(i),1,j)
		h = 1/mean(1:/(f[i,1]:*f[i,1]))
		D.more[i] = sqrt(99*(g[i,1]:+h)+far[i,1])
		D.jump[i] = sqrt(99*(g[i,1]:+h):+max(far[i,1]))
		less[i] = 100*g[i,1]*mean(1:/(s[i,1]:*s[i,1]))
	}
	// Logs of the factors of the prior odds for reports that say little (the
	// log of 0 is missing)
	less = 2*(less:<1):*_igras_larger(editmissing(ln(less),-500),-500)
	D.reports = m*(share[1]>0)
	D.tables = number*(share[2]>0)
	own = D.reports ? 1::m : J(0,1,.)
	its = D.tables ? sums : J(0,1,.)
	D.at = own \ its
	D.coef = -D.more[own,1] \
		f[its,1]:*f[its,1]:*D.jump[its,1]:/g[its,1]
	x = diag(D.more)
	D.C = x[.,own],(G[.,its]:/g[its,1]'):*D.jump[its,1]'
	D.X = _igras_trim(Y'*D.C,abs(Y)'*abs(D.C),1e-12)
	D.odds = J(D.reports,1,ln(share[1]/(1-share[1]))) \
			 (J(D.tables,1,ln(share[2]/(1-share[2]))) + less[its,1])
	D.flags = D.states = J(number,1,NULL)
	D.size = J(number,1,.)
	D.of = D.no = J(0,1,.)
	for (j=1; j<=number; j++) {
		i = D.reports ? _igras_which(D.same:==j) : J(0,1,.)
		// The flag of the first report runs fastest.
		x = J(1,0,0)
		for (k=1; k<=rows(i); k++) {
			x = (x,J(rows(x),1,0)) \ (x,J(rows(x),1,1))
		}
		if (D.tables) {
			x = (x,J(rows(x),1,0)) \ (J(1,cols(x),0),1)
			i = i \ (D.reports+j)
		}
		// Copies: i and x change in the next round.
		D.flags[j] = &(i:+0)
		D.states[j] = &(x:+0)
		D.size[j] = rows(x)
		D.of = D.of \ J(rows(x),1,j)
		D.no = D.no \ (1::rows(x))
	}
	D.start = runningsum(D.size)-D.size
	return(D)
}

// Averages over the patterns of the states (one matrix for every sum): the
// probability p of every flag, its mean error a, the mean gains T of the
// errors for the combinations h, and for every covariance matrix N of h the
// mean A of T*N*T'. The last one of N is that of the own errors of the
// reports; its A also holds the errors of the flags themselves and the
// covariances of their errors a between the patterns. lost: see
// _igras_patterns().
//
// The flags are set one by one, first those that are always set (of sums with
// one state). The vectors of gaps (one row for every combination) are the
// columns of the later flags, h, and the units, which give the gains.
struct _igras_mean scalar _igras_weigh(struct _igras_flags scalar D,
	real colvector h, pointer(real matrix) rowvector N,
	pointer(real matrix) colvector states)
{
	struct _igras_mean scalar q
	struct _igras_level scalar x
	pointer(struct _igras_flag scalar) colvector set
	pointer(real matrix) rowvector R
	pointer(real matrix) colvector V
	real matrix v, gain, own, cross
	real colvector size, bits, fixed, other, on, i
	real scalar n, k, last, j
	n = rows(D.odds)
	k = rows(h)
	last = cols(N)
	q.p = q.a = J(n,1,0)
	q.T = J(n,k,0)
	q.A = J(1,last,NULL)
	for (j=1; j<=last; j++) q.A[j] = &(J(n,n,0))
	q.lost = q.near = 0
	size = bits = fixed = other = J(0,1,.)
	for (j=1; j<=rows(states); j++) {
		i = *D.flags[j]
		if (rows(*states[j])==1) {
			fixed = fixed \ i[_igras_which((*states[j])'),1]
		}
		else {
			size = size \ rows(*states[j])
			bits = bits \ rows(i)
			// Those that can change: sum by sum, the last flag of a sum first
			other = other \ i[rows(i)::1]
		}
	}
	on = fixed \ other
	if (!rows(on)) return(q)
	R = N
	R[last] = &(*N[last]-I(k))
	v = D.X[.,on],h,I(k)
	V = J(k,1,NULL)
	for (j=1; j<=k; j++) V[j] = &(v[j,.])
	set = J(rows(fixed),1,NULL)
	for (j=1; j<=rows(fixed); j++) {
		set[j] = &(_igras_set(V,1,cols(*V[1]),1))
		V = set[j]->V
	}
	if (rows(other)) {
		v = J(k,cols(*V[1]),.)
		for (j=1; j<=k; j++) v[j,.] = *V[j]
		x = _igras_patterns(v,R,D.odds[other],size,bits,q.lost)
	}
	else x.p = x.M = x.A = J(1,0,0)
	for (j=rows(fixed); j>=1; j--) {
		_igras_behind(*set[j],x.M,x.A,R,gain=.,own=.,cross=.)
		x.M = gain,x.M
		x.A = _igras_joined(own,cross,x.A)
	}
	q.p[on] = J(rows(fixed),1,1) \ x.p'
	v = colshape(x.M,k+1)
	q.a[on] = v[.,1]
	q.T[on,.] = v[|1,2 \ rows(on),k+1|]
	v = colshape(x.A,last)
	for (j=1; j<=last; j++) (*q.A[j])[on,on] = colshape(v[.,j],rows(on))
	return(q)
}

// Sets the flag of the first column in the nodes on. V: for every combination
// a matrix nodes x vectors. The flag with the column x has d = 1 + |x|^2. It
// finds the error a = x'v/d in every later vector v (only if errors = 1). Then
// the vectors up to the column keep are multiplied by (I + x*x')^(-1/2): this
// is what the flag leaves of them. The gaps of precise subtotals are so large
// that differences of squares would lose all digits. So v is divided into the
// multiple r of x that meets the largest element of x, and the rest, which is
// exactly 0 there.
struct _igras_flag scalar _igras_set(pointer(real matrix) colvector V,
	real colvector on, real scalar keep, real scalar errors)
{
	struct _igras_flag scalar y
	real matrix x, r, q, u
	real colvector top, size, root, at
	real rowvector later, left
	real scalar m, k
	m = rows(V)
	later = 2..cols(*V[1])
	left = 1..keep-1
	x = J(rows(on),m,.)
	for (k=1; k<=m; k++) x[.,k] = (*V[k])[on,1]
	u = abs(x)
	size = rowmax(u)
	top = _igras_column(u:==size)
	r = q = J(rows(on),cols(later),0)
	y.V = J(m,1,NULL)
	for (k=1; k<=m; k++) {
		y.V[k] = &((*V[k])[on,later])
		at = _igras_which((top:==k) :& (size:>0))
		if (rows(at)) r[at,.] = (*y.V[k])[at,.]:/x[at,k]
	}
	for (k=1; k<=m; k++) {
		u = *y.V[k] - x[.,k]:*r
		at = _igras_which(top:==k)
		if (rows(at)) u[at,.] = J(rows(at),cols(u),0)
		q = q + x[.,k]:*u
		y.V[k] = &(u[.,left])
	}
	size = rowsum(x:*x)
	y.d = 1:+size
	root = sqrt(y.d)
	u = r[.,left]:/root - q[.,left]:/(y.d+root)
	for (k=1; k<=m; k++) y.V[k] = &(*y.V[k]+x[.,k]:*u)
	if (errors) y.a = (q+size:*r):/y.d
	return(y)
}

// A flag that is set (y: result of _igras_set() for some nodes) with the
// averages M and A of the f later ones: its error and its gains (gain), the
// products of its gains with each other (own) and with those of the later
// flags (cross) for every matrix of N.
void _igras_behind(struct _igras_flag scalar y, real matrix M, real matrix A,
	pointer(real matrix) rowvector N, real matrix gain, real matrix own,
	real matrix cross)
{
	pointer(real matrix) rowvector b
	real matrix z
	real colvector g
	real scalar last, m, f, v, k
	last = cols(N)
	m = cols(*N[1])
	f = cols(y.a)-m-1
	gain = y.a[.,(f+1..f+m+1)]
	z = gain[.,(2..m+1)]
	own = J(rows(z),last,.)
	b = J(1,last,NULL)
	for (k=1; k<=last; k++) {
		b[k] = &(z*(*N[k]))
		own[.,k] = rowsum((*b[k]):*z)
	}
	own[.,last] = own[.,last] + 1:/y.d
	cross = J(rows(z),last*f,.)
	for (v=1; v<=f; v++) {
		g = y.a[.,v]
		z = M[.,((v-1)*(m+1)+1..v*(m+1))]
		gain = gain - g:*z
		z = z[.,(2..m+1)]
		for (k=1; k<=last; k++) cross[.,(v-1)*last+k] = rowsum((*b[k]):*z)
		own = own - g:*cross[.,((v-1)*last+1..v*last)]
	}
	for (v=1; v<=f; v++) {
		cross = cross - y.a[.,v]:*A[.,((v-1)*last*f+1..v*last*f)]
	}
	for (v=1; v<=f; v++) {
		own = own - y.a[.,v]:*cross[.,((v-1)*last+1..v*last)]
	}
}

// The products A of the f later flags with one more flag before them.
real matrix _igras_joined(real matrix own, real matrix cross, real matrix A)
{
	real matrix all
	real scalar last, f, v
	last = cols(own)
	f = cols(cross)/last
	all = J(rows(own),last*(f+1)^2,.)
	all[.,(1..last*(f+1))] = own,cross
	for (v=1; v<=f; v++) {
		all[.,(last*(f+1)*v+1..last*(f+1)*(v+1))] =
			cross[.,((v-1)*last+1..v*last)],
			A[.,((v-1)*last*f+1..v*last*f)]
	}
	return(all)
}

// The averages for the flags of the first columns of vectors. odds: their log
// odds, size: number of states of the sums, bits: number of their flags, N:
// covariance matrices of the units. The log weight of a pattern is the sum of
// odds - log(d)/2 over its flags minus |v|^2/2 for what they leave of the gaps
// h. The patterns form a tree with one level for every flag: a node has one
// way without the flag and one with it. All nodes of a level are calculated at
// the same time, and the averages on the way back. The number of a pattern has
// one binary digit for each flag.
//
// Up to 3^13 patterns are all weighed, of more only the probable ones: see
// _igras_probable(). Average the 3^11 largest weights at most, except for
// ties at the maximum. Omit log weights more than 20 below the best. lost:
// share of the weight that is not averaged or not followed.
struct _igras_level scalar _igras_patterns(real matrix vectors,
	pointer(real matrix) rowvector N, real colvector odds,
	real colvector size, real colvector bits, real scalar lost)
{
	struct _igras_branches scalar t
	struct _igras_level scalar x
	struct _igras_weighed scalar w
	real matrix V, turn
	real colvector unit, no, p
	real scalar n, total, least, j
	n = t.n = rows(odds)
	t.odds = odds
	// What no flag can change is the same in all patterns
	V = _igras_compact(vectors,n)
	turn = V[|1,n+2 \ rows(V),cols(V)|]
	t.m = rows(V)
	t.N = J(1,cols(N),NULL)
	for (j=1; j<=cols(N); j++) t.N[j] = &(turn*(*N[j])*turn')
	V = V[|1,1 \ t.m,n+1|],I(t.m)
	t.V = J(t.m,1,NULL)
	for (j=1; j<=t.m; j++) t.V[j] = &(V[j,.])
	unit = J(rows(size),1,1)
	for (j=rows(size)-1; j>=1; j--) unit[j] = unit[j+1]*2^bits[j+1]
	total = 1
	for (j=1; j<=rows(size); j++) total = total*size[j]
	lost = 0
	if (total<=3^13+.5) {
		no = 0
		for (j=1; j<=rows(size); j++) {
			no = no#J(size[j],1,1) +
				J(rows(no),1,1)#((0::size[j]-1)*unit[j])
		}
	}
	if (total>3^11+.5) {
		if (total<=3^13+.5) {
			w.no = no
			w.logs = _igras_scanned(t,no)
			w.done = J(rows(no),1,1)
		}
		else _igras_probable(t,size,bits,unit,w)
		least = max(w.logs)-20
		if (sum(w.logs:>=least)>177147) {
			least = min((max(w.logs)-1e-6,sort(w.logs,-1)[177148]+1e-6))
		}
		p = exp(w.logs:-max(w.logs))
		lost = sum(p:*((w.logs:<least) :| !w.done))/sum(p)
		no = sort(select(w.no,w.logs:>=least),1)
	}
	t.way = _igras_ways(no,n)
	x = _igras_walk(t,t.V,1,1)
	V = colshape(x.M,t.m+1)
	x.M = rowshape((V[.,1],V[|1,2 \ n,t.m+1|]*turn),1)
	return(x)
}

// The tree of the patterns no (in ascending order), see struct _igras_branches.
pointer(real matrix) rowvector _igras_ways(real colvector no, real scalar n)
{
	pointer(real matrix) rowvector way
	real colvector now, up, opens, node, to
	real scalar j
	way = J(1,n,NULL)
	now = no
	for (j=n; j>=1; j--) {
		up = floor(now/2)
		opens = J(rows(up),1,1)
		if (rows(up)>1) opens[|2 \ .|] = up[|2 \ .|]:>up[|1 \ rows(up)-1|]
		node = runningsum(opens)
		to = J(2*node[rows(up)],1,0)
		to[2*node:-1:+(now-2*up)] = 1::rows(up)
		way[j] = &(colshape(to,2))
		now = select(up,opens)
	}
	return(way)
}

// How many nodes are calculated at the same time, and these rows of V.
real scalar _igras_portion(pointer(real matrix) colvector V)
{
	return(max((1,floor(262144/(rows(V)*cols(*V[1]))))))
}

pointer(real matrix) colvector _igras_some_rows(
	pointer(real matrix) colvector V, real scalar from, real scalar to)
{
	pointer(real matrix) colvector U
	real scalar k
	U = J(rows(V),1,NULL)
	for (k=1; k<=rows(V); k++) U[k] = &((*V[k])[|from,1 \ to,.|])
	return(U)
}

// Vectors of the next level: first the ways without the flag (from the nodes
// off), then those with it, for which it leaves the vectors left.
pointer(real matrix) colvector _igras_next(pointer(real matrix) colvector V,
	real colvector off, pointer(real matrix) colvector left)
{
	pointer(real matrix) colvector U
	real rowvector keep
	real scalar k
	keep = 2..cols(*left[1])+1
	U = J(rows(V),1,NULL)
	for (k=1; k<=rows(V); k++) U[k] = &((*V[k])[off,keep] \ *left[k])
	return(U)
}

// What the flags leave of the gaps (the first column): half of its square.
real colvector _igras_half(pointer(real matrix) colvector V)
{
	real colvector all, v
	real scalar k
	all = J(rows(*V[1]),1,0)
	for (k=1; k<=rows(V); k++) {
		v = (*V[k])[.,1]
		all = all + v:*v
	}
	return(all/2)
}

// Log weights of the patterns no (in ascending order).
real colvector _igras_scanned(struct _igras_branches scalar t,
	real colvector no)
{
	pointer(real matrix) colvector V
	real colvector logs
	real scalar k
	V = J(t.m,1,NULL)
	for (k=1; k<=t.m; k++) V[k] = &((*t.V[k])[|1,1 \ 1,t.n+1|])
	t.way = _igras_ways(no,t.n)
	logs = J(rows(no),1,.)
	_igras_scan(t,V,1,1,0,logs)
	return(logs)
}

// Log weights of the patterns after the nodes i of the flag j, which have the
// log weights l before it.
void _igras_scan(struct _igras_branches scalar t,
	pointer(real matrix) colvector V, real scalar j, real colvector i,
	real colvector l, real colvector logs)
{
	struct _igras_flag scalar y
	real matrix to
	real colvector off, on
	real scalar n, portion, k, r
	if (j>t.n) {
		logs[i] = l - _igras_half(V)
		return
	}
	n = rows(i)
	portion = _igras_portion(V)
	if (n>portion) {
		for (k=1; k<=n; k=k+portion) {
			r = min((k+portion-1,n))
			_igras_scan(t,_igras_some_rows(V,k,r),j,i[|k \ r|],l[|k \ r|],
				logs)
		}
		return
	}
	to = (*t.way[j])[i,.]
	off = _igras_which(to[.,1])
	on = _igras_which(to[.,2])
	y = _igras_set(V,on,cols(*V[1]),0)
	_igras_scan(t,_igras_next(V,off,y.V),j+1,to[off,1] \ to[on,2],
		l[off,1] \ (l[on,1]:+t.odds[j])-ln(y.d)/2,logs)
}

// Averages over the patterns after the nodes i of the flag j.
struct _igras_level scalar _igras_walk(struct _igras_branches scalar t,
	pointer(real matrix) colvector V, real scalar j, real colvector i)
{
	struct _igras_level scalar x, y
	struct _igras_flag scalar s
	real matrix to, w, gain, own, cross, M, e
	real colvector off, on, without, with, l, both
	real rowvector h
	real scalar n, f, last, portion, k, r, v
	n = rows(i)
	f = t.n-j
	last = cols(t.N)
	if (f<0) {
		y.l = -_igras_half(V)
		y.p = y.M = y.A = J(n,0,0)
		return(y)
	}
	portion = _igras_portion(V)
	if (n>portion) {
		y.l = J(n,1,.)
		y.p = J(n,f+1,.)
		y.M = J(n,(t.m+1)*(f+1),.)
		y.A = J(n,last*(f+1)^2,.)
		for (k=1; k<=n; k=k+portion) {
			r = min((k+portion-1,n))
			x = _igras_walk(t,_igras_some_rows(V,k,r),j,i[|k \ r|])
			y.l[|k \ r|] = x.l
			y.p[|k,1 \ r,.|] = x.p
			y.M[|k,1 \ r,.|] = x.M
			y.A[|k,1 \ r,.|] = x.A
		}
		return(y)
	}
	to = (*t.way[j])[i,.]
	off = _igras_which(to[.,1])
	on = _igras_which(to[.,2])
	// Behind the flag stand the f later ones, h and the units.
	s = _igras_set(V,on,(f ? cols(*V[1]) : 2),1)
	x = _igras_walk(t,_igras_next(V,off,s.V),j+1,to[off,1] \ to[on,2])
	// Rows of x for both ways of every node; a row of zeros is added for the
	// ways that no pattern takes.
	r = rows(off)+rows(on)+1
	without = with = J(n,1,r)
	without[off,1] = runningsum(J(rows(off),1,1))
	with[on,1] = rows(off):+runningsum(J(rows(on),1,1))
	_igras_behind(s,x.M[with[on,1],.],x.A[with[on,1],.],t.N,gain=.,own=.,
		cross=.)
	x.p = x.p \ J(1,cols(x.p),0)
	x.M = x.M \ J(1,cols(x.M),0)
	x.A = x.A \ J(1,cols(x.A),0)
	gain = (gain \ J(1,cols(gain),0))[with:-rows(off),.]
	own = (own \ J(1,cols(own),0))[with:-rows(off),.]
	cross = (cross \ J(1,cols(cross),0))[with:-rows(off),.]
	// Weights of the two ways
	l = x.l \ -1e300
	l[with[on,1],1] = (l[with[on,1],1]:+t.odds[j])-ln(s.d)/2
	w = l[without],l[with]
	l = rowmax(w)
	w = exp(w:-l)
	both = rowsum(w)
	y.l = l + ln(both)
	w = w:/both
	// Averages of both ways
	M = x.M[with,.]
	y.p = w[.,2],w[.,1]:*x.p[without,.]+w[.,2]:*x.p[with,.]
	y.M = w[.,2]:*gain,w[.,1]:*x.M[without,.]+w[.,2]:*M
	y.A = _igras_joined(w[.,2]:*own,w[.,2]:*cross,
		w[.,1]:*x.A[without,.]+w[.,2]:*x.A[with,.])
	// Difference between the errors of the two ways
	e = gain[.,1]
	if (f) {
		h = (0..f-1)*(t.m+1):+1
		e = e,M[.,h]-x.M[without,h]
	}
	both = w[.,1]:*w[.,2]
	for (v=1; v<=f+1; v++) {
		h = last*((v-1)*(f+1):+(1..f+1))
		y.A[.,h] = y.A[.,h] + (both:*e[.,v]):*e
	}
	return(y)
}

// States that are near to a state of a sum with n states, a row for each state
// (see _igras_model() for their order). Up to five: all other states. More:
// those that change the flag of one report, and the one in which the table is
// wrong, which has no reports wrong or all of them as near states.
real matrix _igras_near(real scalar n)
{
	real matrix x
	real colvector k
	real scalar j, bit
	k = 0::n-1
	x = J(n,0,.)
	if (n<=5) {
		for (j=1; j<n; j++) x = x,mod(k:+j,n):+1
		return(x)
	}
	for (bit=1; 2*bit<=n; bit=2*bit) {
		x = x,k+bit*(1:-2*mod(floor(k/bit),2)):+1
	}
	if (n==bit) return(x)
	x[n,.] = 1,J(1,cols(x)-1,n-1)
	return((x,(J(n-1,1,n) \ n-1)))
}

// Digits of the sum j in the numbers of patterns: its state less 1.
real colvector _igras_digits(struct _igras_weighed scalar w,
	real colvector no, real scalar j)
{
	return(mod(floor(no/w.unit[j]),2^w.bits[j]))
}

// The near patterns of the patterns no, a row for each of them.
real matrix _igras_around(struct _igras_weighed scalar w, real colvector no)
{
	real matrix x
	real colvector k
	real scalar j
	x = J(rows(no),rows(w.of),.)
	for (j=1; j<=rows(w.size); j++) {
		k = _igras_digits(w,no,j)
		x[.,_igras_which(w.of:==j)'] =
			no:+((*w.near[j])[k:+1,.]:-1:-k)*w.unit[j]
	}
	return(x)
}

// Places of the patterns x among the weighed ones, 0 if they are not there.
// They stand in a table (key) with a prime number of lines: at the line that
// their number gives, or after some steps, whose size it gives, too.
real colvector _igras_find(struct _igras_weighed scalar w, real colvector x)
{
	real colvector at, i, line, key, on
	at = J(rows(x),1,0)
	i = 1::rows(x)
	line = mod(x,rows(w.key)):+1
	while (1) {
		key = w.key[line]
		on = _igras_which(key:==x[i])
		if (rows(on)) at[i[on]] = w.place[line[on]]
		on = _igras_which((key:!=x[i]) :& (key:>=0))
		if (!rows(on)) return(at)
		i = i[on]
		line = _igras_step_on(line[on],x[i],rows(w.key))
	}
}

real colvector _igras_step_on(real colvector line, real colvector x,
	real scalar n)
{
	real colvector next
	next = line + mod(x,n-2):+1
	return(next - n*(next:>n))
}

// Weighs the patterns x that are new, if there is room for them: at most 3^13
// patterns are weighed. Returns 0 if there is none.
real scalar _igras_enter(struct _igras_branches scalar t,
	struct _igras_weighed scalar w, real colvector x)
{
	real colvector fresh, i, line, on
	real scalar n
	fresh = select(x,!_igras_find(w,x))
	if (!rows(fresh)) return(1)
	fresh = uniqrows(fresh)
	n = rows(w.no)
	if (n+rows(fresh)>1594323) return(0)
	w.no = w.no \ fresh
	w.logs = w.logs \ _igras_scanned(t,fresh)
	w.done = w.done \ J(rows(fresh),1,0)
	w.peak = w.peak \ J(rows(fresh),1,0)
	i = 1::rows(fresh)
	line = mod(fresh,rows(w.key)):+1
	while (1) {
		// Of several patterns for the same free line one gets it.
		on = _igras_which(w.key[line]:<0)
		if (rows(on)) w.key[line[on]] = fresh[i[on]]
		on = _igras_which(w.key[line]:==fresh[i])
		if (rows(on)) w.place[line[on]] = n:+i[on]
		on = _igras_which(w.key[line]:!=fresh[i])
		if (!rows(on)) return(1)
		i = i[on]
		line = _igras_step_on(line[on],fresh[i],rows(w.key))
	}
}

// The probable ones of too many patterns.
//
// A near pattern changes one sum to a near state. The search starts from the
// pattern without a wrong figure and follows good patterns: it weighs all that
// are near to them, first those of the best pattern, then of all patterns
// within 5, 10, 15 and 20 of the best one. A pattern that is better than all
// near ones is a peak. Other peaks can differ in many sums, and all patterns
// in between can be improbable. So the search also takes all states of one sum
// in every peak, and climbs: it changes one sum, and then others, as long as
// this makes the pattern better. At most 3^13 patterns are weighed, the best
// ones are followed first, and patterns with equal weights together: their
// order would depend on rounding. Results are the numbers of the patterns,
// their log weights, and which ones have been followed (done).
void _igras_probable(struct _igras_branches scalar t, real colvector size,
	real colvector bits, real colvector unit, struct _igras_weighed scalar w)
{
	real colvector window, good, now, x, l, y
	real scalar k, j, number, room, portion, least
	w.size = size
	w.bits = bits
	w.unit = unit
	w.near = J(rows(size),1,NULL)
	w.of = J(0,1,.)
	for (j=1; j<=rows(size); j++) {
		w.near[j] = &(_igras_near(size[j]))
		w.of = w.of \ J(cols(*w.near[j]),1,j)
	}
	number = rows(w.of)
	w.no = w.logs = w.done = w.peak = J(0,1,.)
	w.key = J(4194301,1,-1)
	w.place = J(4194301,1,0)
	(void) _igras_enter(t,w,0)
	window = 1e-6 \ 5 \ 10 \ 15 \ 20
	for (k=1; k<=rows(window); k++) {
		while (1) {
			good = w.logs:>=max(w.logs)-window[k]
			now = _igras_which(good :& !w.done)
			if (rows(now)) {
				room = floor((1594323-rows(w.no))/number)
				if (rows(now)>room) {
					if (room<1594.323) return
					least = sort(w.logs[now],-1)[room+1]
					now = select(now,w.logs[now]:>least+1e-6)
					if (!rows(now)) return
				}
				x = vec(_igras_around(w,w.no[now]))
				(void) _igras_enter(t,w,x)
				w.done[now] = J(rows(now),1,1)
				l = w.logs[now]
				y = colmax(rowshape(w.logs[_igras_find(w,x)],number))'
				w.peak[now] = y:<=l+1e-9*_igras_larger(abs(l),1)
				continue
			}
			now = _igras_which(good :& w.peak)
			if (!rows(now)) break
			portion = max((1,floor(1594323/number^2)))
			if (rows(now)>portion) {
				now = now[order((-round(1e6*w.logs[now]),w.no[now]),(1,2))]
				now = now[|1 \ portion|]
			}
			w.peak[now] = J(rows(now),1,0)
			if (!_igras_rise(t,w,w.no[now])) {
				w.done[now] = J(rows(now),1,0)
				return
			}
		}
	}
}

// The search climbs from the peaks no. Returns 0 if there is no room.
real scalar _igras_rise(struct _igras_branches scalar t,
	struct _igras_weighed scalar w, real colvector no)
{
	real matrix x, stay, y
	real colvector all, at, fixed, l, top, on, i
	real scalar number, j
	number = rows(w.of)
	at = vec(_igras_around(w,no))
	all = at
	for (j=1; j<=rows(w.size); j++) {
		if (w.size[j]<=5) continue
		x = (no-_igras_digits(w,no,j)*w.unit[j])#J(w.size[j],1,1)
		all = all \ x + J(rows(no),1,1)#((0::w.size[j]-1)*w.unit[j])
	}
	if (!_igras_enter(t,w,all)) return(0)
	fixed = w.of#J(rows(no),1,1)
	l = w.logs[_igras_find(w,at)]
	while (rows(at)) {
		x = _igras_around(w,at)
		stay = J(1,number,fixed):==w.of'
		x = x:*!stay + at:*stay
		if (!_igras_enter(t,w,vec(x))) return(0)
		y = rowshape(w.logs[_igras_find(w,vec(x))],number)'
		top = rowmax(y)
		on = _igras_which(top:>l+1e-9*_igras_larger(abs(l),1))
		i = _igras_column(y:>=top-1e-9*_igras_larger(abs(top),1))
		at = colshape(x,1)[(on:-1)*number+i[on,1],1]
		l = top[on,1]
		fixed = fixed[on,1]
	}
	return(1)
}

// Orthogonal steps (Householder) after which only the rows that are returned
// have values in the first n columns of V. With the largest column and the
// largest element of it first, rows of very different size keep their digits.
// A power of two (unit), which changes no digit, keeps the squares within the
// range of the computer.
real matrix _igras_compact(real matrix V, real scalar n)
{
	real matrix all, now, part, whole
	real colvector open, left, done, x
	real scalar i, j, size, unit
	all = V
	open = 1::rows(V)
	left = 1::n
	done = J(0,1,.)
	while (rows(open) & rows(left)) {
		now = all[open,.]
		size = max(abs(now[.,left]))
		if (!size) break
		// 2^k would not be exact for large k. Numbers out of range are missing.
		unit = 1
		while (unit<=size/2 & unit<.) unit = 2*unit
		while (unit>size) unit = unit/2
		part = now[.,left]/unit
		j = _igras_first(colsum(part:*part)')
		x = part[.,j]
		i = _igras_first(abs(x))
		x[i] = x[i] + sign(x[i])*sqrt(sum(x:*x))
		size = 2/sum(x:*x)
		whole = abs(now) + abs(x)*(abs(x)'*abs(now))*size
		now = _igras_trim(now-x*(x'*now)*size,whole,1e-10)
		all[open,.] = now
		done = done \ open[i]
		open = open[_igras_which((1::rows(open)):!=i),1]
		all[open,left[j]] = J(rows(open),1,0)
		left = left[_igras_which((1::rows(left)):!=j),1]
	}
	return(all[done,.])
}

// ---- More patterns than can be added up ----------------------------------

// The search for the most probable pattern and the comparison of the sums with
// each other use M = X'X and v = X'h, which are quick to change but lose
// digits if subtotals are very precise. So here (f, Y, h) their standard errors
// are at least 1/100 of that of the table. on: rows of the reports in Y,
// effect: change of the sums by the errors of the flags, rest: variances of
// the sums if all figures are right, R = X'Y', member: flags of every sum.
struct _igras_flags scalar _igras_rough(struct _igras_flags scalar D,
	real matrix G, real colvector f, real matrix Y, real colvector on,
	real colvector h)
{
	struct _igras_flags scalar r
	real matrix hat
	real colvector its, coef
	real scalar j
	r = D
	r.X = Y[on,.]'*D.C
	r.M = r.X'*r.X
	r.v = r.X'*h
	r.R = r.X'*Y'
	hat = G*(Y[on,.]*Y[on,.]')
	coef = D.coef
	if (D.tables) {
		its = D.at[|D.reports+1 \ rows(D.at)|]
		coef[|D.reports+1 \ rows(D.at)|] =
			f[its]:*f[its]:*D.jump[its]:/diagonal(G)[its]
	}
	r.effect = hat[.,D.at]:*coef'
	r.rest = f:*f:*diagonal(hat)
	r.member = J(rows(D.at),rows(D.size),0)
	for (j=1; j<=rows(D.size); j++) {
		r.member[*D.flags[j],j] = J(rows(*D.flags[j]),1,1)
	}
	return(r)
}

// One pattern as the base (state at[j] of the sum j). The others are described
// by the flags U that they change. With O and a of the base, J is I + M - M*O*M
// for flags that are not set there, -O for those that are and O*M between the
// two kinds, and w is v - M*a or a: see _igras_changed(). sets: the flags that
// every state of a sum changes; effect, rest: as in D, for changes of the base.
struct _igras_base scalar _igras_rebase(struct _igras_flags scalar D,
	real colvector at)
{
	struct _igras_base scalar base
	real matrix P, X, part
	real colvector on, off, i
	real scalar n, j, k
	n = rows(D.v)
	base.at = at
	base.z = J(n,1,0)
	for (j=1; j<=rows(at); j++) {
		base.z[*D.flags[j]] = (*D.states[j])[at[j],.]'
	}
	on = _igras_which(base.z)
	off = _igras_which(!base.z)
	base.J = D.M + I(n)
	base.w = D.v
	base.a = J(n,1,0)
	base.O = J(n,n,0)
	base.back = I(n)
	base.cost = D.odds
	base.l = 0
	if (rows(on)) {
		P = base.J[on,on]
		base.l = sum(D.odds[on,1]) - sum(ln(diagonal(cholesky(P))))
		P = cholinv(P,1e-6)
		base.a[on] = P*base.w[on,1]
		base.l = base.l + sum(base.a:*base.w)/2
		if (rows(off)) {
			part = base.J[on,off]
			X = P*part
			base.J[off,off] = base.J[off,off] - part'*X
			base.J[on,off] = X
			base.J[off,on] = X'
			base.w[off] = base.w[off,1] - part'*base.a[on,1]
			base.back[on,off] = -X
		}
		base.J[on,on] = -P
		base.w[on] = base.a[on,1]
		base.O[on,on] = P
		base.back[on,on] = P
		base.cost[on] = -base.cost[on,1]
	}
	base.sets = J(rows(D.of),1,NULL)
	for (k=1; k<=rows(D.of); k++) {
		i = *D.flags[D.of[k]]
		base.sets[k] = &(i[_igras_which(
			(*D.states[D.of[k]])[D.no[k],.]':!=base.z[i,1]),1])
	}
	base.effect = D.effect*base.back
	base.rest = D.rest + rowsum((D.effect*base.O):*D.effect)
	return(base)
}

// The pattern that changes the flags U of the base, l: its log weight against
// the base. The errors of all flags change by back*N*w (mean, b = N*w) and by
// back*N*back' (covariance matrix).
pointer(struct _igras_pattern scalar) scalar _igras_changed(
	struct _igras_base scalar base, real colvector U)
{
	struct _igras_pattern scalar c
	real matrix H, low, up
	real colvector w, q, p
	real scalar n, large
	n = rows(U)
	H = base.J[U,U]
	w = base.w[U,1]
	c.N = H
	large = 0
	if (n==1) {
		c.N = 1/H
		large = ln(abs(H))
	}
	if (n==2) {
		large = H[1,1]*H[2,2] - H[2,1]*H[1,2]
		c.N = (H[2,2],-H[1,2] \ -H[2,1],H[1,1])/large
		large = ln(abs(large))
	}
	if (n>2) {
		q = 1:/sqrt(abs(diagonal(H)))
		H = H:*(q*q')
		c.N = luinv(H,1e-6):*(q*q')
		lud(H,low=.,up=.,p=.)
		large = sum(ln(abs(diagonal(up)))) - 2*sum(ln(q))
	}
	c.U = U
	c.b = c.N*w
	c.l = sum(base.cost[U,1]) - large/2 + sum(c.b:*w)/2
	return(&c)
}

// The pattern with the states to of the sums on, the others as in the base.
pointer(struct _igras_pattern scalar) scalar _igras_with(
	struct _igras_flags scalar D, struct _igras_base scalar base,
	real colvector to, real colvector on)
{
	real colvector U
	real scalar j
	U = J(0,1,.)
	for (j=1; j<=rows(on); j++) U = U \ *base.sets[D.start[on[j]]+to[j]]
	return(_igras_changed(base,U))
}

// Which sums are not independent of each other? The log weight of two flags
// that change together differs from the sum of the two by more than 0.001.
real matrix _igras_coupled(struct _igras_flags scalar D,
	struct _igras_base scalar base)
{
	real matrix q, r, more
	real colvector m, a, c
	real scalar n
	n = rows(base.w)
	m = diagonal(base.J)
	a = base.w:/m
	c = base.w:*a
	q = base.J:*base.J:/(m*m')
	r = _igras_larger(1:-q,0)
	more = ((J(1,n,c)+J(n,1,c')):*q - 2*(a*a'):*base.J):/r - ln(r)
	// Missing (a division by zero) counts as large.
	return((D.member'*(abs(more):>.002)*D.member):>0)
}

// Some patterns x with the probabilities p: change of the mean of every sum
// and of its variance against the base.
real matrix _igras_shift(struct _igras_base scalar base,
	pointer(struct _igras_pattern scalar) colvector x, real colvector p)
{
	real matrix W
	real colvector center, square, e
	real scalar k
	center = square = J(rows(base.effect),1,0)
	for (k=1; k<=rows(x); k++) {
		if (!rows(x[k]->U)) continue
		W = base.effect[.,x[k]->U]
		e = W*(x[k]->b)
		center = center + p[k]*e
		square = square + p[k]*(rowsum((W*(x[k]->N)):*W)+e:*e)
	}
	return((center,square-center:*center))
}

// From the pattern start on, the sum that gains most goes to its best state,
// until no sum gains. Only sums that are linked with changed ones move, stay
// does not. l: log weight of the result.
real colvector _igras_climb(struct _igras_flags scalar D,
	struct _igras_base scalar base, real matrix linked, real scalar step,
	real colvector start, real scalar stay, real scalar l)
{
	pointer(struct _igras_pattern scalar) scalar c
	real colvector to, all, moved, near, gain, now
	real scalar i, k
	to = start
	all = 1::rows(to)
	c = _igras_with(D,base,to,all)
	l = c->l
	while (1) {
		moved = to:!=base.at
		near = moved :| (linked*moved:>0)
		gain = J(rows(D.of),1,-1e300)
		now = _igras_which(near[D.of,1] :& (D.of:!=stay) :&
			(D.no:!=to[D.of,1]))
		for (k=1; k<=rows(now); k++) {
			i = now[k]
			c = _igras_with(D,base,_igras_put(to,D.of[i],D.no[i]),all)
			gain[i] = c->l
		}
		i = _igras_top(gain,step)
		if (gain[i]<=l+step) break
		to[D.of[i]] = D.no[i]
		l = gain[i]
	}
	return(to)
}

// All changes of two sums; the state of the first one runs faster. one: all
// changes of one sum.
pointer(struct _igras_pattern scalar) colvector _igras_two(
	struct _igras_flags scalar D, struct _igras_base scalar base,
	pointer(struct _igras_pattern scalar) colvector one, real rowvector pair)
{
	pointer(struct _igras_pattern scalar) colvector x
	real scalar n, i, j, a, b, k
	n = D.size[pair[1]]
	x = J(n*D.size[pair[2]],1,NULL)
	k = 0
	for (j=1; j<=D.size[pair[2]]; j++) {
		for (i=1; i<=n; i++) {
			k++
			a = D.start[pair[1]]+i
			b = D.start[pair[2]]+j
			if (!rows(*base.sets[a])) x[k] = one[b]
			else if (!rows(*base.sets[b])) x[k] = one[a]
			else {
				x[k] = _igras_changed(base,*base.sets[a] \ *base.sets[b])
			}
		}
	}
	return(x)
}

// States of two sums at the place k of such a list; n: number of states of
// the first one.
real colvector _igras_split(real scalar k, real scalar n)
{
	return((mod(k-1,n)+1) \ (floor((k-1)/n)+1))
}

// Search for the most probable pattern, the base. The sum that gains most goes
// to its best state. If no single sum gains, two sums change together; if no
// two sums gain, every sum is put into each of its other states and the others
// follow it, one by one. The patterns where this ends are kept (ends).
struct _igras_found scalar _igras_search(struct _igras_flags scalar D)
{
	struct _igras_found scalar f
	real matrix linked, pair, seen
	real colvector l1, top, to, higher, other, i, j
	real scalar number, step, k, q, n, l
	number = rows(D.size)
	f.base = _igras_rebase(D,J(number,1,1))
	while (1) {
		step = 1e-9*max((1,abs(f.base.l)))
		f.one = J(rows(D.of),1,NULL)
		for (k=1; k<=rows(D.of); k++) {
			f.one[k] = _igras_changed(f.base,*f.base.sets[k])
		}
		l1 = _igras_logs(f.one)
		k = _igras_top(l1,step)
		if (l1[k]>step) {
			f.base = _igras_rebase(D,_igras_put(f.base.at,D.of[k],D.no[k]))
			continue
		}
		linked = _igras_coupled(D,f.base)
		f.pairs = J(0,2,.)
		for (k=1; k<number; k++) {
			i = _igras_which(linked[k,.]' :& ((1::number):>k))
			f.pairs = f.pairs \ (J(rows(i),1,k),i)
		}
		f.ends = J(0,number,.)
		f.two = J(rows(f.pairs),1,NULL)
		if (!rows(f.pairs)) break
		top = J(rows(f.pairs),1,.)
		for (q=1; q<=rows(f.pairs); q++) {
			f.two[q] = &(_igras_two(D,f.base,f.one,f.pairs[q,.]))
			top[q] = max(_igras_logs(*f.two[q]))
		}
		q = _igras_top(top,step)
		if (top[q]>step) {
			k = _igras_top(_igras_logs(*f.two[q]),step)
			f.base = _igras_rebase(D,_igras_put(f.base.at,f.pairs[q,.]',
				_igras_split(k,D.size[f.pairs[q,1]])))
			continue
		}
		// Three or more sums. pair: log weights of all changes of two sums
		pair = J(rows(D.of),rows(D.of),-1e300)
		for (q=1; q<=rows(f.pairs); q++) {
			i = D.start[f.pairs[q,1]]:+(1::D.size[f.pairs[q,1]])
			j = D.start[f.pairs[q,2]]:+(1::D.size[f.pairs[q,2]])
			pair[j,i] = colshape(_igras_logs(*f.two[q]),rows(i))
			pair[i,j] = pair[j,i]'
		}
		seen = J(0,number,.)
		higher = J(0,1,.)
		other = _igras_which(D.no:!=f.base.at[D.of,1])
		for (n=1; n<=rows(other); n++) {
			k = other[n]
			// Does another sum follow?
			if (max(pair[k,.])<=l1[k]+step) continue
			i = k \ _igras_top(pair[k,.]',step)
			to = _igras_put(f.base.at,D.of[i],D.no[i])
			if (rows(seen)) {
				if (any(rowsum(seen:!=to'):==0)) continue
			}
			seen = seen \ to'
			to = _igras_climb(D,f.base,linked,step,to,D.of[k],l)
			if (l>step) {
				higher = to
				break
			}
			if (sum(to:!=f.base.at)>2) f.ends = f.ends \ to'
		}
		if (!rows(higher)) break
		to = _igras_climb(D,f.base,linked,step,higher,0,l)
		f.base = _igras_rebase(D,to)
	}
	return(f)
}

// Largest change e of a sum: v is its variance.
real scalar _igras_most(real matrix e, real colvector v)
{
	return(max((abs(e[.,1]):/sqrt(v) \ abs(e[.,2]):/(2*v))))
}

// Patterns x with their probabilities, counted several times.
pointer(struct _igras_some scalar) scalar _igras_counted(
	pointer(struct _igras_pattern scalar) colvector x, real scalar times)
{
	struct _igras_some scalar s
	s.x = x
	s.p = _igras_chance(x)
	s.times = times
	return(&s)
}

// How far sums depend on each other. one, two: the changes of one sum and of
// two sums with their probabilities, e1: what those of one sum change, see
// _igras_shift(). The link of two sums is the largest difference between their
// joint result, the others as in the base, and that of the two one by one:
// probability, mean of a sum (in standard errors), standard error (relative).
// Some patterns with two or more changed sums are more probable than their
// parts: their sums are linked by the probability of the pattern, and with
// every other sum by what the pattern changes for it.
real matrix _igras_links(struct _igras_flags scalar D,
	struct _igras_found scalar f,
	pointer(struct _igras_some scalar) colvector one,
	pointer(struct _igras_some scalar) colvector two)
{
	struct _igras_base scalar there
	pointer(struct _igras_pattern scalar) colvector x
	pointer(real matrix) colvector e1
	real matrix link, joint, e
	real colvector l1, l2, now, at, to, on, other, p
	real scalar number, step, i, j, k, q, r, c
	number = rows(D.size)
	link = J(number,number,0)
	e1 = J(number,1,NULL)
	for (j=1; j<=number; j++) {
		e1[j] = &(_igras_shift(f.base,one[j]->x,one[j]->p))
	}
	l1 = _igras_logs(f.one)
	step = 1e-9*max((1,abs(f.base.l)))
	joint = f.ends
	for (q=1; q<=rows(f.pairs); q++) {
		i = f.pairs[q,1]
		j = f.pairs[q,2]
		p = two[q]->p
		e = _igras_shift(f.base,two[q]->x,p)
		link[i,j] = max((sum(abs(p-vec((one[i]->p)*(one[j]->p)')))/2,
			_igras_most(e-*e1[i]-*e1[j],f.base.rest+e[.,2])))
		l2 = _igras_logs(*f.two[q])
		now = _igras_which(l2:>ln(.001))
		for (r=1; r<=rows(now); r++) {
			at = D.start[f.pairs[q,.]'] + _igras_split(now[r],D.size[i])
			if (l2[now[r]]<=max(l1[at])+step) continue
			joint = joint \ _igras_put(f.base.at,(i \ j),D.no[at])'
		}
	}
	for (k=1; k<=rows(joint); k++) {
		to = joint[k,.]'
		x = _igras_with(D,f.base,to,1::number)
		c = invlogit(x->l)
		if (c<=.001) continue
		on = _igras_which(to:!=f.base.at)
		other = _igras_which(to:==f.base.at)
		e = _igras_shift(f.base,x,c)
		link[on,on] = _igras_larger(link[on,on],
			max((c,_igras_most(e,f.base.rest+e[.,2]))))
		there = _igras_rebase(D,to)
		for (r=1; r<=rows(other); r++) {
			j = other[r]
			x = J(D.size[j],1,NULL)
			for (q=1; q<=rows(x); q++) {
				x[q] = _igras_changed(there,*there.sets[D.start[j]+q])
			}
			p = _igras_chance(x)
			e = _igras_shift(there,x,p) - *e1[j]
			link[j,on] = _igras_larger(link[j,on],
				c*max((sum(abs(p-(one[j]->p)))/2,
				_igras_most(e,f.base.rest+(*e1[j])[.,2]))))
		}
	}
	return(_igras_larger(link,link'))
}

// Groups of sums with links above 0.001: the largest ones first and equal ones
// together, as long as the group has at most 3^13 patterns.
real colvector _igras_groups(real matrix link, real colvector size)
{
	real matrix open
	real colvector group, next, label, on, now, l
	real scalar i, j, q
	group = 1::rows(size)
	open = J(0,2,.)
	l = J(0,1,.)
	for (j=1; j<rows(size); j++) {
		on = _igras_which((link[.,j]:>.001) :& (group:>j))
		open = open \ (J(rows(on),1,j),on)
		l = l \ link[on,j]
	}
	while (rows(l)) {
		now = l:>=max(l)*(1-1e-6)
		next = group
		for (q=1; q<=rows(l); q++) {
			if (!now[q]) continue
			i = min((next[open[q,1]],next[open[q,2]]))
			j = max((next[open[q,1]],next[open[q,2]]))
			next = next + (i-j)*(next:==j)
		}
		label = uniqrows(next)
		for (q=1; q<=rows(label); q++) {
			on = _igras_which(next:==label[q])
			if (sum(ln(size[on]))<=13*ln(3)+1e-9) {
				group[on] = J(rows(on),1,label[q])
			}
		}
		on = _igras_which(!now)
		open = open[on,.]
		l = l[on,1]
	}
	return(group)
}

// Averages over the patterns as in _igras_weigh(), which does all of it for up
// to 3^13 patterns. With at most 50 flags (the number of a pattern has a binary
// digit for each) it takes the probable patterns if they hold all but 0.001 of
// the weight. Otherwise (here) the sums are divided into groups, see
// _igras_links(). All patterns of a group are added up, the other sums as in
// the base. The changes that the groups bring are added; two sums of different
// groups add what they change together beyond the two one by one. The groups
// are not used if one of their probabilities differs from that of the probable
// patterns (whole; none if lost is missing) by more than twice the weight that
// these have lost. rough: result of _igras_rough(), S: covariance matrices of
// the gaps. more: change of the gains by the pairs of sums, near: the averages
// are only approximate. More than 0.001 of the weight is lost then, or two
// groups have a link above 0.001 or sums that change the weights of each other
// (_igras_coupled).
struct _igras_mean scalar _igras_average(struct _igras_flags scalar D,
	real colvector h, pointer(real matrix) rowvector N,
	pointer(real matrix) rowvector S, struct _igras_flags scalar rough,
	struct _igras_mean scalar whole)
{
	struct _igras_found scalar f
	struct _igras_mean scalar all, start, x
	pointer(struct _igras_some scalar) colvector one, two, use
	pointer(struct _igras_pattern scalar) scalar c
	pointer(real matrix) colvector still, states
	pointer(real matrix) rowvector H, near, A
	real matrix link, apart, B, O, between, side
	real colvector group, label, on, times, p, center, first, U
	real scalar number, n, last, lost, i, j, k, q, r, w
	f = _igras_search(rough)
	number = rows(D.size)
	last = cols(N)
	one = J(number,1,NULL)
	for (j=1; j<=number; j++) {
		one[j] = _igras_counted(f.one[|D.start[j]+1 \ D.start[j]+D.size[j]|],1)
	}
	two = J(rows(f.pairs),1,NULL)
	for (q=1; q<=rows(two); q++) two[q] = _igras_counted(*f.two[q],1)
	link = _igras_links(rough,f,one,two)
	group = _igras_groups(link,D.size)
	apart = J(1,number,group):!=group'
	lost = max(link:*apart)
	// The base, and what every group changes
	still = J(number,1,NULL)
	for (j=1; j<=number; j++) {
		still[j] = &((*D.states[j])[f.base.at[j],.])
	}
	all = start = _igras_weigh(D,h,N,still)
	label = uniqrows(group)
	for (k=1; k<=rows(label); k++) {
		on = _igras_which(group:==label[k])
		states = still
		states[on] = D.states[on]
		x = _igras_weigh(D,h,N,states)
		lost = max((lost,x.lost))
		all.p = all.p + (x.p-start.p)
		all.a = all.a + (x.a-start.a)
		all.T = all.T + (x.T-start.T)
		for (i=1; i<=last; i++) {
			all.A[i] = &(*all.A[i] + (*x.A[i]-*start.A[i]))
		}
	}
	// Two sums of different groups
	use = J(0,1,NULL)
	times = J(number,1,0)
	for (q=1; q<=rows(two); q++) {
		i = f.pairs[q,1]
		j = f.pairs[q,2]
		if (link[i,j]<=1e-6 | !apart[i,j]) continue
		use = use \ two[q]
		times[i] = times[i]+1
		times[j] = times[j]+1
	}
	for (j=1; j<=number; j++) {
		if (times[j]) use = use \ _igras_counted(one[j]->x,-times[j])
	}
	n = rows(D.odds)
	B = f.base.back
	p = center = J(n,1,0)
	O = between = J(n,n,0)
	H = near = A = J(1,last,NULL)
	for (i=1; i<=last; i++) {
		H[i] = &(rough.R*(*S[i])*rough.R' + (i==last)*I(n))
		near[i] = &(B'*(*H[i])*B)
		A[i] = &(J(n,n,0))
	}
	for (k=1; k<=rows(use); k++) {
		first = J(n,1,0)
		on = _igras_which((use[k]->p):>1e-12)
		for (r=1; r<=rows(on); r++) {
			c = (use[k]->x)[on[r]]
			U = c->U
			if (!rows(U)) continue
			w = (use[k]->p)[on[r]]
			first[U] = first[U,1] + w*(c->b)
			w = w*(use[k]->times)
			p[U] = p[U,1] :+ w
			center[U] = center[U,1] + w*(c->b)
			O[U,U] = O[U,U] + w*(c->N)
			between[U,U] = between[U,U] + w*((c->b)*(c->b)')
			for (i=1; i<=last; i++) {
				(*A[i])[U,U] = (*A[i])[U,U] +
					w*((c->N)*(*near[i])[U,U]*(c->N))
			}
		}
		U = _igras_which(first)
		if (rows(U)) {
			between[U,U] = between[U,U] -
				(use[k]->times)*(first[U,1]*first[U,1]')
		}
	}
	p = all.p + p:*(1:-2*f.base.z)
	p = _igras_smaller(_igras_larger(p,0),1)
	if (whole.lost<.) {
		if (max(abs(whole.p-p))>2*whole.lost) return(whole)
	}
	all.p = p
	all.a = all.a + B*center
	all.more = B*O*B'*rough.R
	for (i=1; i<=last; i++) {
		side = f.base.O*(*H[i])*B*O*B'
		all.A[i] = &(*all.A[i] + side + side' +
			B*(*A[i]+(i==last)*between)*B')
	}
	all.near = lost>.001 | any(_igras_coupled(rough,f.base) :& apart)
	return(all)
}

// A wrong figure can multiply the rounding error of terms that cancel.
real matrix _igras_effect(struct _igras_noise scalar noise, real matrix Q,
	real matrix Y)
{
	real matrix e
	e = _igras_out(noise,Q)
	return(_igras_trim(e*Y',abs(e)*abs(Y)',1e-12))
}

// Which figure is wrong where a subtotal and the table disagree? The subtotals
// b (standard errors s) and the balanced table y. problem: cells of the
// subtotals, errors of the table, and size of the values. share: prior
// probabilities, parts: sources of the errors with their covariances, see
// _igras_sources(). The mean x of all patterns can miss the limits of the
// cells, see _igras_within().
struct _igras_doubts scalar _igras_doubtful(
	struct _igras_problem scalar problem, real colvector y, real colvector b,
	real colvector s, real rowvector share,
	struct _igras_source rowvector parts)
{
	struct _igras_doubts scalar q
	struct _igras_noise scalar noise
	struct _igras_settled scalar W
	struct _igras_pull scalar r
	struct _igras_flags scalar D
	struct _igras_mean scalar m
	pointer(real matrix) rowvector N, S
	real matrix L, A, E, G, Y, pull
	real colvector use, gap, rough, sure, open, both, on, d, g, f, h, z, known
	real colvector shift, rest, bad
	real scalar k, i
	noise = problem.noise
	L = problem.L
	k = rows(b)
	A = _igras_into(noise,L')
	use = colsum(_igras_has(noise,A):^2)':>0
	gap = b - L*y
	on = _igras_which((s:>0) :& (abs(gap):>1e100))
	if (rows(on)) {
		_igras_stop(459,sprintf("doubt: subtotal %g is too far from the " +
			"table, check its value and its unit",on[1]))
	}
	rough = _igras_rounding(noise,A,problem.size)
	sure = _igras_which(use :& (s:==0))
	open = _igras_which(use :& (s:>0))
	// What the exact subtotals leave of the others: errors E, variances g, gaps
	// d (g = 0: exact information determines them)
	W = _igras_settle(noise,A[.,sure],s[sure,1])
	pull = _igras_effect(noise,W.Q,W.Y)
	d = gap - L*(pull*gap[sure,1])
	E = J(noise.number,0,0)
	g = J(0,1,.)
	if (rows(open)) {
		r = _igras_pulled(noise,W,A[.,open])
		E = r.e[|1,1 \ noise.number,cols(r.e)|]
		g = colsum(E:*E)'
		bad = _igras_which((g:>0) :& (_igras_larger(abs(d[open,1]),
			s[open,1]):^3 :> 1e300*g))
		if (rows(bad)) {
			i = open[bad[1]]
			if (abs(d[i])>=s[i]) {
				_igras_stop(459,sprintf("doubt: subtotal %g is too far " +
					"from the table, check its value and its unit",i))
			}
			_igras_stop(459,sprintf("doubt: the standard error of subtotal " +
				"%g is too large for the table, check its value and its unit",
				i))
		}
	}
	// A sum that exact information determines says nothing about the others.
	on = open[_igras_which(g:>0),1]
	both = sure \ on
	// Smaller standard errors of the reports would only cost digits: the logs
	// of the weights grow with (d/f)^2, and what the other subtotals add to
	// them has to stay visible.
	f = s
	if (rows(open)) {
		f[open] = _igras_larger(_igras_larger(s[open,1],1e-6*sqrt(g)),
			1e-6*abs(d[open,1]):*(g:>0))
	}
	// Independent combinations h of the gaps for the standard errors f
	W = _igras_settle(noise,A[.,both],f[both,1])
	Y = J(k,cols(W.Y),0)
	if (rows(both)) Y[both,.] = W.Y
	h = _igras_trim(Y'*gap,abs(Y)'*rough,1)
	q.K = _igras_effect(noise,W.Q,Y)
	q.report = q.table = shift = J(k,1,0)
	// A sum that exact information determines: only its reports can be wrong.
	known = (s:>0) :& !use
	if (rows(open)) known[open] = g:==0
	if (share[1]>0) {
		z = _igras_trim(gap,rough,1)
		rest = rough + abs(L)*(abs(pull)*rough[sure,1])
		if (rows(open)) z[open] = _igras_trim(d[open,1],rest[open,1],1)
		z = editmissing(z:/s,0)
		z = ln(share[1]/(1-share[1])) - ln(10) :+ .495*z:*z
		q.report = known:*editmissing(invlogit(z),1)
	}
	q.s = s
	q.near = 0
	q.row = q.coef = J(0,1,.)
	q.T = J(0,k,0)
	q.A = J(1,length(parts)+1,&(J(0,0,0)))
	if (rows(on)) {
		E = E[.,_igras_which(g:>0)]
		G = _igras_trim(E'*E,abs(E)'*abs(E),1e-12)
		D = _igras_model(G,f[on,1],Y[on,.],share,d[on,1],s[on,1])
		d = f[on,1]:*f[on,1]
		S = N = q.A
		for (i=1; i<=length(parts); i++) S[i] = &(parts[i].G)
		S[i] = &(diag(s:*s))
		for (i=1; i<=cols(S); i++) {
			N[i] = &(_igras_trim(Y'*(*S[i])*Y,abs(Y)'*abs(*S[i])*abs(Y),
				1e-12))
		}
		m.lost = .
		if (rows(D.odds)<=50) m = _igras_weigh(D,h,N,D.states)
		m.near = m.lost>.001
		if (m.near & (rows(D.odds)>50 |
		              sum(ln(D.size))>13*ln(3)+1e-9)) {
			f[on] = _igras_larger(f[on,1],1e-2*sqrt(diagonal(G)))
			W = _igras_settle(noise,A[.,both],f[both,1])
			E = J(k,cols(W.Y),0)
			E[both,.] = W.Y
			z = _igras_trim(E'*gap,abs(E)'*rough,1)
			m = _igras_average(D,h,N,S,_igras_rough(D,G,f[on,1],E,on,z),m)
		}
		q.near = m.near
		q.A = m.A
		q.T = m.T*Y'
		if (rows(m.more)) q.T = q.T + m.more
		if (D.reports) q.report[on] = m.p[|1 \ D.reports|]
		if (D.tables) q.table[on] = m.p[D.reports:+D.same,1]
		q.s[on] = 1:/sqrt((1:-q.report[on,1]):/d +
			q.report[on,1]:/(d+D.more:*D.more))
		q.row = on[D.at,1]
		q.coef = D.coef
		for (i=1; i<=rows(q.row); i++) {
			shift[q.row[i]] = shift[q.row[i]] + q.coef[i]*m.a[i]
		}
	}
	q.x = y + q.K*(gap+shift)
	return(q)
}

// Variance that errors of the gaps with the covariance matrix N bring.
real colvector _igras_brought(real matrix k, real matrix t, real matrix T,
	real matrix N, real matrix A)
{
	real matrix a
	a = k*N
	return(rowsum(a:*k) + 2*rowsum((a*T'):*t) + rowsum((t*A):*t))
}

// Standard errors with doubt, in the order of _igras_standard(): variance of
// the mean of all patterns (sources of the errors, errors of the subtotals and
// of wrong figures, differences between the patterns) and the square of its
// distance from the final table x. w: sizes of the cells.
real colvector _igras_spread(struct _igras_source rowvector parts,
	real matrix L, struct _igras_doubts scalar q, real colvector s,
	real colvector x, real colvector w, real colvector exact)
{
	real matrix k, t, center
	real colvector v, d, se
	real scalar nr, part, i
	nr = parts[1].nr
	se = J(0,1,.)
	for (part=1; part<=3; part++) {
		k = _igras_trim(_igras_part(part,q.K,L,nr),
			_igras_part(part,abs(q.K),L,nr),1e-12)
		t = k[.,q.row]:*q.coef'
		center = k + t*q.T
		v = _igras_larger(_igras_brought(k,t,q.T,diag(s:*s),
			*q.A[cols(q.A)]),0)
		for (i=1; i<=length(parts); i++) {
			d = part==1 ? parts[i].cell :
				(part==2 ? parts[i].line : parts[i].group)
			d = d + _igras_brought(k,t,q.T,parts[i].G,*q.A[i]) -
				2*rowsum(center:*_igras_part(part,parts[i].V,L,nr))
			v = v + _igras_clean(d,_igras_before(parts[i],part,L))
		}
		d = _igras_part(part,q.x-x,L,nr)
		d = d:*(abs(d):>1e-12*_igras_part(part,w,L,nr) +
			1e-14*_igras_part(part,abs(q.x-x),L,nr))
		se = se \ sqrt(v+d:*d)
	}
	return(se:*!exact)
}

// ---- Inputs, order of the steps and result -------------------------------

string scalar _igras_show(real scalar x)
{
	return(strtrim(sprintf("%9.3g",x)))
}

// What was done to the older table, the totals and the subtotals.
void _igras_summary()
{
	real matrix x, d
	real scalar k
	string scalar route
	route = st_global("e(rec_route)")
	printf("{txt}Older table: {res}%s\n",
		route=="complete" ? "complete" : (route=="history" ?
		"completed with an earlier table" : "filled in by TMPinvi"))
	x = abs(st_matrix("e(rec_rows)")[.,4] \ st_matrix("e(rec_cols)")[.,4])
	if (all(x:>=.)) printf("{txt}Totals: {res}exact\n")
	else {
		printf("{txt}Totals: {res}reconciled{txt}, largest change {res}%s" +
			"{txt} stated standard errors\n",_igras_show(max(x)))
	}
	x = st_matrix("e(rec_subtotals)")
	if (rows(x)) {
		printf("{p 0 6 2}{txt}Subtotals: {res}%g{txt} (%s), largest change " +
			"{res}%s{txt} stated standard errors, smallest weight " +
			"{res}%s{p_end}\n",
			rows(x),st_global("e(rec_reports)"),
			_igras_show(max((abs(x[.,4]) \ 0))),_igras_show(min(x[.,8])))
	}
	d = st_matrix("e(rec_doubt)")
	if (rows(d)) {
		x = rows(x) ? colmax(x[.,(9,10)]) : (0,0)
		printf("{p 0 6 2}{txt}Doubt: prior shares {res}%s{txt}, " +
			"{res}%s{txt}; largest probability of a wrong report " +
			"{res}%s{txt}, of a wrong sum of the table {res}%s{p_end}\n",
			_igras_show(d[1]),_igras_show(d[2]),_igras_show(x[1]),
			_igras_show(x[2]))
	}
	k = st_numscalar("e(rec_updates)")
	if (k) {
		printf("{p 0 6 2}{txt}Learned from {res}%g{txt} earlier update%s: " +
			"tau {res}%s{txt}, {res}%s{txt}; phi {res}%s{txt}; variance " +
			"{res}%s{txt}|x| + {res}%s{txt}x^2{p_end}\n",k,(k>1 ? "s" : ""),
			_igras_show(st_numscalar("e(rec_tau_row)")),
			_igras_show(st_numscalar("e(rec_tau_col)")),
			_igras_show(st_numscalar("e(rec_phi)")),
			_igras_show(st_numscalar("e(rec_a)")),
			_igras_show(st_numscalar("e(rec_b)")))
	}
}

// Numbers of an option: a matrix, a variable (observations of the sample)
// or the numbers themselves. n: how many (missing = any number of them).
real colvector _igras_vector(string scalar option, real scalar n,
                             string scalar touse)
{
	string scalar spec
	real colvector v
	real scalar k
	spec = strtrim(st_local(option))
	v = J(0,1,.)
	if (st_isname(spec)) {
		k = _st_varindex(spec,st_global("c(varabbrev)")=="on")
		if (rows(st_matrix(spec))) {
			if (min((rows(st_matrix(spec)),cols(st_matrix(spec))))>1) {
				_igras_stop(198,sprintf("%s(): the matrix %s must have one " +
					"row or one column",option,spec))
			}
			v = vec(st_matrix(spec))
			if (_st_varindex(spec)<.) {
				printf("{txt}note: %s is a matrix and a variable; %s() " +
				       "uses the matrix\n",spec,option)
			}
		}
		else if (k<.) {
			if (st_isnumvar(k)) v = st_data(.,k,touse)
		}
	}
	else if (spec!="") v = strtoreal(tokens(spec))'
	if (rows(v)!=(n<. ? n : rows(v)) | !rows(v) | hasmissing(v)) {
		_igras_stop(198,sprintf("%s() must hold %snumbers without missing " +
			"values",option,(n<. ? strofreal(n)+" " : "")))
	}
	return(v)
}

// Standard errors: none = exact, one number for all or one per entry.
real colvector _igras_stated(string scalar option, real scalar n,
                             string scalar touse)
{
	real colvector v
	if (strtrim(st_local(option))=="") return(J(n,1,0))
	v = strtoreal(tokens(st_local(option)))'
	if (rows(v)!=1 | hasmissing(v)) v = _igras_vector(option,.,touse)
	if (rows(v)==1) v = J(n,1,v)
	if (rows(v)!=n) v = _igras_vector(option,n,touse)
	if (any(v:<0)) {
		_igras_stop(198,option + "() must not be negative")
	}
	// Their squares have to be numbers.
	if (any((v:>0) :& ((v:<1e-100) :| (v:>1e100)))) {
		_igras_stop(198,option + "() must be 0 or between 1e-100 and 1e+100")
	}
	return(v)
}

// Limits of the cells: one number or one per cell, row by row.
real matrix _igras_ends(string scalar option, real scalar none,
                        real scalar nr, real scalar nc)
{
	real rowvector v
	v = strtoreal(tokens(st_local(option)))
	if (!cols(v)) v = .
	if (cols(v)==1) v = J(1,nr*nc,v)
	if (cols(v)!=nr*nc) {
		_igras_stop(503,option + "(): use one bound or one per cell in " +
			"row-major order")
	}
	return(colshape(editmissing(v,none),nc))
}

// Bounds that fix the marked cells at x, as options.
string scalar _igras_fixed(real colvector marked, real colvector x)
{
	string colvector t
	real colvector k
	k = selectindex(marked)
	if (!length(k)) return("")
	t = J(rows(marked),1,".")
	t[k] = strtrim(strofreal(x[k],"%24.16e"))
	return(" lowerbound(" + invtokens(t') + ") upperbound(" +
	       invtokens(t') + ")")
}

// Step 1. b: new totals, options: controls of igras_balance.
struct _igras_old scalar _igras_older(real colvector b, real scalar nr,
	real scalar tol, string scalar options, string scalar touse)
{
	struct _igras_old scalar old
	pointer(real matrix) rowvector tables
	string rowvector names, t
	real matrix miss, G, x
	real colvector a, r, sums, k
	real scalar nc, given, rescaled, i, rc
	nc = rows(b)-nr
	old.notes = J(1,0,"")
	old.learned.on = 0
	old.u = old.open = J(nr,nc,0)
	old.prior = J(nr,nc,.)
	if (st_local("ival")!="") {
		old.prior = st_data(.,tokens(st_local("ival")),touse)
	}
	if (rows(old.prior)!=nr | cols(old.prior)!=nc) {
		_igras_stop(503,sprintf("ival() holds %g x %g cells, but the " +
			"totals are those of a %g x %g table",rows(old.prior),
			cols(old.prior),nr,nc))
	}
	old.lo = _igras_ends("lowerbound",-1e300,nr,nc)
	old.hi = _igras_ends("upperbound",1e300,nr,nc)
	if (any(old.lo:>old.hi)) {
		_igras_stop(198,"invalid lowerbound() or upperbound()")
	}
	if (st_local("exactdiagonal")!="") {
		for (i=1; i<=min((nr,nc)); i++) {
			if (old.lo[i,i]>0 | old.hi[i,i]<0) {
				_igras_stop(459,"diagonal bounds must admit zero")
			}
			old.lo[i,i] = 0
			old.hi[i,i] = 0
		}
	}
	if (strtrim(st_local("preestimation"))=="") {
		// Missing cells that are zero in the new table are zero here, too.
		x = colshape(old.prior,1)
		k = selectindex((x:>=.) :& (colshape(old.lo,1):==0) :&
		                (colshape(old.hi,1):==0))
		if (length(k)) x[k] = J(length(k),1,0)
		old.prior = colshape(x,nc)
	}
	miss = old.prior:>=.
	given = st_local("arow")!="" | st_local("acol")!=""
	if (given) {
		a = _igras_vector("arow",nr,touse) \ _igras_vector("acol",nc,touse)
	}
	names = tokens(st_local("history"))
	tables = J(1,cols(names),NULL)
	for (i=1; i<=cols(names); i++) {
		x = st_matrix(names[i])
		if (rows(x)!=nr | cols(x)!=nc | hasmissing(x)) {
			_igras_stop(503,sprintf("history(): %s must be a complete " +
				"%g x %g matrix",names[i],nr,nc))
		}
		tables[i] = &(st_matrix(names[i]))
	}
	old.route = !any(miss) ? "complete" :
		(given & cols(tables) ? "history" : "tmpinvi")
	if (old.route=="tmpinvi") {
		r = given ? a : b
		sums = sum(r[|1 \ nr|]) \ sum(r[|nr+1 \ nr+nc|])
		rescaled = 0
		if (abs(sums[1]-sums[2])>tol*max(1 \ abs(r))) {
			if (given) {
				_igras_stop(459,"arow() and acol() have different sums")
			}
			if (sums[1]*sums[2]<=0) {
				_igras_stop(459,"grand totals of different sign cannot be " +
					"rescaled")
			}
			r = b:*(J(nr,1,(sums[1]+sums[2])/2/sums[1]) \
			        J(nc,1,(sums[1]+sums[2])/2/sums[2]))
			rescaled = 1
		}
		t = st_tempname(2)
		st_matrix(t[1],r[|1 \ nr|])
		st_matrix(t[2],r[|nr+1 \ nr+nc|])
		printf("{txt}Stage 1: TMPinvi seed (before balancing)\n")
		// The bounds belong to the new table; only its zeros hold in the
		// older one, too.
		rc = _stata(st_local("seedcmd") + " brow(" + t[1] + ") bcol(" +
			t[2] + ") " + (given ? st_local("exactdiagonal") +
			_igras_fixed(colshape((old.lo:==0) :& (old.hi:==0),1),
			             J(nr*nc,1,0)) : st_local("constraints")),0,1)
		if (rc) exit(rc)
		if (any(st_matrix("e(replaced)"):!=0)) {
			_igras_stop(459,"iGRAS requires a complete fit without " +
				"replaced cells")
		}
		old.Z = _igras_fit(st_matrix("e(X)"),old.prior)
		stata("matrix " + st_local("first") + " = e(X)")
		st_local("seedline",st_global("e(cmdline)"))
		old.notes = old.notes,"the missing cells were filled in by TMPinvi " +
			"from the " + (given ? "older" : "new") + " totals " +
			(rescaled ? "(rescaled to their mean) " : "") +
			"without an earlier table: no standard errors"
		if (cols(tables)) {
			old.notes = old.notes,"the earlier tables were not used: they " +
				"need arow() and acol()"
		}
		return(old)
	}
	if (strtoreal(st_local("solver"))) {
		_igras_stop(198,"tmpinvi is not used here: remove its options, " +
			"blocks, preestimation() and postestimation()")
	}
	if (st_local("update")!="" & old.route=="complete") {
		_igras_stop(198,"update needs missing cells in ival()")
	}
	if (old.route=="complete") {
		sums = rowsum(old.prior) \ colsum(old.prior)'
		if (given) {
			if (any(abs(a-sums):>1e-6*max(1 \ abs(sums)))) {
				_igras_stop(459,"ival() is complete, but its sums differ " +
					"from arow() and acol()")
			}
		}
		a = sums
		old.Z = old.prior
	}
	if (cols(tables)) {
		G = _igras_update(*tables[cols(tables)],a[|1 \ nr|],
			a[|nr+1 \ nr+nc|],
			_igras_of(colshape(abs(editmissing(old.prior,0)),1),nr),
			options,rc)
		if (rc) {
			_igras_stop(rc,sprintf("the last earlier table cannot be " +
				"updated to the older totals (igras_balance: error %g)",rc))
		}
		if (old.route=="history") {
			_igras_complete(old,miss,G,a[|1 \ nr|],a[|nr+1 \ nr+nc|])
		}
		_igras_learn(old,(tables,&(old.Z)),G,miss,options)
	}
	return(old)
}

// Steps 1 to 4, the standard errors and the result for the options of
// version 2.0. The inputs are the options of igras, read from its macros;
// the results go to the matrices and macros named there.
void _igras_reconcile(string scalar touse)
{
	struct _igras_old scalar old
	struct _igras_total scalar t
	struct _igras_source scalar v, source
	struct _igras_source rowvector parts
	struct _igras_problem scalar problem
	struct _igras_step scalar step
	struct _igras_doubts scalar doubt
	string scalar options
	string rowvector notes, more, r, c, columns
	real matrix L, group
	real colvector b, s, bsub, ssub, lo, hi, fixed, offset, Z, z, net, inner
	real colvector target, plus, minus, bad, y, w, x, off, held, far, miss
	real colvector u, se, cell, line, part, sums, most, small, slack
	real rowvector law, share
	real scalar nr, nc, n, k, tol, level, rc, phi, judged, uncertain
	tol = strtoreal(st_local("grastolerance"))
	level = strtoreal(st_local("level"))/100
	share = _igras_shares()
	options = "tolerance(" + st_local("grastolerance") + ") iterations(" +
		st_local("grasiterations") + ")"
	b = _igras_vector("brow",.,touse)
	nr = rows(b)
	b = b \ _igras_vector("bcol",.,touse)
	n = rows(b)
	nc = n-nr
	s = _igras_stated("serow",nr,touse) \ _igras_stated("secol",nc,touse)
	if ((st_local("bsub")=="")!=(st_local("sub")=="") |
	    (st_local("bsub")=="" & st_local("sesub")!="")) {
		_igras_stop(198,"subtotals need bsub() (values) and sub() (cells)")
	}
	bsub = ssub = J(0,1,.)
	L = J(0,nr*nc,.)
	if (st_local("bsub")!="") {
		bsub = _igras_vector("bsub",.,touse)
		if (any(abs(bsub):>1e200)) {
			_igras_stop(198,"bsub() must be between -1e+200 and 1e+200")
		}
		ssub = _igras_stated("sesub",rows(bsub),touse)
		L = st_matrix(st_local("sub"))
		if (rows(bsub)==1 & cols(L)==1) L = L'
		k = rows(L)==rows(bsub) & cols(L)==nr*nc
		if (k) k = all((L:==0) :| (L:==1)) & all(rowsum(L):>0)
		if (!k) {
			_igras_stop(503,sprintf("sub() must hold 0 and 1, with one row " +
				"per subtotal and one column per cell (%g x %g)",
				rows(bsub),nr*nc))
		}
	}
	k = rows(bsub)
	old = _igras_older(b,nr,tol,options,touse)

	// Step 2.
	lo = colshape(old.lo,1)
	hi = colshape(old.hi,1)
	fixed = lo:==hi
	offset = fixed:*lo
	Z = colshape(old.Z,1)
	z = Z:*!fixed
	net = b - _igras_of(offset,nr)
	notes = J(1,0,"")
	t = _igras_totals(z,net,s,_igras_larger(_igras_larger(abs(b),1),
		_igras_of(abs(offset),nr)),old.learned,st_local("conflict"),tol,nr,
		notes)
	target = b + (t.estimate-net)
	plus = _igras_of(z:>0,nr):>0
	minus = _igras_of(z:<0,nr):>0
	bad = selectindex((plus :& !minus :& (t.estimate:<=0)) :|
	                  (minus :& !plus :& (t.estimate:>=0)))
	if (length(bad)) {
		_igras_stop(459,sprintf("%s cannot reach the total %g with cells of " +
			"one sign",_igras_line(bad[1],nr),target[bad[1]]))
	}
	target = target:*(plus:|minus) + _igras_of(offset,nr):*!(plus:|minus)

	// Step 3.
	y = colshape(_igras_gras(old.Z,target,options+_igras_fixed(fixed,lo),0,
	                         rc),1)
	if (rc) exit(rc)
	st_matrix(st_local("info"),st_matrix("r(info)"))
	st_matrix(st_local("trow"),target[|1 \ nr|])
	st_matrix(st_local("tcol"),target[|nr+1 \ n|])
	y = y:*!fixed

	// Step 4.
	w = abs(y)
	lo = lo:*!fixed
	hi = hi:*!fixed
	_igras_cell_limits(y,lo,hi)
	x = _igras_smaller(_igras_larger(y,lo),hi)
	// Smaller misses of a limit are cut off: 1e-10 of the cell or 1e-14 of the
	// largest cell in its row and in its column, the smaller one.
	most = rowmax(colshape(w,nc)) \ colmax(colshape(w,nc))'
	small = 1e-10*_igras_larger(w,1e-4*_igras_both(most,nr))
	off = abs(y-x)
	v = _igras_covariance(w,t,nr)
	inner = bsub - L*offset
	step.x = x
	step.K = J(rows(y),k,0)
	step.s1 = ssub:*ssub
	step.exact = J(rows(y)+n+k,1,0)
	step.rounds = 0
	more = J(1,0,"")
	if (k | any(off:>small)) {
		phi = old.learned.phi
		if (phi>=.) {
			if (any(ssub) | (any(s) & (k | any(off:>1e4*small)))) {
				_igras_stop(198,"subtotals with standard errors, and " +
					"subtotals or bounds together with uncertain totals, " +
					"need " + (old.learned.on ?
					"a known older cell or one more earlier table" :
					"at least one earlier table in history()") +
					": without it the size of the update errors is unknown")
			}
			phi = 1
		}
		// A cell that exact information determines may miss its limit only as
		// far as GRAS may miss the exact total of its line.
		slack = 10*max((tol,1e-10))*
			_igras_larger(_igras_larger(abs(target),1),most)
		slack = slack:*(s:==0) + 1e300*(s:>0)
		// GRAS misses the totals by its tolerance, which is absolute for sums
		// below 1: with cells far below 1 such a miss is no rounding.
		sums = _igras_of(abs(offset)+w,nr)
		miss = _igras_smaller(1e-6*sums,_igras_larger(1e-15*sums,
			abs(target-_igras_of(offset+y,nr))))
		source = _igras_updated(v,phi*w)
		problem.noise = _igras_independent(v,phi*w,miss)
		problem.lines = v.line+source.line
		problem.L = L
		problem.lo = lo
		problem.hi = hi
		problem.tol = small
		problem.slack = _igras_smaller(1e4*small,_igras_both(slack,nr))
		problem.size = abs(inner) + L*(abs(offset)+w)
		step = _igras_subtotals(problem,y,inner,ssub,st_local("reports"))
		if (step.worst & old.learned.phi<.) {
			more = sprintf("subtotals and updated table disagree more than " +
				"the standard errors allow, most of all for subtotal %g: a " +
				"subtotal or a total may be wrong, standard errors may be " +
				"too small, or the cells have really changed",step.worst)
		}
	}
	x = step.x
	// Cells at a limit, also those that the older table or the update put
	// there.
	held = selectindex(((w:>0) :& ((x:<=lo+1e-6*w) :| (x:>=hi-1e-6*w))) :|
		(colshape(old.open,1) :& (y:==0) :& !fixed))
	if (length(held)) {
		old.notes = old.notes,sprintf("%g cell%s at a limit: no standard " +
			"error there",length(held),(length(held)>1 ? "s are" : " is"))
	}

	// Standard errors.
	se = J(rows(y)+n+k,1,.)
	law = (.,.)
	judged = old.learned.on & length(old.learned.law)
	if (judged) {
		law = old.learned.law:*((any(w) ? mean(select(w,w:>0)) : 0),1)
		parts = _igras_source(1,2+any(old.u))
		parts[1] = _igras_updated(v,law[1]*w+law[2]*w:*w)
		parts[2] = v
		if (any(old.u)) {
			u = colshape(old.u,1)
			parts[3] = _igras_imputation(w,v.P,
				editmissing(w:/abs(z),0):*(u:>0),u,
				old.learned.law[1]*old.learned.size*u +
				old.learned.law[2]*u:*u,nr)
		}
		_igras_sources(parts,L)
	}
	uncertain = any(ssub) & any(share)
	if (uncertain) {
		doubt = _igras_doubtful(problem,y,inner,ssub,share,parts)
		doubt.x = _igras_within(problem,y,doubt.x,doubt.s)
		if (doubt.near) {
			more = more,"doubt: too many subtotals depend on each other to " +
				"add up all patterns of wrong figures, the probabilities are " +
				"approximate"
		}
		far = _igras_which(doubt.report+doubt.table:>.5)
		if (rows(far)) {
			more = more,"doubtful subtotals (report or table wrong with a " +
				"probability above 50%): " + invtokens(strofreal(far'),", ")
		}
	}
	else if (any(share)) {
		more = more,"doubt: there is no subtotal with a standard error, " +
			"nothing was changed"
	}
	if (judged) {
		se = uncertain ? _igras_spread(parts,L,doubt,ssub,x,w,step.exact) :
			_igras_standard(parts,L,step.K,step.s1,step.exact)
		if (length(held)) se[held] = J(length(held),1,.)
	}
	cell = se[|1 \ rows(y)|]
	line = se[|rows(y)+1 \ rows(y)+n|]
	part = k ? se[|rows(y)+n+1 \ rows(se)|] : J(0,1,.)

	// Result.
	x = x + offset
	sums = _igras_of(x,nr)
	r = "r":+strofreal(1..nr)
	c = tokens(st_local("ival"))
	if (!cols(c)) c = "c":+strofreal(1..nc)
	_igras_store("seed",old.Z,r,c)
	_igras_store("fit",colshape(x,nc),r,c)
	_igras_store("se",colshape(cell,nc),r,c)
	group = _igras_interval(x,cell,level)
	// The sign of a cell is known, and so are the bounds of the user. Missing
	// ends stay missing.
	lo = colshape(old.lo,1)
	hi = colshape(old.hi,1)
	lo = _igras_larger(lo,0):*(x:>0) + lo:*(x:<=0)
	hi = _igras_smaller(hi,0):*(x:<0) + hi:*(x:>=0)
	_igras_store("lower",colshape(_igras_larger(group[.,1],lo),nc),r,c)
	_igras_store("upper",colshape(_igras_smaller(group[.,2],hi),nc),r,c)
	columns = tokens("given se_given estimate change se lower upper")
	group = _igras_lines(b,s,sums,line,level)
	_igras_store("rec_rows",group[|1,1 \ nr,7|],r,columns)
	_igras_store("rec_cols",group[|nr+1,1 \ n,7|],c,columns)
	if (k) {
		r = st_matrixrowstripe(st_local("sub"))[.,2]'
		if (cols(r)!=k) r = "r":+strofreal(1..k)
		columns = columns,"weight"
		group = _igras_lines(bsub,ssub,L*x,part,level),
			editmissing((ssub:*ssub):/step.s1,1)
		if (any(share)) {
			columns = columns,"p_report","p_table"
			group = group,(uncertain ? (doubt.report,doubt.table) : J(k,2,0))
		}
		_igras_store("rec_subtotals",group,r,columns)
	}
	if (any(share)) {
		_igras_store("rec_doubt",share,"r1",("report","table"))
	}
	_igras_store("rec_info",(t.g,(old.learned.on ? sqrt(old.learned.tau2') :
		(.,.)),old.learned.phi,law,t.factor,
		(old.learned.on ? old.learned.updates : 0),length(held),step.rounds,
		100*level),"r1",
		tokens("g tau_row tau_col phi a b factor updates held rounds level"))
	st_local("route",old.route)
	notes = old.notes,notes,more
	st_local("notes",cols(notes) ? invtokens(char(34):+notes:+char(34)) : "")
}

// Totals or subtotals: given values, stated errors, estimates, changes in
// stated standard errors, new standard errors and intervals.
real matrix _igras_lines(real colvector given, real colvector s,
	real colvector estimate, real colvector se, real scalar level)
{
	return((given,s,estimate,(estimate-given):/s,se,
	        _igras_interval(estimate,se,level)))
}

// A matrix with names, stored under the name in the macro.
void _igras_store(string scalar macro, real matrix x, string rowvector r,
                  string rowvector c)
{
	st_matrix(st_local(macro),x)
	st_matrixrowstripe(st_local(macro),(J(cols(r),1,""),r'))
	st_matrixcolstripe(st_local(macro),(J(cols(c),1,""),c'))
}

// Turn the current e() into the results of tmpinvi: remove what igras
// added and put back the fitted table, the names and the call. The caller
// holds a copy of the results of igras.
void _igras_strip()
{
	string rowvector s
	string scalar backend
	real scalar i

	backend = st_global("e(seed_cmd)")
	s = "gras_":+tokens("converged iterations seed_error row_error " +
		"col_error error"),"rec_":+tokens("g tau_row tau_col phi a b " +
		"factor updates held rounds level")
	for (i=1; i<=cols(s); i++) st_numscalar("e("+s[i]+")",J(0,0,.))
	if (rows(st_matrix("e(X_first)"))) {
		st_matrix("e(X)",st_matrix("e(X_first)"))
		st_matrixrowstripe("e(X)",st_matrixrowstripe("e(X_first)"))
		st_matrixcolstripe("e(X)",st_matrixcolstripe("e(X_first)"))
	}
	s = tokens("X_seed X_first gras_info gras_brow gras_bcol")
	if (st_global("e(rec_route)")!="") {
		s = s,tokens("se lower upper rec_rows rec_cols rec_subtotals " +
			"rec_info rec_doubt")
	}
	for (i=1; i<=cols(s); i++) st_matrix("e("+s[i]+")",J(0,0,.))
	st_global("e(cmdline)",st_global("e(seed_cmdline)"))
	st_global("e(cmd)",backend)
	st_global("e(estat_cmd)",backend+" estat")
	st_global("e(title)","TMPinv estimation")
	s = tokens("seed_cmd seed_cmdline firststage rec_notes rec_reports " +
		"rec_route")
	for (i=1; i<=cols(s); i++) st_global("e("+s[i]+")","")
}

// estat balance: targets, totals of the seed and of the balanced table and
// the remaining gaps, by row and by column.
void _igras_margins(string scalar rows, string scalar cols,
                    string scalar info)
{
	real matrix X, S, R, C
	real colvector br, bc

	X = st_matrix("e(X)")
	S = st_matrix("e(X_seed)")
	br = vec(st_matrix("e(gras_brow)"))
	bc = vec(st_matrix("e(gras_bcol)"))
	if (rows(br)!=rows(X) | rows(bc)!=cols(X)) {
		_igras_stop(301,"targets of the balancing not found")
	}
	// The gaps are summed with the targets, so that no digits are lost.
	R = br,quadrowsum(S),quadrowsum(X),quadrowsum((X,-br))
	C = bc,quadcolsum(S)',quadcolsum(X)',quadcolsum((X \ -bc'))'
	st_matrix(rows,R)
	st_matrixrowstripe(rows,st_matrixrowstripe("e(X)"))
	st_matrixcolstripe(rows,(J(4,1,""),tokens("target seed balanced gap")'))
	st_matrix(cols,C)
	st_matrixrowstripe(cols,st_matrixcolstripe("e(X)"))
	st_matrixcolstripe(cols,(J(4,1,""),tokens("target seed balanced gap")'))
	st_matrix(info,(max(abs(quadrowsum((S,-br)))),max(abs(R[.,4])),
		max(abs(quadcolsum((S \ -bc')))),max(abs(C[.,4]))))
}

// estat change: differences and ratios of the balanced table and the seed.
void _igras_changes(string scalar change, string scalar ratio,
                    string scalar info)
{
	real matrix X, S, D
	real colvector d, s

	X = st_matrix("e(X)")
	S = st_matrix("e(X_seed)")
	D = X-S
	d = abs(vec(D))
	s = abs(vec(S))
	st_matrix(change,D)
	st_matrix(ratio,X:/S)
	st_matrixrowstripe(change,st_matrixrowstripe("e(X)"))
	st_matrixcolstripe(change,st_matrixcolstripe("e(X)"))
	st_matrixrowstripe(ratio,st_matrixrowstripe("e(X)"))
	st_matrixcolstripe(ratio,st_matrixcolstripe("e(X)"))
	st_matrix(info,(rows(d),sum(s:==0),sum(vec(S):<0),sum(d:!=0),
		sum(sign(vec(X)):!=sign(vec(S))),quadsum(d)/rows(d),max(d),
		(any(s:!=0) ? max(select(d,s:!=0):/select(s,s:!=0)) : .),
		100*quadsum(d)/quadsum(s)))
}
end
