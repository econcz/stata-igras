*! version 2.0.2  27dec2026  I I Bolotov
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
		estimates standard errors (_igras_reconcile below).

		The stage 1 results of tmpinvi stay in e(); the seed, the balanced
		table and the GRAS diagnostics are added as e(X_seed), e(X) and
		e(gras_*), the results of version 2.0 as e(se), e(lower), e(upper)
		and e(rec_*).

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 27 December 2026
	*/
	tempname seed fit info
	// noimpute and ival() always ask for an estimation, even if the margins
	// are missing.
	if replay() & ///
		!ustrregexm(`"`0'"', "b(row|col)[(]|ival[(]|(^|[ ,])noimp") {
		if _by() error 190
		if "`e(cmd)'" != "igras" error 301
		syntax [, REDuced(numlist int max=1) PYthon L2]
		if ("`python'"!="" & "`e(seed_cmd)'"!="tmpinv") | ///
		   ("`l2'"!="" & "`e(seed_cmd)'"!="tmpinvl2") {
			di as err "replay requires the backend used to estimate the seed"
			exit 198
		}
		// The L2 backend loads a saved block on replay. Keep the two
		// whole tables and diagnostics across that change of estimates.
		if "`e(seed_cmd)'"=="none" & "`reduced'"!="" {
			di as err "reduced() requires an imputed seed"
			exit 198
		}
		matrix `seed' = e(X_seed)
		matrix `fit' = e(X)
		matrix `info' = e(gras_info)
		local backend `e(seed_cmd)'
		local cmdline `"`e(cmdline)'"'
		local route `e(rec_route)'
		local reports `e(rec_reports)'
		local notes `"`e(rec_notes)'"'
		foreach s in se lower upper rec_rows rec_cols rec_subtotals rec_info {
			tempname `s'
			capture confirm matrix e(`s')
			if !_rc matrix ``s'' = e(`s')
		}
		if "`reduced'" != "" local options reduced(`reduced')
		if "`backend'"!="none" {
			di as txt "Stage 1: TMPinvi seed (before balancing)"
			`backend', `options'
		}
		_igras_post `seed' `fit' `info' `backend'
		if "`route'"!="" {
			_igras_report `se' `lower' `upper' `rec_rows' `rec_cols'     ///
				`rec_subtotals' `rec_info' `route' `reports' `"`notes'"'
		}
		ereturn local cmdline `"`cmdline'"'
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
end

program define _igras_estimate, eclass
	version 16.0
	gettoken group 0 : 0
	if `group' gettoken index 0 : 0
	tempname seed fit info se lower upper rec_rows rec_cols rec_subtotals ///
		rec_info
	tempvar id es
	tempfile output
	syntax [anything] [if] [in], BROW(string) BCOL(string) [             ///
		GRASTOLerance(string) GRASITERations(integer 1000)                ///
		Get(namelist) DOUBLE UPdate REPLACE FORCE FORmat(string)         ///
		PREestimation(string asis) ILOWERbound(name) IUPPERbound(name)   ///
		POSTestimation(string asis)                                      ///
		LOWERbound(string) UPPERbound(string) EXACTdiagonal               ///
		i(string) j(string) Slackvars(string) Z(name) SYMmetric   ///
		noIMPute AROW(string) ACOL(string) SEROW(string) SECOL(string)   ///
		BSUB(string) SESUB(string) SUB(name) HISTory(namelist)           ///
		REPORTs(string) CONFLict(string) LEVel(cilevel) *]
	if (`"`i'"'!="" & real(`"`i'"')!=1) | (`"`j'"'!="" & real(`"`j'"')!=1) ///
		| "`slackvars'`z'`symmetric'"!="" {
		di as err "iGRAS requires ungrouped equality margins; " ///
			"no Z() or symmetric"
		exit 198
	}
	if "`impute'"!="" & (!inlist(`"`anything'"',"","full") |            ///
		trim(`"`preestimation'`postestimation'`i'`j'`update'"')!="") {
		di as err "noimpute does not accept blocks, i(), j(), update, " ///
			"preestimation() or postestimation()"
		exit 198
	}
	if `"`reports'"'=="" local reports huber
	if `"`conflict'"'=="" local conflict error
	if !inlist(`"`reports'"',"huber","gls") |                          ///
		!inlist(`"`conflict'"',"error","rescale") {
		di as err "reports() must be huber or gls, conflict() must be " ///
			"error or rescale"
		exit 198
	}
	// Without a new option the code of version 1.0 runs.
	local extended = "`conflict'"=="rescale" |                         ///
		`"`arow'`acol'`serow'`secol'`bsub'`sesub'`sub'`history'"'!=""
	// Keep the decimal literal intact: syntax's real option shortens it.
	if `"`grastolerance'"'=="" local grastolerance 1e-10
	confirm number `grastolerance'
	if !inrange(`grasiterations',1,2147483647) | real("`grastolerance'")<=0 ///
		| real("`grastolerance'")>=1 {
		di as err "iGRAS requires positive grasiterations() and " ///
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
				di as err "noimpute requires a complete table; " ///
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
		local solver = "`anything'"!="full" |                          ///
			trim(`"`preestimation'`options'"')!=""
		local prior = cond("`ival'"=="","","ival(`ival')")
		local seedcmd `"tmpinvi `anything' if `es', `prior' `options'"'
		mata: _igras_reconcile("`es'")
		local backend = cond("`route'"=="tmpinvi","`e(cmd)'","none")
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
		tmpinvi `anything' `if' `in', brow(`brow') bcol(`bcol')      ///
			`constraints' `options'
		local backend `e(cmd)'
		matrix `seed' = e(X)
		mata: st_local("bad", strofreal(any(st_matrix("e(replaced)"):!=0)))
		if `bad' {
			di as err "iGRAS requires a complete fit without replaced cells"
			exit 459
		}
		quietly generate byte `es' = e(sample)
		mata: st_replacematrix("`seed'",_igras_fit(st_matrix("`seed'"), ///
			"`copies'"=="" ? J(0,0,.) :                              ///
			st_data(.,tokens("`copies'"),"`es'")))
	}
	if !`extended' {
		igras_balance `seed' if `es', brow(`targetrow') bcol(`targetcol') ///
			tolerance(`grastolerance') iterations(`grasiterations')       ///
			`constraints'
		matrix `fit' = r(X)
		matrix `info' = r(info)
	}
	// Only a successfully balanced table can reach getmata.
	if "`get'"!="" {
		local n : word count `get'
		if `n'>1 & `n'!=colsof(`fit') {
			di as err "get() must be a stub or one name per column"
			exit 198
		}
		if `n'==1 {
			mata: st_local("get", invtokens("`get'" :+                ///
				strofreal(1..cols(st_matrix("`fit'")))))
		}
		if `group'>1 & "`update'`replace'"=="" local update update
		quietly keep if `es'
		tempname solution
		mata: `solution' = st_matrix("`fit'")
		capture noisily getmata (`get')=`solution', `double' `update' ///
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
	_igras_post `seed' `fit' `info' `backend'
	if `extended' {
		_igras_report `se' `lower' `upper' `rec_rows' `rec_cols'         ///
			`rec_subtotals' `rec_info' `route' `reports' `"`notes'"'
	}
	ereturn local cmdline `"igras `0'"'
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
	ereturn local cmd igras
	ereturn local title Imputation-Initialized Generalized RAS
	local stage = cond("`backend'"=="none","","Stage 2: ")
	if "`backend'"!="none" di
	di as txt "`stage'GRAS converged in " as res e(gras_iterations) ///
		as txt " sweeps; max scaled margin error "                   ///
		as res e(gras_seed_error)                                      ///
		as txt " -> " as res e(gras_error)
	di as txt "Final max absolute errors: rows " as res e(gras_row_error) ///
		as txt ", columns " as res e(gras_col_error)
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
	args se lower upper rows cols subtotals info route reports notes
	local j 0
	foreach s in g tau_row tau_col phi a b factor updates held rounds level {
		local ++j
		ereturn scalar rec_`s' = el(`info',1,`j')
	}
	foreach s in rows cols subtotals info {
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
// given totals, grow*grow': covariance of the growth of the totals.
struct _igras_total {
	real colvector estimate, S
	real matrix gain, grow
	real scalar g, factor
}

// An independent source of error of the balanced table. kind 1: update of
// the table (o: variances of its cells), 2: new totals and their growth, 3:
// completion of the older table (o: variances of its missing cells, u:
// their weights, D: new over older size). cell, line, group: variances of
// the cells, totals and subtotals, size: of the cells before their errors
// cancel. V: covariances of cells and subtotals, G: of the subtotals. The
// other matrices belong to the products in _igras_times().
struct _igras_source {
	real scalar kind, nr
	real colvector w, o, u, D, size, cell, line, group
	real matrix P, J, rest, R, Q, V, G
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

// tables: earlier tables, oldest first, then the older table A itself. G
// is the update of the last earlier table to the totals of A.
void _igras_learn(struct _igras_old scalar old,
                  pointer(real matrix) rowvector tables, real matrix G,
                  real matrix miss, string scalar options)
{
	struct _igras_learned scalar l
	real matrix A, O, known, d, e, g, x
	real scalar n, k, rc
	n = length(tables)
	A = *tables[n]
	O = *tables[n-1]
	known = (!miss) :& (G:!=0)
	l.on = 1
	l.size = any(G) ? mean(select(colshape(abs(G),1),colshape(G,1):!=0)) : 0
	l.phi = sum(known:*(A-G):*(A-G))/sum(known:*abs(G))
	// Errors below 0.01% of a mean cell: a smaller phi would make step 4
	// almost singular, so that rounding decides.
	if (l.phi>=. | l.phi<1e-8*l.size) {
		l.phi = 1e-8*l.size
		old.notes = old.notes,"the last earlier table predicts the older " +
			"table without error: phi was set to its lower limit"
	}
	d = _igras_errors(G,A,miss)
	l.updates = rows(d)>0
	for (k=n-2; k>=max((1,n-3)); k--) {
		x = *tables[k+1]
		g = _igras_update(*tables[k],rowsum(x),colsum(x)',
			_igras_of(colshape(abs(x),1),rows(x)),options,rc)
		if (rc) {
			old.notes = old.notes,sprintf("earlier table %g could not be " +
				"updated to the next one and was left out",k)
			continue
		}
		e = _igras_errors(g,x,J(rows(x),cols(x),0))
		d = d \ e
		l.updates = l.updates + (rows(e)>0)
	}
	if (rows(d)) l.law = _igras_law(d)
	if (l.updates>0 & l.updates<3) {
		old.notes = old.notes,sprintf("standard errors rest on %g earlier " +
			"update%s instead of 3",l.updates,(l.updates>1 ? "s" : ""))
	}
	if (!length(l.law)) {
		old.notes = old.notes,"no earlier update can be judged: no " +
			"standard errors"
	}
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
	real scalar n, i, ratio, gap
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
	t.grow = J(n,n,0)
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
	close = I(n) - (t.S:*N:*((v:>0):/(v+(v:==0)))')*N'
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
		C = t.grow*t.grow' + l.phi*H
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
		own = selectindex(diagonal(S):<=diagonal(C))
		if (length(own)) t.gain[own,.] = (I(n)-S*M)[own,.]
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

// M without its entries up to 1e-10 of size, which are rounding noise.
real matrix _igras_trim(real matrix M, real matrix size)
{
	return(M:*(abs(M):>1e-10*size))
}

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
	// A share below 1e-10 adds less than 1e-10 of the variance of a total.
	gain = _igras_trim(t.gain,1)
	p.J = p.P*gain
	p.rest = _igras_trim(I(rows(gain))-gain,1)
	grow = _igras_trim(p.rest*t.grow,abs(p.rest)*abs(t.grow))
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

// Point nearest to x0 with lo <= x <= hi in the metric of the covariance
// matrix after the subtotals (gain K, covariances VL): dual active-set
// method of Goldfarb and Idnani (1983). The solution is unique. cell:
// variances of the cells; a cell without variance cannot move.
real colvector _igras_limited(real colvector x0, real colvector lo,
	real colvector hi, real colvector tol,
	struct _igras_source rowvector parts, real colvector cell,
	real matrix K, real matrix VL)
{
	string scalar none
	real matrix A, V
	real colvector x, held, side, nu, over, a, r, z, at, keep
	real scalar k, p, s, own, full, step, i, j
	none = "no table meets the exact totals, exact subtotals and bounds"
	x = x0
	held = side = nu = J(0,1,.)
	A = J(rows(x),0,.)
	for (k=1; k<=20*rows(x)+100; k++) {
		over = _igras_larger(lo-x,x-hi) - tol
		if (rows(held)) over[held] = J(rows(held),1,-1e300)
		p = selectindex(over:==max(over))[1]
		if (over[p]<=0) {
			if (!rows(held)) return(_igras_smaller(_igras_larger(x,lo),hi))
			at = (side:>0):*lo[held] + (side:<0):*hi[held]
			V = _igras_root(side:*A[held,.],1e-14)
			x = x0 + A*V*(V'*(side:*(at-x0[held])))
			x = _igras_smaller(_igras_larger(x,lo),hi)
			x[held] = at
			return(x)
		}
		// Covariances of cell p with all cells.
		z = J(rows(x),1,0)
		z[p] = 1
		a = J(rows(x),1,0)
		for (i=1; i<=length(parts); i++) a = a + _igras_times(parts[i],z)
		a = a:*(cell:>0)
		if (cols(K)) a = a - K*VL[p,.]'
		s = lo[p]>x[p] ? 1 : -1
		a = s*a
		own = 0
		while (1) {
			z = a
			if (rows(held)) {
				V = _igras_root(side:*A[held,.],1e-14)
				r = V*(V'*(side:*a[held]))
				r = r:*(abs(r):>1e-12*(abs(V)*(abs(V)'*abs(a[held]))))
				z = a - A*r
			}
			full = .
			if (cell[p]>0 & s*z[p]>1e-10*cell[p]) {
				full = (s>0 ? lo[p]-x[p] : x[p]-hi[p])/(s*z[p])
			}
			step = full
			j = 0
			for (i=1; i<=rows(held); i++) {
				if (r[i]<=0) continue
				if (nu[i]/r[i]<step) {
					step = nu[i]/r[i]
					j = i
				}
			}
			if (step>=.) {
				// Exact information determines this cell: it can only miss
				// its limit by rounding.
				if (over[p]>1e4*tol[p]) _igras_stop(459,none)
				a = tol
				a[p] = 1e300
				return(_igras_limited(x0,lo,hi,a,parts,cell,K,VL))
			}
			if (full<.) x = x + step*z
			if (rows(held)) nu = nu - step*r
			own = own + step
			if (!j) break
			if (rows(held)==1) {
				held = side = nu = J(0,1,.)
				A = J(rows(x),0,.)
				continue
			}
			keep = selectindex((1::rows(held)):!=j)
			held = held[keep]
			side = side[keep]
			nu = nu[keep]
			A = A[.,keep]
		}
		held = held \ p
		side = side \ s
		nu = nu \ own
		A = A,a
	}
	_igras_stop(459,none)
}

// Exact subtotals that the table x misses. y: balanced table.
real colvector _igras_missed(real colvector x, real matrix L,
	real colvector b, real colvector s, real colvector y)
{
	return((s:==0) :&
		(abs(b-L*x):>1e-6*_igras_larger(abs(b),L*abs(y))))
}

// Table for subtotals with the variances s1 and their gain K. Subtotals that
// are far pull it up (far 1) or down (-1) with the constant force 1.345/s
// instead. cell, group: variances of the cells and subtotals. Exact
// information determines those without variance: they cannot move and cannot
// move the table.
real colvector _igras_pulled(real colvector y,
	struct _igras_source rowvector parts, real matrix L, real colvector b,
	real colvector s, real colvector lo, real colvector hi,
	real colvector cell, real colvector group, real colvector s1,
	real colvector far, real matrix K)
{
	real matrix VL, G, V
	real colvector tol, near, pull, x
	tol = 1e-10*_igras_larger(abs(y),1e-4*max(abs(y)))
	near = selectindex((group:>0) :& (far:==0))
	pull = selectindex((group:>0) :& (far:!=0))
	G = parts[1].G + parts[2].G
	VL = parts[1].V + parts[2].V
	if (rows(b)) VL = VL:*(cell:>0)
	K = J(rows(y),rows(b),0)
	if (length(near)) {
		// Not _igras_pinv(): this product keeps its digits if some subtotals
		// almost determine each other.
		V = _igras_root(G[near,near]+diag(s1[near]),1e-12)
		K[.,near] = VL[.,near]*V*V'
	}
	x = y
	if (length(pull)) x = x + VL[.,pull]*(1.345*far[pull]:/s[pull])
	if (rows(b)) x = x + K*(b-L*x)
	if (any(_igras_missed(x,L,b,s,y))) {
		_igras_stop(459,sprintf("exact subtotal %g contradicts the totals " +
			"or the other exact subtotals",
			selectindex(_igras_missed(x,L,b,s,y))[1]))
	}
	if (any((x:<lo-tol) :| (x:>hi+tol))) {
		x = _igras_limited(x,lo,hi,tol,parts,cell,K,VL)
		if (any(_igras_missed(x,L,b,s,y))) {
			_igras_stop(459,"no table meets the exact totals, exact " +
				"subtotals and bounds")
		}
	}
	return(_igras_smaller(_igras_larger(x,lo),hi))
}

// Move the balanced table y to the subtotals b (standard errors s, cells L)
// and into its limits. parts: sources of error (update, totals). K: gain,
// s1: variances of the subtotals. exact: cells, totals and subtotals that
// exact information determines, one below the other.
real colvector _igras_subtotals(real colvector y,
	struct _igras_source rowvector parts, real matrix L, real colvector b,
	real colvector s, real colvector lo, real colvector hi,
	string scalar reports, real matrix K, real colvector s1,
	real scalar rounds, real colvector exact)
{
	real colvector cell, group, x, r, none, far, edge, enter, wrong, back
	real scalar fewest, tries
	_igras_sources(parts,L)
	cell = parts[1].cell + parts[2].cell
	group = parts[1].group + parts[2].group
	exact = (cell \ (parts[1].line+parts[2].line) \ group):==0
	none = J(rows(b),1,0)
	s1 = s:*s
	x = _igras_pulled(y,parts,L,b,s,lo,hi,cell,group,s1,none,K)
	rounds = 1
	if (reports=="gls" | !any(s)) return(x)
	// A subtotal further than 1.345 standard errors from the table is far.
	// The right ones are found by exchange: all wrong ones at once as long as
	// their number falls (with three more tries), otherwise only the last
	// one, which always ends. At the edge a subtotal counts as far first.
	edge = 1.345*s
	enter = edge*(1-1e-9)
	far = none
	fewest = .
	tries = 0
	while (1) {
		r = b - L*x
		wrong = selectindex(((far:==0) :& (s:>0) :& (abs(r):>enter)) :|
			((far:!=0) :& (far:*r:<edge*(1-1e-9))))
		if (!length(wrong)) break
		if (rounds==1000) {
			_igras_stop(430,"the weights of the subtotals did not settle")
		}
		if (length(wrong)<fewest) {
			fewest = length(wrong)
			tries = 3
		}
		else if (tries>0) tries = tries - 1
		else wrong = wrong[length(wrong)]
		back = select(wrong,far[wrong]:!=0)
		far[wrong] = sign(r[wrong])
		if (length(back)) {
			far[back] = J(length(back),1,0)
			enter[back] = edge[back]*(1+1e-9)
		}
		x = _igras_pulled(y,parts,L,b,s,lo,hi,cell,group,s1,far,K)
		rounds++
	}
	if (any(far)) {
		// Their variances give the same table and the standard errors.
		s1 = _igras_larger(s1,s:*abs(r)/1.345)
		x = _igras_pulled(y,parts,L,b,s,lo,hi,cell,group,s1,none,K)
	}
	return(x)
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
// other. K: gain of the subtotals, s1: their variances in the last round.
// exact: what exact information determines, it has no error.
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
	_igras_sources(parts,L)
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
	z = invnormal((1+level)/2)
	return((x-z*se,x+z*se))
}

// ---- Inputs, order of the steps and result -------------------------------

string scalar _igras_show(real scalar x)
{
	return(strtrim(sprintf("%9.3g",x)))
}

// What was done to the older table, the totals and the subtotals.
void _igras_summary()
{
	real matrix x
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
	struct _igras_source scalar v
	struct _igras_source rowvector parts
	string scalar options
	string rowvector notes, r, c, columns
	real matrix L, K, group
	real colvector b, s, bsub, ssub, lo, hi, fixed, offset, Z, z, net
	real colvector target, plus, minus, bad, y, w, x, off, held, s1, exact
	real colvector u, se, cell, line, part, sums
	real rowvector law
	real scalar nr, nc, n, k, tol, level, rounds, rc
	tol = strtoreal(st_local("grastolerance"))
	level = strtoreal(st_local("level"))/100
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
	y = y:*!fixed

	// Step 4.
	w = abs(y)
	lo = lo:*!fixed
	hi = hi:*!fixed
	_igras_cell_limits(y,lo,hi)
	x = _igras_smaller(_igras_larger(y,lo),hi)
	off = abs(y-x):/_igras_larger(w,max((1e-4*max(w),1e-300)))
	v = _igras_covariance(w,t,nr)
	K = J(rows(y),k,0)
	s1 = ssub:*ssub
	exact = J(rows(y)+n+k,1,0)
	rounds = 0
	if (k | any(off:>1e-10)) {
		if (!old.learned.on & (any(ssub) |
			(any(s) & (k | any(off:>1e-6))))) {
			_igras_stop(198,"subtotals with standard errors, and subtotals " +
				"or bounds together with uncertain totals, need at least " +
				"one earlier table in history(): without it the size of " +
				"the update errors is unknown")
		}
		parts = _igras_source(1,2)
		parts[1] = _igras_updated(v,(old.learned.on ? old.learned.phi : 1)*w)
		parts[2] = v
		x = _igras_subtotals(y,parts,L,bsub-L*offset,ssub,lo,hi,
			st_local("reports"),K,s1,rounds,exact)
	}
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
	if (old.learned.on & length(old.learned.law)) {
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
		se = _igras_standard(parts,L,K,s1,exact)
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
	_igras_store("lower",colshape(group[.,1],nc),r,c)
	_igras_store("upper",colshape(group[.,2],nc),r,c)
	columns = tokens("given se_given estimate change se lower upper")
	group = _igras_lines(b,s,sums,line,level)
	_igras_store("rec_rows",group[|1,1 \ nr,7|],r,columns)
	_igras_store("rec_cols",group[|nr+1,1 \ n,7|],c,columns)
	if (k) {
		r = st_matrixrowstripe(st_local("sub"))[.,2]'
		if (cols(r)!=k) r = "r":+strofreal(1..k)
		_igras_store("rec_subtotals",(_igras_lines(bsub,ssub,L*x,part,level),
			editmissing((ssub:*ssub):/s1,1)),r,(columns,"weight"))
	}
	_igras_store("rec_info",(t.g,(old.learned.on ? sqrt(old.learned.tau2') :
		(.,.)),old.learned.phi,law,t.factor,
		(old.learned.on ? old.learned.updates : 0),length(held),rounds,
		100*level),"r1",
		tokens("g tau_row tau_col phi a b factor updates held rounds level"))
	st_local("route",old.route)
	notes = old.notes,notes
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
end
