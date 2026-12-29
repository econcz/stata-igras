* CERTIFICATION FILE for igras 2.3.0
* Run in an empty session and a scratch directory with igras,
* igras_checks.dta and stock tmpinvi on the adopath.
version 16.0
clear
set more off
display c(stata_version)
which igras
which igras_balance
which tmpinvi
which tmpinv
which tmpinvl2
matrix A1 = (4,-1,3 \ 1,-5,-2)
matrix rownames A1 = first second
matrix colnames A1 = a b c
matrix B1 = (8,-.25,6 \ .5,-5,-4)
matrix A2 = (4,-1,3 \ 1,5,-2)
matrix B2 = (8,-.25,6 \ .5,5,-4)
matrix A3 = (1,0,2 \ 3,4,0)
matrix B3 = (2,0,2 \ 3,12,0)
matrix A4 = A1'
matrix B4 = B1'
forvalues i=1/4 {
	matrix br = B`i'*J(colsof(B`i'),1,1)
	matrix bc = J(1,rowsof(B`i'),1)*B`i'
	matrix original = A`i'
	igras_balance A`i', brow(br) bcol(bc) tol(1e-12)
	matrix H = r(X)
	local rn : rowfullnames H
	local cn : colfullnames H
	local rows : rowfullnames original
	local cols : colfullnames original
	assert "`rn'"=="`rows'" & "`cn'"=="`cols'"
	matrix D = H - B`i'
	matrix R = H*J(colsof(H),1,1)-br
	matrix C = J(1,rowsof(H),1)*H-bc
	scalar cell = 0
	scalar gap = 0
	* the tolerance is relative to the largest of 1, the target and the cells
	forvalues j=1/`=rowsof(D)' {
		scalar size = max(1,abs(br[`j',1]))
		forvalues k=1/`=colsof(D)' {
			scalar size = max(size,abs(H[`j',`k']))
			scalar cell = max(cell,abs(D[`j',`k']))
		}
		assert abs(R[`j',1])<=1e-12*size
		scalar gap = max(gap,abs(R[`j',1]))
	}
	forvalues k=1/`=colsof(D)' {
		scalar size = max(1,abs(bc[1,`k']))
		forvalues j=1/`=rowsof(D)' {
			scalar size = max(size,abs(H[`j',`k']))
		}
		assert abs(C[1,`k'])<=1e-12*size
		scalar gap = max(gap,abs(C[1,`k']))
	}
	display "FIXTURE `i' " %23.16e cell " " %23.16e gap " " %23.16e          ///
		r(error) " " r(iterations)
	assert cell<2e-11 & r(error)<=1e-12 & mreldif(A`i',original)==0
}
matrix tiny = (1e-14)
matrix zero = (0)
capture igras_balance tiny, brow(zero) bcol(zero)
assert _rc==459
igras_balance zero, brow(tiny) bcol(tiny)
assert r(iterations)==0
matrix br = (13.75\-8.5)
matrix bc = (8.5,-5.25,2)
igras_balance B1, brow(br) bcol(bc)
assert r(iterations)==0 & r(seed_error)==0
capture igras_balance A1, brow(br) bcol(bc) iter(1)
assert _rc==430
capture igras_balance A1, brow(br) bcol(bc) upper(7)
assert _rc==459
capture igras_balance A1, brow(br) bcol(bc) tol(0)
assert _rc==198
capture igras_balance A1, brow(br) bcol(bc) iter(0)
assert _rc==198
matrix bad = (8.5,-5,2)
capture igras_balance A1, brow(br) bcol(bad)
assert _rc==459
matrix bad = (8.5,.,2)
capture igras_balance A1, brow(br) bcol(bad)
assert _rc==504
matrix bad = (1,2)
capture igras_balance A1, brow(br) bcol(bad)
assert _rc==503
matrix bad = A1
matrix bad[1,1] = .
capture igras_balance bad, brow(br) bcol(bc)
assert _rc==504
matrix A = (1e200,-1e-200)
matrix bc = (1,-1)
igras_balance A, brow(zero) bcol(bc)
assert r(error)<1e-12
matrix br = (4\15)
matrix bc = (5,12,2)
igras_balance A3, brow(br) bcol(bc) lower(. . . . 12 .)                      ///
	upper(. . . . 12 .) tol(1e-12)
assert el(r(X),2,2)==12 & mreldif(r(X),B3)<1e-11

* Cancellation: small cells, transposition, and subtraction of fixed cells.
foreach L in 36028797018963968 1.6069380442589903e60 {
	matrix A = (`L',5,-`L' \ -`L',-5,`L')
	matrix br = (8\-8)
	matrix bc = (0,0,0)
	local b `L' . -`L' -`L' . `L'
	igras_balance A, brow(br) bcol(bc) lower(`b') upper(`b')
	assert r(iterations)==1 & r(seed_error)==.375 & r(error)<=1e-12
	assert abs(el(r(X),1,2)-8)<1e-13 & abs(el(r(X),2,2)+8)<1e-13
	matrix A = (`L',1,-`L',-.5 \ -`L',-1,`L',.5)
	matrix br = (-.5\.5)
	matrix bc = (0,0,0,0)
	local b `L' . -`L' . -`L' . `L' .
	igras_balance A, brow(br) bcol(bc) lower(`b') upper(`b')
	assert r(iterations)==1 & r(seed_error)==1
	assert abs(el(r(X),1,2)-.5)<1e-14 & abs(el(r(X),1,4)+1)<1e-14
	matrix A = (`L',1,-`L' \ -`L',-1,`L')'
	matrix br = (0\0\0)
	matrix bc = (1,-1)
	igras_balance A, brow(br) bcol(bc)
	assert r(iterations)==0 & r(error)==0
	matrix br = (`L')
	matrix A = (`L',1,-1)
	igras_balance A, brow(br) bcol(A) lower(`L' 1 .) upper(`L' 1 .)
	assert r(iterations)==0 & r(error)==0
	matrix A = (`L',1)
	igras_balance A, brow(br) bcol(A)
	assert r(row_error)==1 & r(error)==1/`L'
}
matrix br = (2^55)
matrix A = (2^55,1)
capture igras_balance A, brow(br) bcol(A) tol(1e-18)
assert _rc==459

* The zero column must not undo an exact row solution or create a cycle.
matrix A = (150000 \ -150000)
matrix br = (300000 \ -300000)
matrix bc = (0)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(iterations)==1 & r(error)==0 & mreldif(r(X),br)==0
matrix A = (524288 \ -524288)
matrix br = (1048575.9999999999 \ -1048575.9999999999)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(iterations)==1 & r(error)==0 & mreldif(r(X),br)==0

* The positive mass and a naive partial sum both exceed double range.
local v 6.7413492557336847e307
matrix br = (`v')
matrix half = (br[1,1]/2)
foreach row in "`v',`v',`v',-`v',-`v'" "-`v',-`v',`v',`v',`v'" {
	matrix A = (`row')
	igras_balance A, brow(br) bcol(A)
	assert r(iterations)==0 & r(error)==0
	matrix bc = A/2
	igras_balance A, brow(half) bcol(bc) iter(1)
	assert r(iterations)==1 & r(error)==0 & mreldif(r(X),bc)==0
}
* A finite answer can require a multiplier of 2^1025.
local tiny 1.1125369292536007e-308
matrix A = J(2,2,`tiny')
matrix br = (8,8)
matrix expected = J(2,2,4)
igras_balance A, brow(br) bcol(br) iter(1)
assert r(error)==0 & mreldif(r(X),expected)==0
matrix A = J(2,2,-4)
matrix br = (-2*`tiny',-2*`tiny')
igras_balance A, brow(br) bcol(br) iter(1)
assert r(error)==0 & el(r(X),1,1)==-`tiny' & el(r(X),2,2)==-`tiny'
* A redundant 1/4 multiplier would erase the smallest positive cell.
scalar sub = `tiny'/2251799813685248
matrix A = (4,sub,-sub,0 \ 0,0,0,1 \ 0,0,0,2)
matrix br = (1,2,3)
matrix bc = (1,sub,-sub,5)
igras_balance A, brow(br) bcol(bc) iter(1)
assert sub>0 & r(error)==0 & el(r(X),1,2)==sub & el(r(X),1,3)==-sub

* Shared zero margin, transpose and a cycle with no singleton edges.
matrix A = (300000,-1200000 \ -600000,0)
matrix br = (0,-600000)
matrix expected = (600000,-600000 \ -600000,0)
* Below the spacing of the cells only the exact table passes.
igras_balance A, brow(br) bcol(br) tol(1e-17) iter(1)
assert r(iterations)==1 & r(error)==0 & mreldif(r(X),expected)==0
igras_balance A, brow(br) bcol(br)
assert mreldif(r(X),expected)<=1e-9
matrix A = A'
igras_balance A, brow(br) bcol(br) tol(1e-17)
assert r(error)==0 & mreldif(r(X),expected)==0

* The tolerance is relative to the free cells of a margin, at any scale.
matrix U = (.5,-.5 \ .5,14)
matrix expected = (1,-1 \ 1,7)
foreach s in 1 2097152 33554432 -2097152 {
	matrix A = `s'*U
	matrix br = (0,8*`s')
	matrix bc = (2*`s',6*`s')
	igras_balance A, brow(br) bcol(bc)
	matrix X = r(X)/`s'
	assert mreldif(X,expected)<=1e-9 & r(error)<=1e-10
	if `s'==1 local sweeps = r(iterations)
	assert r(iterations)==`sweeps'
	if `s'==2097152 matrix X21 = X
	if `s'==33554432 assert mreldif(X,X21)==0
}
* Fixed cells are constants and do not loosen the test.
matrix A = (1099511627776,5,-1099511627776)
matrix br = (8)
matrix bc = (1099511627776,8,-1099511627776)
igras_balance A, brow(br) bcol(bc) lower(1099511627776 . -1099511627776)     ///
	upper(1099511627776 . -1099511627776)
assert r(iterations)==1 & r(seed_error)==.375 & el(r(X),1,2)==8
matrix A = (74954.5,74954.5,-599636 \ 74954,74954,-599632)
matrix br = (0,0)
matrix bc = (299817,299817,-599634)
matrix expected = (149909,149909,-299818 \ 149908,149908,-299816)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(error)==0 & mreldif(r(X),expected)==0
foreach sign in 1 -1 {
	scalar s = `sign'*sub
	matrix A = (4*`sign',s \ s,0)
	matrix br = (2*s,s)
	igras_balance A, brow(br) bcol(br) iter(1)
	assert el(r(X),1,1)==s & el(r(X),1,2)==s & el(r(X),2,1)==s
}
matrix A = (4,sub,-sub \ 0,-sub,sub)
matrix br = (1,0)
matrix bc = (1,0,0)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(error)==0 & el(r(X),1,2)==sub & el(r(X),2,2)==-sub

* The exact gap exceeds 2^-33 by just 2^-87; the reported gap rounds down.
matrix A = (2^(-33)+2^(-33)/4503599627370496)
matrix b = (3*2^(-33)/4503599627370496/4)
local tol 1.1641532182693481e-10
igras_balance A, brow(b) bcol(b) tol(`tol')
assert r(seed_error)==2^(-33) & r(iterations)==1 & r(error)==0
capture igras_balance A, brow(A) bcol(b) tol(`tol')
assert _rc==459
local bound 1.1641532182693484e-10
capture igras_balance A, brow(b) bcol(b) tol(`tol') lower(`bound')           ///
	upper(`bound')
assert _rc==459
* A rounded product can also hide a strict violation: 5 * double(.3) < 1.5.
matrix A = (-3.5)
matrix b = (-5)
igras_balance A, brow(b) bcol(b) tol(.3)
assert r(iterations)==1 & r(seed_error)==.3
matrix A = (5.5)
matrix b = (5)
igras_balance A, brow(b) bcol(b) tol(.1)
assert r(iterations)==0
* Nonunit scale, below-one cutoff: an exact tie and a quarter-ULP excess.
matrix br = (19\-19)
matrix bc = (0,0,0)
matrix A = (19,19/34359738368,0 \ -19,-19/34359738368,0)
igras_balance A, brow(br) bcol(bc) tol(2.9103830456733704e-11)
assert r(iterations)==0
matrix A[1,3] = 1/34359738368/1125899906842624
matrix A[2,3] = -A[1,3]
igras_balance A, brow(br) bcol(bc) tol(2.9103830456733704e-11)
assert r(iterations)==1 & r(seed_error)==1/34359738368
* Exact equality must pass without rounding the option or taking a sweep.
matrix A = (65.000000000000924\-65.000000000000924)
matrix br = (65\-65)
matrix bc = (0)
igras_balance A, brow(br) bcol(bc) tol(1.4210854715202004e-14)
assert r(iterations)==0

* A failed new estimation must not leave the old result or current stock fit.
clear
set obs 2
generate double p1 = 1
generate double p2 = 1
matrix b = (4,4)
foreach engine in l2 python {
	local opts `engine' brow(b) bcol(b) ival(p1 p2) r(1) alpha(1)
	quietly igras full, `opts'
	assert abs(el(e(X),1,1)-2)<1e-12
	capture igras full, `opts' grasiterations(0)
	assert _rc==198
	local stored : e(matrices)
	assert "`e(cmd)'`stored'"==""
	capture igras full, `opts' get(a b c)
	assert _rc==198
	local stored : e(matrices)
	assert "`e(cmd)'`stored'"==""
	capture confirm variable a
	assert _rc==111
	quietly igras full, `opts' grastol(.09999999999999)
	assert e(gras_iterations)>0 & abs(el(e(X),1,1)-2)<1e-12
}

* Analytic full fit: two unknowns with opposite signs, all-negative column.
clear
set obs 2
generate double p1 = cond(_n==1,2.59,.)
generate double p2 = cond(_n==1,-2.53,-4.91)
generate double p3 = cond(_n==1,3.59,.)
matrix br = (8.9\-6.2)
matrix bc = (5.4,-6,3.3)
matrix expected_seed = (4,-1.21,5\1.1,-5,-2)
matrix expected = (4.4,-1,5.5\1,-5,-2.2)
foreach engine in l2 python {
	local opts `engine' brow(br) bcol(bc) ival(p1 p2 p3) r(1) alpha(1)
	quietly tmpinvi full, `opts'
	matrix S = e(X)
	igras_balance S, brow(br) bcol(bc) tolerance(1e-12)
	matrix H = r(X)
	quietly igras full, `opts' grastolerance(1e-12) grasiterations(1000)     ///
		get(y`engine') double
	assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
	mkmat y`engine'1 y`engine'2 y`engine'3, matrix(Y)
	assert mreldif(Y,e(X))==0 & e(gras_error)<=1e-12 & e(gras_iterations)>0
	matrix D = Y - expected
	matrix E = S - expected_seed
	matrix R = Y*J(3,1,1)-br
	matrix C = J(1,2,1)*Y-bc
	scalar seederr = 0
	scalar cell = 0
	forvalues j=1/2 {
		assert abs(R[`j',1])<=1e-12*abs(br[`j',1])
		forvalues k=1/3 {
			assert abs(C[1,`k'])<=1e-12*abs(bc[1,`k'])
			scalar seederr = max(seederr,abs(E[`j',`k']))
			scalar cell = max(cell,abs(D[`j',`k']))
		}
	}
	assert seederr<1e-10 & cell<1e-10
	display "ANALYTIC `engine' " %15.8e seederr " " %15.8e cell " " %15.8e   ///
		e(gras_error)
}
clear
set obs 5
generate double rv = cond(_n==2,6.6,-6.2)
generate double p1 = cond(_n==2,4,1)
generate double p2 = cond(_n==2,-1,-5)
generate double p3 = cond(_n==2,3,.)
matrix bc = (5.4,-6.1,1.1)
foreach engine in l2 python {
	foreach model in "full" "3 3" {
		local spec `model' if _n!=3 in 2/4, brow(rv) bcol(bc)                ///
			ival(p1 p2 p3) `engine'
		quietly tmpinvi `spec'
		matrix S = e(X)
		scalar residual = e(check_residual)
		igras_balance S if _n!=3 in 2/4, brow(rv) bcol(bc) tol(1e-12)
		matrix H = r(X)
		quietly igras `spec' grastol(1e-12) get(p1 p2 p3) update double
		assert mreldif(S,e(X_seed))<1e-11 & mreldif(H,e(X))<1e-11
		assert e(gras_iterations)>0 & e(gras_converged)==1 &                 ///
			e(gras_error)<=1e-12
		assert e(check_residual)==residual & e(sample)==inlist(_n,2,4)
		assert p3==3 & p1==4 in 2
		assert abs(p3-el(H,2,3))<1e-10 in 4
		assert missing(p3) if !e(sample)
		quietly igras
		if "`model'"!="full" quietly igras, reduced(1)
		assert mreldif(H,e(X))<1e-11 & mreldif(S,e(X_seed))<1e-11
		assert "`e(cmd)'"=="igras" & e(gras_error)<=1e-12
		assert e(sample)==inlist(_n,2,4)
		quietly replace p3=. in 4
		display "INTEGRATION `engine' `model' passed"
	}
	quietly replace p3=-2 in 4
	quietly igras `spec' get(g`engine') double
	mkmat g`engine'1 g`engine'2 g`engine'3 if e(sample), matrix(G)
	assert mreldif(G,e(X))<1e-14
	capture igras `spec' grasiterations(1) get(fail)
	assert _rc==430
	capture confirm variable fail1
	assert _rc==111
	quietly replace p3=. in 4
}
clear
set obs 4
generate double t = 1
generate byte group = ceil(_n/2)
matrix d = (1\1\1\1)
matrix c = (1.5\1\.75\.75)
generate double prior = cond(_n==1,.,.4)
forvalues j=2/4 {
	generate double prior`j' = .
}
scalar lo = ".25 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"
scalar hi = ".25 . . . . . . . . . . . . . . ."
foreach engine in l2 python {
	quietly igras full, `engine' brow(d) bcol(c) ival(prior*) ilower(lo)     ///
		iupper(hi)
	assert el(e(X),1,1)==.25 & e(gras_error)<=1e-10
	quietly igras full, `engine' brow(d) bcol(c) lower(0) exactdiagonal
	forvalues i=1/4 {
		assert el(e(X),`i',`i')==0
	}
	quietly bysort group: igras full, brow(t) bcol(t) `engine'               ///
		get(y`engine') double
	assert abs(y`engine'1-.5)<1e-12 & abs(y`engine'2-.5)<1e-12
	assert e(sample)==(group==2)
	quietly replace y`engine'1=-9
	quietly igras full if group==1, brow(t) bcol(t) `engine'                 ///
		get(y`engine') replace
	assert abs(y`engine'1-cond(group==1,.5,-9))<1e-10
}
foreach opt in symmetric i(2) j(2) slackvars(t) z(d) grastol(0) grasiter(0) {
	capture igras full, l2 brow(d) bcol(c) `opt'
	assert _rc==198
}
* A finite replacement must be rejected even when e(X) has no missings.
program define igras_cert_flag, eclass
	tempname mask
	matrix `mask' = e(replaced)
	matrix `mask'[1,1] = 1
	ereturn matrix replaced = `mask'
end
capture igras full, l2 brow(d) bcol(c) postestimation(igras_cert_flag) get(bad)
assert _rc==459
capture confirm variable bad1
assert _rc==111
program drop igras_cert_flag
quietly igras full, alpha(1) brow(total) bcol(t)                             ///
	preestimation(generate double total=1) get(out)
assert "`e(seed_cmd)'"=="tmpinvl2" & e(gras_iterations)==0
capture confirm variable total
assert _rc==111
* Balancing uses the controls seen by the solver even when a hook edits them.
program define igras_cert_targets
	replace t = 2
	matrix changed = (2,2,2,2)
end
matrix changed = (1,1,1,1)
quietly igras full, l2 brow(t) bcol(changed)                                 ///
	postestimation(igras_cert_targets) get(snap) double
assert el(changed,1,1)==2 & t==1
assert e(gras_iterations)==0 & abs(snap1-.25)<1e-12
assert el(e(gras_brow),1,1)==1 & el(e(gras_bcol),1,1)==1
program drop igras_cert_targets

* Multiple blocks: postestimation sees each seed model, GRAS only the last
* table.
forvalues j=1/4 {
	generate double soft`j' = cond(_n==1,.4,.)
}
foreach engine in l2 python {
	local opts `engine' brow(d) bcol(d) ival(soft*) r(1) alpha(1)
	quietly tmpinvi 3 3, `opts'
	matrix S = e(X)
	igras_balance S, brow(d) bcol(d)
	matrix H = r(X)
	scalar calls = 0
	quietly igras 3 3, `opts' postestimation(scalar calls=calls+1) loop
	assert calls==`e(model_n)' & calls>1 & e(gras_iterations)>0
	assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
	quietly igras, `engine' reduced(1)
	assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
	assert e(sample)==1
	quietly igras 3 3, `opts' firststage(older)
	estimates store balanced
	foreach cmd in "corr" "corr, reduced(1)" "ttest, samplesize(30) seed(1)" {
		quietly estat `cmd'
		assert "`e(cmd)'"=="igras" & "`e(firststage)'"=="older"
		assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
		assert e(sample)==1
	}
	confirm matrix e(nrmse_ttest)
	capture estat corr, reduced(999)
	assert _rc!=0
	assert "`e(cmd)'"=="igras" & mreldif(H,e(X))<1e-12
	quietly estimates restore older
	assert mreldif(S,e(X))<1e-12 & e(sample)==1
	quietly estat corr
	confirm matrix e(rmsa_i)
	quietly estimates restore balanced
	assert "`e(cmd)'"=="igras" & mreldif(H,e(X))<1e-12
	* Stage 2 is the main result: replay, estat balance and estat change
	* leave e() alone.
	foreach kind in scalars macros matrices {
		local `kind' : e(`kind')
	}
	quietly igras
	quietly estat balance
	assert abs(r(row_error)-e(gras_row_error))<1e-12
	assert abs(r(col_error)-e(gras_col_error))<1e-12
	assert rowsof(r(rows))==4 & colsof(r(rows))==4
	matrix T = r(rows)
	matrix T = T[1...,1]
	assert mreldif(T,d)==0 & mreldif(e(gras_brow),d)==0
	matrix T = d'
	assert mreldif(e(gras_bcol),T)==0
	quietly estat change
	matrix T = r(change)+e(X_seed)
	assert mreldif(T,e(X))<1e-14 & r(cells)==16 & r(signs)==0
	foreach kind in scalars macros matrices {
		local now : e(`kind')
		assert `: list `kind' === now'
	}
	assert mreldif(S,e(X_first))<1e-12 & mreldif(H,e(X))<1e-12
	* The first stage can be stored after the fit, too.
	quietly igras, firststage(later)
	assert "`e(cmd)'"=="igras" & "`e(firststage)'"=="later"
	assert mreldif(H,e(X))<1e-12 & e(sample)==1
	capture igras, firststage(later)
	assert _rc==110
	quietly estimates restore later
	assert "`e(cmd)'"==cond("`engine'"=="l2","tmpinvl2","tmpinv")
	assert mreldif(S,e(X))<1e-12 & e(sample)==1 & e(gras_error)==.
	assert "`e(seed_cmd)'`e(firststage)'"==""
	quietly estat corr
	quietly tmpinvi, `engine'
	quietly estimates restore balanced
	quietly igras, firststage
	assert "`e(cmd)'"=="igras" & mreldif(H,e(X))<1e-12
	assert mreldif(S,e(X_first))<1e-12
	estimates drop older later balanced
	* Stored with the fit or after it, the first stage is the same.
	quietly igras 3 3, `opts' firststage(first)
	quietly igras, firststage(second)
	quietly estimates restore first
	foreach kind in scalars macros matrices {
		local `kind' : e(`kind')
	}
	foreach s of local scalars {
		scalar k_`s' = e(`s')
	}
	foreach m of local matrices {
		matrix k_`m' = e(`m')
	}
	foreach c of local macros {
		local k_`c' `"`e(`c')'"'
	}
	quietly estimates restore second
	foreach kind in scalars macros matrices {
		local now : e(`kind')
		assert "`: list `kind' - now'`: list now - `kind''"==""
	}
	foreach s of local scalars {
		assert e(`s')==k_`s'
	}
	foreach m of local matrices {
		mata: assert(st_matrix("e(`m')")==st_matrix("k_`m'"))
	}
	local macros : subinstr local macros "_estimates_name" ""
	foreach c of local macros {
		assert `"`e(`c')'"'==`"`k_`c''"'
	}
	assert e(sample)==1 & "`e(cmd)'"!="igras"
	estimates drop first second
	display "MULTIBLOCK `engine' passed"
}
* Pure GRAS: noimpute balances the complete table in ival() without tmpinvi.
clear
input double(a1 a2 a3 w)
4 -1 3 1
1 -5 -2 1
9 9 9 0
end
matrix pr = (13.75 \ -8.5)
matrix pc = (8.5,-5.25,2)
matrix A = (4,-1,3 \ 1,-5,-2)
matrix W = (8,-.25,6 \ .5,-5,-4)
igras_balance A, brow(pr) bcol(pc) tolerance(1e-12)
matrix H = r(X)
igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3) grastol(1e-12)       ///
	get(b) double
assert mreldif(e(X),H)==0 & mreldif(e(X_seed),A)==0 & mreldif(e(X),W)<1e-10
assert "`e(seed_cmd)'"=="none" & "`e(cmd)'"=="igras" & e(sample)==(w==1)
assert b1==el(H,_n,1) if w
assert b1==. if !w
igras
assert mreldif(e(X),H)==0 & mreldif(e(X_seed),A)==0
* Stage 2 has its own postestimation; without a first stage nothing else.
quietly estat balance
assert abs(r(row_error)-e(gras_row_error))<1e-12
assert abs(r(col_error)-e(gras_col_error))<1e-12
matrix T = r(rows)
matrix T = T[1...,1], T[1...,3]-T[1...,1]-T[1...,4]
matrix K = pr, J(2,1,0)
assert mreldif(T,K)<1e-12
assert mreldif(e(gras_brow),pr)==0 & mreldif(e(gras_bcol),pc)==0
quietly estat change
assert r(cells)==6 & r(signs)==0 & r(zeros)==0 & r(negative)==3
matrix T = H-A
assert mreldif(r(change),T)==0 & "`e(estat_cmd)'"=="igras estat"
capture estat corr
assert _rc==321
foreach opt in firststage firststage(none) {
	capture igras, `opt'
	assert _rc==198
}
capture confirm matrix e(X_first)
assert _rc & mreldif(e(X),H)==0 & mreldif(e(X_seed),A)==0
foreach opt in reduced(1) l2 python {
	capture igras, `opt'
	assert _rc==198
}
foreach opt in l2 python r(1) alpha(1) i(1) j(1) update                      ///
	preestimation(display) postestimation(display) {
	capture igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3) `opt'
	assert _rc==198 & "`e(cmd)'"==""
}
capture igras 3 3 if w, noimpute brow(pr) bcol(pc) ival(a1-a3)
assert _rc==198
capture igras full if w, noimpute brow(pr) bcol(pc)
assert _rc==198
* A command with noimpute is never a replay of older results.
igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3)
assert "`e(cmdline)'"=="igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3)"
preserve
keep if w
igras, noimpute brow(pr) bcol(pc) ival(a1-a3)
local call "igras, noimpute brow(pr) bcol(pc) ival(a1-a3)"
assert "`e(cmdline)'"=="`call'"
quietly igras
assert "`e(cmdline)'"=="`call'"
restore
capture igras, noimpute ival(a1-a3)
assert _rc==198 & "`e(cmd)'"==""
* Existing values cannot survive in the export of a pure table.
generate double q1 = 99 in 1
capture igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3) get(q) update
assert _rc==198 & q1[1]==99
drop q1
* i(1) and j(1) stay neutral with imputation; other values are refused.
capture igras full if w, brow(pr) bcol(pc) ival(a1-a3) i(2)
assert _rc==198
* An accepted table that misses a small target by its own size is announced.
matrix small = (1e9,-1e9+.0625 \ -1e9,1e9-.0625)
matrix sr = (-.01 \ .01)
matrix sz = (0 \ 0)
tempfile warnlog
foreach t in 1e-10 1e-12 {
	log using "`warnlog'", text replace name(missed)
	igras_balance small, brow(sr) bcol(sz) tolerance(`t')
	matrix H = r(X)
	scalar k = r(iterations)
	scalar gap = r(row_error)
	log close missed
	mata: st_numscalar("hit",                                                ///
		any(strpos(cat("`warnlog'"),"misses its target"):>0))
	if "`t'"=="1e-10" assert hit & k==0 & mreldif(H,small)==0
	else assert !hit & gap<1e-6
}
replace a2 = . in 1
capture igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3)
assert _rc==416

* Version 2.0: older totals, uncertain totals, subtotals and standard errors.
* The three sets of checks in igras_checks.dta contain 233 calls.
findfile igras_checks.dta
local checks `"`r(fn)'"'
mata:
string matrix igras_cert_read(real scalar n)
{
	string matrix D
	// Hexadecimal notation preserves every bit of a double, including
	// very small standard errors, when constructing the saved cases.
	D = st_sdata(.,("test_id","name")), strofreal(st_data(.,("k","i","j")))
	D = D, strofreal(st_data(.,"value"),"%21x")
	assert(all(strtoreal(D[.,6]):==st_data(.,"value")))
	assert(rows(uniqrows(D[.,1]))==n)
	return(D)
}
real matrix igras_cert_table(string matrix z)
{
	real matrix m
	real scalar i
	m = J(max(strtoreal(z[.,4])),max(strtoreal(z[.,5])),.)
	for (i=1; i<=rows(z); i++) {
		m[strtoreal(z[i,4]),strtoreal(z[i,5])] = strtoreal(z[i,6])
	}
	return(m)
}
// Data v*, matrices c_* and options (local macro opts) of a saved case.
// p, q: order of the rows and columns, u: unit of the table.
void igras_cert_case(string matrix saved, string scalar name,
                     | real rowvector p, real rowvector q, real scalar u)
{
	string matrix z, y
	string colvector names
	string rowvector vars
	string scalar n, o
	real matrix v
	real scalar j, k, nr, nc
	z = select(saved,saved[.,1]:==name)
	names = uniqrows(z[.,2])
	v = igras_cert_table(select(z,z[.,2]:=="ival"))
	nr = rows(v)
	nc = cols(v)
	if (args()<3) {
		p = 1..nr
		q = 1..nc
		u = 1
	}
	stata("quietly drop _all")
	stata("quietly set obs "+strofreal(nr))
	vars = "v":+strofreal(1..nc)
	(void) st_addvar("double",vars)
	st_store(.,vars,u*v[p,q])
	o = "ival(v*) grastolerance(1e-12) grasiterations(20000)"
	for (j=1; j<=rows(names); j++) {
		n = names[j]
		y = select(z,z[.,2]:==n)
		if (n=="ival" | substr(n,1,4)=="out_") continue
		if (substr(n,1,5)=="note_") continue
		if (n=="gls" | n=="bounded") o = o+" reports("+n+")"
		else if (n=="doubt") {
			o = o+" doubt("+
				invtokens(strofreal(strtoreal(y[.,6]'),"%21.0g"))+")"
		}
		else if (n=="rescale") o = o+" conflict(rescale)"
		else if (n=="no_impute") o = o+" noimpute"
		else if (n=="exact_diagonal") o = o+" exactdiagonal"
		else if (n=="tmpinvi_r1_alpha1") o = o+" l2 r(1) alpha(1)"
		else if (n=="level") {
			o = o+" level("+strofreal(100*strtoreal(y[1,6]))+")"
		}
		else if (n=="history") {
			nc = max(strtoreal(y[.,3]))
			for (k=1; k<=nc; k++) {
				v = igras_cert_table(select(y,strtoreal(y[.,3]):==k))
				st_matrix("c_h"+strofreal(k),u*v[p,q])
			}
			o = o+" history("+invtokens("c_h":+strofreal(1..nc))+")"
		}
		else if (n=="bounds") {
			v = igras_cert_table(y)
			o = o+" lowerbound("+invtokens(strofreal(v[.,1]',"%21.0g"))+
				") upperbound("+invtokens(strofreal(v[.,2]',"%21.0g"))+")"
		}
		else if (n=="sub") {
			v = rowshape(1..nr*cols(q),nr)
			v = colshape(v[p,q],1)'
			st_matrix("c_sub",igras_cert_table(y)[.,v])
			o = o+" sub(c_sub)"
		}
		else {
			v = u*igras_cert_table(y)
			if (strpos(n,"_row")) v = v[p,.]
			if (strpos(n,"_col")) v = v[q,.]
			n = subinstr(n,"_","")
			st_matrix("c_"+n,v)
			o = o+" "+n+"(c_"+n+")"
		}
	}
	st_local("opts",o)
}
// The same cells must be missing; the largest difference is relative to the
// largest value, or to least if this is larger.
void igras_cert_near(real matrix a, real matrix b, real scalar tol,
                     string scalar text, | real scalar least)
{
	real colvector x, y
	real scalar gap
	if (args()<5) least = 1e-3
	x = colshape(a,1)
	y = colshape(b,1)
	gap = .
	if (rows(x)==rows(y)) {
		if (all((x:<.):==(y:<.))) {
			gap = any(y:<.) ? max(abs(x-y))/max((max(abs(y)),least)) : 0
		}
	}
	if (gap>tol) {
		errprintf("%s: relative difference %g\n",text,gap)
		exit(9)
	}
}
// Standard errors of the cells, rows and columns of the last result.
real colvector igras_cert_errors()
{
	return(colshape(st_matrix("e(se)"),1) \ st_matrix("e(rec_rows)")[.,5] \
	       st_matrix("e(rec_cols)")[.,5])
}
// Results of the last call against those of a saved case.
void igras_cert_compare(string matrix saved, string scalar name)
{
	string matrix z
	string colvector names
	string rowvector part
	string scalar n, m
	real matrix a, v
	real scalar j
	z = select(saved,(saved[.,1]:==name):&(substr(saved[.,2],1,4):=="out_"))
	names = uniqrows(z[.,2])
	for (j=1; j<=rows(names); j++) {
		v = igras_cert_table(select(z,z[.,2]:==names[j]))
		n = substr(names[j],5,.)
		part = tokens(subinstr(n,"_"," ",1))
		if (n=="x") a = st_matrix("e(X)")
		else if (n=="seed") a = st_matrix("e(X_seed)")
		else if (anyof(("se","lower","upper"),n)) a = st_matrix("e("+n+")")
		else if (n=="tau") {
			a = st_numscalar("e(rec_tau_row)"),st_numscalar("e(rec_tau_col)")
		}
		else if (cols(part)==2) {
			m = "e(rec_"+part[1]+")"
			a = st_matrix(m)
			a = a[.,selectindex(st_matrixcolstripe(m)[.,2]:==part[2])]
		}
		else a = st_numscalar("e(rec_"+n+")")
		igras_cert_near(a,v,anyof(("x","seed"),n) ? 1e-9 : 1e-8,name+" "+n)
		// A zero cell of version 2.0 is zero, not almost zero.
		if (n=="x" & substr(name,1,8)!="version1") {
			igras_cert_near(a:==0,v:==0,0,name+", zero cells")
		}
	}
}
end
quietly use if suite=="reconcile" using `"`checks'"', clear
mata: saved = igras_cert_read(28)
mata: st_local("names",invtokens(uniqrows(saved[.,1])'))
assert `: word count `names''==28
foreach name of local names {
	mata: igras_cert_case(saved,"`name'")
	quietly igras full, `opts'
	mata: igras_cert_compare(saved,"`name'")
	assert ("`e(rec_route)'"=="")==(substr("`name'",1,8)=="version1")
	display "SAVED CASE `name' reproduced"
}

* Without a new option the results are those of version 1.0.
mata: igras_cert_case(saved,"version1_tmpinvi")
quietly igras full, `opts'
matrix K = e(X)
local before : e(matrices)
quietly igras full, `opts' reports(gls) level(50) doubt
local stored : e(matrices)
assert mreldif(e(X),K)==0 & "`stored'"=="`before'"

* Rounding noise of the first stage is zero. Before, its sign decided whether
* this call was solved.
mata: igras_cert_case(saved,"version1_rounding_noise")
quietly igras full, `opts'
mata: zero = st_data(.,("v1","v2","v3")):==0
mata: igras_cert_near(st_matrix("e(X_seed)"):==0,zero,0,"zeros of the seed")
mata: igras_cert_near(st_matrix("e(X)"):==0,zero,0,"zeros of the table")

* Signs and zeros are kept; exact totals and subtotals hold.
foreach name in negative_cells empty_lines zero_diagonal cell_limit {
	mata: igras_cert_case(saved,"`name'")
	quietly igras full, `opts'
	mata: igras_cert_near(sign(st_matrix("e(X)")),                           ///
		sign(st_matrix("e(X_seed)")),0,"signs, `name'")
}
mata: igras_cert_case(saved,"exact_subtotals")
quietly igras full, `opts'
mata: X = st_matrix("e(X)")
mata: igras_cert_near(rowsum(X),st_matrix("c_brow"),1e-10,"exact rows")
mata: igras_cert_near(colsum(X),st_matrix("c_bcol"),1e-10,"exact columns")
mata: igras_cert_near(st_matrix("c_sub")*colshape(X,1),                      ///
	st_matrix("c_bsub"),1e-10,"exact subtotals")
mata: igras_cert_case(saved,"user_bounds")
mata: igras_cert_case(saved,"exact_totals")
quietly igras full, `opts' bsub(c_bsub) sesub(c_sesub) sub(c_sub)
mata: igras_cert_near(rowsum(st_matrix("e(X)")),st_matrix("c_brow"),1e-10,   ///
	"exact rows with subtotals")
matrix S = e(rec_rows)
matrix S = S[1...,"se"]
mata: igras_cert_near(st_matrix("S"),J(4,1,0),0,"standard errors of exact rows")

* The order of the rows and columns and the units do not matter.
mata: igras_cert_case(saved,"gross_error_huber")
quietly igras full, `opts'
mata: X = st_matrix("e(X)")
mata: V = st_matrix("e(se)")
mata: igras_cert_case(saved,"gross_error_huber",(3,1,4,2),(5,2,1,4,3),1000)
quietly igras full, `opts'
mata: igras_cert_near(st_matrix("e(X)")/1000,X[(3,1,4,2),(5,2,1,4,3)],       ///
	1e-9,"order and units, table")
mata: igras_cert_near(st_matrix("e(se)")/1000,V[(3,1,4,2),(5,2,1,4,3)],      ///
	1e-9,"order and units, standard errors")

* More information never increases a standard error under gls if both variance
* laws agree. All cells of the earlier tables have the same size, so b = 0,
* and only the second of the two updates has an error, so a = phi.
matrix c_h1 = 100*(1,1,-1,1 \ 1,1,1,1 \ 1,-1,1,1)
matrix c_h2 = c_h1
matrix c_ival = c_h1+10*(0,0,1,-1 \ -1,1,-1,1 \ 1,-1,0,0)
quietly drop _all
quietly svmat double c_ival, names(v)
matrix c_brow = (200,400,200)
matrix c_bcol = (300,100,100,300)
matrix c_serow = (5,8,6)
matrix c_secol = (6,4,5,7)
local opts ival(v*) brow(c_brow) bcol(c_bcol) serow(c_serow)                 ///
	secol(c_secol) history(c_h1 c_h2) reports(gls)
quietly igras full, `opts'
assert reldif(e(rec_a),e(rec_phi))<1e-12 & e(rec_b)==0
mata: x = colshape(st_matrix("e(X)"),1)
mata: first = igras_cert_errors()
forvalues k=1/20 {
	mata: L = mod(J(3,1,7919*`k')+20011*(1 \ 2 \ 3),4095):+1
	mata: L = mod(floor(J(1,12,L):/(2:^(0..11))),2)
	mata: before = first
	forvalues m=1/3 {
		mata: st_matrix("c_sub",L[1::`m',.])
		mata: st_matrix("c_bsub",L[1::`m',.]*x)
		mata: st_matrix("c_sesub",(10 \ 5 \ 20)[1::`m'])
		quietly igras full, `opts' bsub(c_bsub) sesub(c_sesub) sub(c_sub)
		mata: V = igras_cert_errors()
		mata: assert(all(V:<=before:+1e-9))
		mata: before = V
	}
}

* Final weights of the subtotals: min(1, 1.345/|change|).
mata: igras_cert_case(saved,"gross_error_huber")
matrix rownames c_sub = north south total
quietly igras full, `opts'
matrix T = e(rec_subtotals)
assert "`: rownames T'"=="north south total" & "`: colnames T'"==            ///
	"given se_given estimate change se lower upper weight"
assert e(rec_rounds)>1 & T[1,8]<1
forvalues i=1/3 {
	assert reldif(T[`i',8],min(1,1.345/abs(T[`i',4])))<1e-5
}
quietly igras full, `opts' reports(gls) level(90)
matrix T = e(rec_subtotals)
assert e(rec_rounds)==1 & T[1,8]==1 & T[2,8]==1 & T[3,8]==1
assert e(rec_level)==90 & "`e(rec_reports)'"=="gls"
matrix V = e(se)
matrix L = e(lower)
matrix X = e(X)
assert reldif(X[1,2]-invnormal(.95)*V[1,2],L[1,2])<1e-12
* Every level between 0 and 100 counts, without the option that of set level.
local level = c(level)
foreach l in .5 5 99.999 "" {
	if "`l'"=="" {
		set level 80
		local l 80
		quietly igras full, `opts' reports(gls)
		set level `level'
	}
	else quietly igras full, `opts' reports(gls) level(`l')
	assert reldif(e(rec_level),`l')<1e-14
	mata: T = st_matrix("e(rec_rows)") \ st_matrix("e(rec_cols)")
	mata: igras_cert_near(T[.,7],T[.,3]+T[.,5]*invnormal(.5+`l'/200),        ///
		1e-12,"level(`l')")
}

* Replay shows and keeps all results.
quietly igras full, `opts' get(w) double
mkmat w*, matrix(W)
assert mreldif(e(X),W)==0 & "`e(seed_cmd)'"=="none"
local all X X_seed gras_info se lower upper rec_rows rec_cols                ///
	rec_subtotals rec_info
foreach m of local all {
	matrix k_`m' = e(`m')
}
local before `"`e(rec_route)' `e(rec_reports)' `e(rec_notes)' `e(cmdline)'"'
igras
foreach m of local all {
	mata: igras_cert_near(st_matrix("e(`m')"),st_matrix("k_`m'"),0,          ///
		"replay, `m'")
}
assert `"`e(rec_route)' `e(rec_reports)' `e(rec_notes)' `e(cmdline)'"'==     ///
	`"`before'"'
assert "`e(cmd)'"=="igras" & e(rec_updates)==3 & e(sample)==1
mata: igras_cert_case(saved,"tmpinvi_older_totals")
quietly igras full, `opts'
matrix K = e(X)
local before `"`e(rec_notes)'"'
igras, l2
assert mreldif(e(X),K)==0 & "`e(seed_cmd)'"=="tmpinvl2"
assert `"`e(rec_notes)'"'==`"`before'"' & "`e(rec_route)'"=="tmpinvi"
* The targets are those given to GRAS; the first stage can be recalled.
quietly estat balance
assert r(row_error)<1e-8 & r(col_error)<1e-8
quietly estat change
assert r(cells)==rowsof(K)*colsof(K)
quietly igras, firststage(older)
assert mreldif(e(X),K)==0 & "`e(rec_route)'"=="tmpinvi"
quietly estimates restore older
assert "`e(cmd)'"=="tmpinvl2" & "`e(rec_route)'"=="" & e(rec_g)==.
capture confirm matrix e(se)
assert _rc
estimates drop older

* Totals and standard errors as variables or as one number; if and by.
mata: igras_cert_case(saved,"missing_cells")
quietly igras full, `opts'
matrix K = e(X)
matrix V = e(se)
foreach x in brow serow arow {
	svmat double c_`x', names(`x')
	local opts : subinstr local opts "`x'(c_`x')" "`x'(`x'1)"
}
quietly set obs 6
quietly replace brow1 = 5 in 6
quietly igras full if _n<6, `opts'
assert mreldif(e(X),K)==0 & e(sample)==(_n<5)
mata: igras_cert_near(st_matrix("e(se)"),st_matrix("V"),0,"variables")
quietly keep in 1/4
quietly expand 2, generate(copy)
sort copy, stable
quietly by copy: igras full, `opts' get(w) double
forvalues j=0/1 {
	mkmat w* if copy==`j', matrix(W)
	assert mreldif(W,K)==0
}
mata: igras_cert_case(saved,"noisy_totals")
matrix two = J(4,1,2)
local two : subinstr local opts "serow(c_serow)" "serow(two)"
quietly igras full, `two'
matrix K = e(X)
local two : subinstr local opts "serow(c_serow)" "serow(2)"
quietly igras full, `two'
assert mreldif(e(X),K)==0

* update keeps the known cells and fills in the others.
mata: igras_cert_case(saved,"missing_cells")
forvalues j=1/5 {
	generate double old`j' = v`j'
}
quietly igras full, `opts' get(v1 v2 v3 v4 v5) double update
matrix X = e(X)
forvalues j=1/5 {
	assert v`j'==cond(old`j'<.,old`j',X[_n,`j'])
}

* A cell that a total determines takes its sign from the total.
matrix A = c_h3
matrix A[2,3] = -A[2,3]
matrix ar = A*J(5,1,1)
matrix ac = J(1,4,1)*A
clear
quietly svmat double A, names(v)
quietly replace v3 = . in 2
quietly igras full, ival(v*) brow(ar) bcol(ac) arow(ar) acol(ac)             ///
	history(c_h1 c_h2 c_h3)
assert mreldif(e(X_seed),A)<1e-10

* One earlier table is enough; the notes say what is missing.
mata: igras_cert_case(saved,"one_earlier_table")
igras full, `opts'
assert e(rec_updates)==1 & strpos(`"`e(rec_notes)'"',"instead of 3")

* Small errors are kept beside large cells, such as those of rounded totals.
* With exact totals the first two subtotals determine each other.
mata: igras_cert_case(saved,"rounded_totals")
quietly igras full, `opts'
mata: V = st_matrix("e(rec_rows)")[.,5] \ st_matrix("e(rec_cols)")[.,5] \    ///
	st_matrix("e(rec_subtotals)")[.,5]
mata: igras_cert_near((V:>.2):*(V:<.3),J(12,1,1),0,"rounded totals")
local exact : subinstr local opts "secol(c_secol) serow(c_serow)" ""
quietly igras full, `exact'
mata: V = st_matrix("e(rec_rows)")[.,5] \ st_matrix("e(rec_cols)")[.,5]
mata: igras_cert_near(V,J(9,1,0),0,"exact totals beside rounded subtotals")
mata: igras_cert_near(st_matrix("e(rec_subtotals)")[.,5],                    ///
	.29:/sqrt((2 \ 2 \ 1)),1e-5,"rounded subtotals")

* An earlier table may predict the older one without error.
mata: igras_cert_case(saved,"exact_history")
quietly igras full, `opts'
assert e(rec_a)==0 & e(rec_b)==0
assert strpos(`"`e(rec_notes)'"',"phi was set to its lower limit")

* Wrong inputs are explained and leave no results.
program define igras_cert_fails, eclass
	version 16.0
	args rc text old new opts
	tempfile out
	local width = c(linesize)
	set linesize 255
	local opts : subinstr local opts "`old'" "`new'"
	quietly log using "`out'", text replace name(fails)
	capture noisily igras full, `opts'
	local found = _rc
	quietly log close fails
	set linesize `width'
	mata: st_local("hit",                                                    ///
		strofreal(any(strpos(cat(st_local("out")),st_local("text")):>0)))
	if `found'!=`rc' | !`hit' | "`e(cmd)'"!="" {
		display as error "expected `rc' (`text'), found `found'"
		exit 9
	}
end
mata: igras_cert_case(saved,"noisy_totals")
quietly igras full, `opts'
matrix K = e(X)
mkmat v*, matrix(A)
matrix ar = A*J(5,1,1)
matrix ac = J(1,4,1)*A
quietly igras full, `opts' arow(ar) acol(ac)
assert mreldif(e(X),K)==0
matrix ar = 1.1*ar
igras_cert_fails 459 "its sums differ" "ival(v*)"                            ///
	"ival(v*) arow(ar) acol(ac)" "`opts'"
igras_cert_fails 198 "update needs missing cells" "ival(v*)"                 ///
	"ival(v*) update" "`opts'"
mata: igras_cert_case(saved,"exact_subtotals")
matrix c_sub[2,1] = J(1,15,0),J(1,5,1)
matrix c_bsub[2,1] = 1.1*c_brow[4,1]
igras_cert_fails 459 "exact subtotal 2 contradicts the totals or the"        ///
	"ival(v*)" "ival(v*)" "`opts'"
quietly drop _all
quietly set obs 3
quietly generate double v1 = cond(_n==1,9,cond(_n==2,21,29))
matrix c_brow = (10 \ 20 \ 30)
matrix c_bcol = (61)
matrix c_h1 = (8 \ 20 \ 30)
local one ival(v1) brow(c_brow) bcol(c_bcol) secol(1) history(c_h1)
quietly igras full, `one'
igras_cert_fails 459 "no table meets the exact totals, exact subtotals"      ///
	"secol(1)" "secol(1) upperbound(5 . .)" "`one'"
mata: igras_cert_case(saved,"gross_error_huber")
matrix c_less = c_sub[1...,2...]
matrix c_cut = c_h1[2...,1...]
matrix c_more = 1.01*c_arow
matrix c_nrow = -c_brow
matrix c_ncol = -c_bcol
local tables history(c_h1 c_h2 c_h3)
igras_cert_fails 198 "subtotals need bsub()" "sub(c_sub)" "" "`opts'"
igras_cert_fails 198 "need at least one earlier table" "`tables'"            ///
	"l2 r(1) alpha(1)" "`opts'"
igras_cert_fails 459 "inconsistent grand totals"                             ///
	"secol(c_secol) serow(c_serow)" "" "`opts'"
igras_cert_fails 198 "sesub() must not be negative" "sesub(c_sesub)"         ///
	"sesub(-1)" "`opts'"
igras_cert_fails 503 "one row per subtotal" "sub(c_sub)" "sub(c_less)"       ///
	"`opts'"
igras_cert_fails 503 "c_cut must be a complete" "history(c_h1"               ///
	"history(c_cut" "`opts'"
igras_cert_fails 198 "tmpinvi is not used here" "`tables'"                   ///
	"`tables' l2 alpha(1)" "`opts'"
igras_cert_fails 198 "acol() must hold 5 numbers" "acol(c_acol)" "" "`opts'"
igras_cert_fails 459 "cannot be updated to the older totals"                 ///
	"arow(c_arow)" "arow(c_more)" "`opts'"
igras_cert_fails 459 "must have the same sign" "bcol(c_bcol) brow(c_brow)"   ///
	"bcol(c_ncol) brow(c_nrow)" "`opts'"
igras_cert_fails 416 "noimpute requires a complete table" "`tables'"         ///
	"`tables' noimpute" "`opts'"
igras_cert_fails 459 "bounds contradict the sign" "`tables'"                 ///
	"`tables' upperbound(0)" "`opts'"
igras_cert_fails 198 "reports() must be huber, gls or bounded" "`tables'"    ///
	"`tables' reports(ols)" "`opts'"
igras_cert_fails 198 "conflict() must be error or rescale" "`tables'"        ///
	"`tables' conflict(mean)" "`opts'"
foreach bad in 0 100 -5 100.5 . x "90 95" {
	igras_cert_fails 198 "level() must be a number between 0 and 100"        ///
		"`tables'" "`tables' level(`bad')" "`opts'"
}
igras_cert_fails 198 "positive grasiterations()" "grasiterations(20000)"     ///
	"grasiterations(0)" "`opts'"
program drop igras_cert_fails

* A call with ival() is never a replay of older results.
quietly igras full, `opts'
capture igras, ival(v*)
assert _rc==198 & "`e(cmd)'"==""
* Observations without a total leave a complete table, as in tmpinvi. A name
* that is both a matrix and a variable is the matrix.
clear
input double(a1 a2 a3 total)
4 -1 3 13.75
9 9 9 .
1 -5 -2 -8.5
end
matrix W = (8,-.25,6 \ .5,-5,-4)
quietly igras full, noimpute brow(total) bcol(pc) ival(a1-a3) grastol(1e-12)
assert e(sample)==(total<.) & mreldif(e(X),W)<1e-10
generate byte pr = 1
igras full if total<., noimpute brow(pr) bcol(pc) ival(a1-a3) grastol(1e-12)
assert mreldif(e(X),W)<1e-10

* Version 2.0.2: corrections and additional checks.
mata:
// Lines of a saved case. Without ival() all cells are unknown; a single
// standard error holds for all rows or columns.
string matrix igras_cert_whole(string matrix saved, string scalar name)
{
	string matrix y, z
	string rowvector names
	real rowvector n
	real scalar i, j
	z = select(saved,saved[.,1]:==name)
	n = (rows(igras_cert_table(select(z,z[.,2]:=="b_row"))),
	     rows(igras_cert_table(select(z,z[.,2]:=="b_col"))))
	if (!anyof(z[.,2],"ival")) {
		for (i=1; i<=n[1]; i++) {
			for (j=1; j<=n[2]; j++) {
				z = z \ (name,"ival","",strofreal(i),strofreal(j),"")
			}
		}
	}
	names = ("se_row","se_col")
	for (j=1; j<=2; j++) {
		y = select(z,z[.,2]:==names[j])
		if (rows(y)!=1) continue
		for (i=2; i<=n[j]; i++) {
			z = z \ (name,names[j],"",strofreal(i),"1",y[1,6])
		}
	}
	return(z)
}
// Results of the last call against those of a saved case. In the table and in
// its seed the same cells are zero, and very small cells are not lost.
void igras_cert_second(string matrix saved, string scalar name)
{
	string matrix z
	string colvector names
	string rowvector part
	string scalar n, m
	real matrix a, v
	real scalar j, least
	z = select(saved,(saved[.,1]:==name):&(substr(saved[.,2],1,4):=="out_"))
	names = uniqrows(z[.,2])
	// The ends of the intervals are as exact as the standard errors.
	least = 1e-3
	if (anyof(names,"out_se")) {
		v = igras_cert_table(select(z,z[.,2]:=="out_se"))
		if (any(v:<.)) least = max((max(v),least))
	}
	for (j=1; j<=rows(names); j++) {
		v = igras_cert_table(select(z,z[.,2]:==names[j]))
		n = substr(names[j],5,.)
		part = tokens(subinstr(n,"_"," ",1))
		if (anyof(("x","seed"),n)) {
			a = st_matrix(n=="x" ? "e(X)" : "e(X_seed)")
			igras_cert_near(a,v,1e-9,name+" "+n)
			igras_cert_near(abs(a-v):<=.01*abs(v),J(rows(v),cols(v),1),0,
			                name+" "+n+", small cells")
			continue
		}
		if (anyof(("se","lower","upper"),n)) a = st_matrix("e("+n+")")
		else if (n=="tau") {
			a = st_numscalar("e(rec_tau_row)"),st_numscalar("e(rec_tau_col)")
		}
		else if (cols(part)==2) {
			m = "e(rec_"+part[1]+")"
			a = st_matrix(m)
			a = a[.,selectindex(st_matrixcolstripe(m)[.,2]:==part[2])]
		}
		else a = st_numscalar("e(rec_"+n+")")
		igras_cert_near(a,v,1e-6,name+" "+n,
		                anyof(("lower","upper"),n) ? least : 1e-3)
	}
}
end
quietly use if suite=="corrections" using `"`checks'"', clear
mata: saved = igras_cert_read(97)
mata: st_local("names",invtokens(uniqrows(saved[.,1])'))
assert `: word count `names''==97
foreach name of local names {
	mata: igras_cert_case(igras_cert_whole(saved,"`name'"),"`name'")
	if "`name'"=="all_missing" local opts : subinstr local opts "ival(v*) " ""
	quietly igras full, `opts'
	mata: igras_cert_second(saved,"`name'")
	assert ("`e(rec_route)'"=="")==(substr("`name'",1,8)=="version1")
	display "SAVED CASE `name' reproduced"
}

* The balancing step alone. A total that is missed by its own size gets a
* warning, by half of it none.
tempfile messages
matrix R = (1)
foreach small in -1000 -999.5 {
	matrix S = (1000,`small')
	matrix C = S
	matrix D = S'
	forvalues side = 1/2 {
		quietly log using "`messages'", text replace name(messages)
		if `side'==1 igras_balance S, brow(R) bcol(C) tolerance(.01)
		else igras_balance D, brow(C) bcol(R) tolerance(.01)
		quietly log close messages
		local warned = strpos(fileread("`messages'"),"misses its target")>0
		assert `warned'==(`small'==-1000)
	}
}
* The warning names the line, here the first column.
matrix S = (1e-20,2e-20)
matrix R = (3e-20)
matrix C = (4e-21,2.6e-20)
quietly log using "`messages'", text replace name(messages)
igras_balance S, brow(R) bcol(C)
quietly log close messages
assert strpos(fileread("`messages'"),"column 1 misses its target")>0
* Fixed cells do not count in the tolerance of their row and column.
matrix S = (1000000,3,4 \ -1000000,6,5 \ 5.5,7,8)
matrix D = S'
matrix R = (1000007.5,-999989,20.5)
matrix C = (6,16,17)
local fixed 1000000 . . -1000000 . . . . .
quietly igras_balance S, brow(R) bcol(C) tolerance(1e-6)                     ///
	lowerbound(`fixed') upperbound(`fixed')
assert r(iterations)>=1 & r(col_error)<2e-5
local fixed 1000000 -1000000 . . . . . . .
quietly igras_balance D, brow(C) bcol(R) tolerance(1e-6)                     ///
	lowerbound(`fixed') upperbound(`fixed')
assert r(iterations)>=1 & r(row_error)<2e-5
* The errors of the rows and of the columns have their own names.
matrix S = (10,20 \ 30,40)
matrix R = (30.5,69.5)
matrix C = (40.2,59.8)
quietly igras_balance S, brow(R) bcol(C) tolerance(.05)
assert reldif(r(row_error),.5)<1e-9 & reldif(r(col_error),.2)<1e-9
clear
quietly svmat double S, names(v)
quietly igras full, brow(R) bcol(C) ival(v1 v2) noimpute grastolerance(.05)
assert reldif(e(gras_row_error),.5)<1e-9 & reldif(e(gras_col_error),.2)<1e-9

* Unusual inputs of the new options are used or explained.
clear
input double(v1 v2 v3 v4)
10 15 12 9
20 25 22 19
30 35 32 29
40 5 42 39
end
mata:
x = st_data(.,"v1 v2 v3 v4")
st_matrix("A",rowsum(x))
st_matrix("B",colsum(x))
st_matrix("R",1.1*rowsum(x))
st_matrix("C",1.1*colsum(x))
st_matrix("H",x:*(.9 \ 1 \ 1.1 \ 1))
end
foreach m in A R C {
	mata: st_matrix("`m'2",rowshape(vec(st_matrix("`m'")),2))
}
matrix J2 = J(2,2,1)
local tables ival(v1-v4) history(H) secol(1)
quietly igras full, brow(R) bcol(C) `tables' serow(1)
matrix F = e(X)
* One row or one column is a vector. In a matrix with several rows and columns
* the order of the cells would decide.
matrix RT = R'
matrix CT = C'
quietly igras full, brow(RT) bcol(CT) `tables' serow(1)
assert mreldif(e(X),F)==0
* The squares of the standard errors have to be numbers.
foreach se in 1e-100 1e100 {
	quietly igras full, brow(R) bcol(C) `tables' serow(`se')
	assert !matmissing(e(se))
}
foreach bad in "brow(R2) bcol(C) serow(1)" "brow(R) bcol(C2) serow(1)"       ///
	"brow(R) bcol(C) serow(J2)" "brow(R) bcol(C) serow(1) arow(A2) acol(B)"  ///
	"brow(R) bcol(C) serow(1e-101)" "brow(R) bcol(C) serow(1e101)" {
	capture igras full, `bad' `tables'
	assert _rc==198
}
* The messages name the row or the column.
capture program drop igras_cert_says
program igras_cert_says
	* return code, text of the message, options of igras
	gettoken code 0 : 0
	gettoken text 0 : 0
	tempfile log
	local width = c(linesize)
	set linesize 255
	quietly log using "`log'", text replace name(says)
	capture noisily igras full, `0'
	local rc = _rc
	quietly log close says
	set linesize `width'
	assert `rc'==`code'
	assert strpos(fileread("`log'"),"`text'")>0
end
foreach v of varlist v1-v4 {
	quietly generate double r`v' = cond(_n==3,0,`v')
	quietly generate double c`v' = cond("`v'"=="v2",0,`v')
	quietly generate double z`v' = cond(_n==2 & "`v'"=="v4",0,`v')
}
foreach m in r c z {
	quietly mkmat `m'v*, matrix(H`m')
}
matrix SR = (1,1,0,1)
matrix SC = (1,0,1,1)
matrix RM = R
matrix RM[3,1] = -1
matrix RM[4,1] = R[4,1]+R[3,1]+1
matrix CM = C
matrix CM[1,2] = -1
matrix CM[1,3] = C[1,3]+C[1,2]+1
igras_cert_says 459 "row 3 has no free cell but a nonzero exact total"       ///
	brow(R) bcol(C) ival(rv*) history(Hr) serow(SR) secol(1)
igras_cert_says 459 "column 2 has no free cell but a nonzero exact total"    ///
	brow(R) bcol(C) ival(cv*) history(Hc) serow(1) secol(SC)
igras_cert_says 459 "row 3 cannot reach the total"                           ///
	brow(RM) bcol(C) ival(v1-v4) history(H) serow(SR) secol(1)
igras_cert_says 459 "column 2 cannot reach the total"                        ///
	brow(R) bcol(CM) ival(v1-v4) history(H) serow(0) secol(SC)
local open . . . . . . . . . . . . . . . .
local low . . . . . . . 1 . . . . . . . .
local high . . . . . . . -1 . . . . . . . .
igras_cert_says 459 "contradict the sign of a cell" brow(R) bcol(C)          ///
	ival(zv*) history(Hz) serow(1) secol(1) lowerbound(`low') upperbound(`open')
igras_cert_says 459 "contradict the sign of a cell" brow(R) bcol(C)          ///
	ival(zv*) history(Hz) serow(1) secol(1) lowerbound(`open')               ///
	upperbound(`high')
matrix V = (30)
matrix W = (1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0)
igras_cert_says 198 "need at least one earlier table" brow(R) bcol(C)        ///
	ival(v1-v4) serow(1) secol(1) bsub(V) sesub(1) sub(W)
drop rv* cv* zv*
* ival(*) means the variables of the user, not the temporary ones as well.
foreach all in * _all {
	quietly igras full, brow(R) bcol(C) ival(`all') history(H) serow(1) secol(1)
	assert mreldif(e(X),F)==0
	quietly igras full, brow(R) bcol(C) ival(v1-v4) noimpute
	matrix N = e(X)
	quietly igras full, brow(R) bcol(C) ival(`all') noimpute get(w) double
	assert mreldif(e(X),N)==0
	quietly mkmat w*, matrix(W)
	assert mreldif(W,N)==0
	drop w*
}
* Rules of the manual that no saved call reaches.
foreach v of varlist v1-v4 {
	quietly generate double y`v' = cond(_n==2 & "`v'"=="v4",-`v',`v')
	quietly generate double m`v' = cond(_n==3,-`v',`v')
	quietly generate double p`v' =                                           ///
		cond(inlist(_n,1,3) & inlist("`v'","v1","v2"),.,`v')
	quietly generate double k`v' = .001*`v'
	quietly generate double q`v' = .001*p`v'
}
mata:
y = st_data(.,"yv1 yv2 yv3 yv4")
st_matrix("RY",1.1*rowsum(y))
st_matrix("CY",1.1*colsum(y))
st_matrix("HY",y:*(.9 \ 1 \ 1.1 \ 1))
y = st_data(.,"mv1 mv2 mv3 mv4")
st_matrix("RN",1.1*rowsum(y))
st_matrix("CN",1.1*colsum(y))
st_matrix("HN",y:*(.9 \ 1 \ 1.1 \ 1))
end
local open . . . . . . . . . . . . . . . .
local rest . . . . . . . . . . . . . . .
local eighth . . . . . . . 0 . . . . . . . .
* A bound of zero on the wrong side of a cell leaves no room for it.
local signs brow(RY) bcol(CY) ival(yv*) history(HY) serow(1) secol(1)
quietly igras full, `signs'
matrix E = e(X)
quietly igras full, `signs' lowerbound(0 `rest') upperbound(`eighth')
assert mreldif(e(X),E)<1e-12
igras_cert_says 459 "contradict the sign of a cell" `signs'                  ///
	lowerbound(`eighth') upperbound(`open')
igras_cert_says 459 "contradict the sign of a cell" `signs'                  ///
	lowerbound(`open') upperbound(0 `rest')
* Without an earlier table the size of the update errors is unknown: a subtotal
* or a bound that changes cells needs exact numbers.
matrix W = (1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0)
local cells brow(R) bcol(C) ival(v1-v4)
igras_cert_says 198 "need at least one earlier table" `cells'                ///
	serow(0) secol(0) bsub(V) sesub(.5) sub(W)
igras_cert_says 198 "need at least one earlier table" `cells'                ///
	serow(.5) secol(.5) bsub(V) sub(W)
igras_cert_says 198 "need at least one earlier table" `cells'                ///
	serow(.5) secol(.5) lowerbound(`open') upperbound(9 `rest')
quietly igras full, `cells' serow(0) secol(0) bsub(V) sub(W)
matrix E = e(X)
assert reldif(E[1,1]+E[1,2],30)<1e-9
quietly igras full, `cells' serow(.5) secol(.5)                              ///
	lowerbound(`open') upperbound(90 `rest')
assert e(rec_held)==0
* A complete row or column must have its older total.
matrix A5 = A
matrix A5[2,1] = A[2,1]+5
matrix B5 = B
matrix B5[1,3] = B[1,3]+5
local part brow(R) bcol(C) ival(pv*) history(H) serow(1) secol(1)
quietly igras full, `part' arow(A) acol(B)
assert !matmissing(e(X))
igras_cert_says 459 "disagree with the known cells of ival()"                ///
	`part' arow(A5) acol(B5)
* The units of a table do not matter, also if the totals are rescaled.
matrix CR = 1.02*C
matrix RK = .001*R
matrix CK = .001*CR
matrix HK = .001*H
foreach old in history "" {
	local one = cond("`old'"=="","","history(H)")
	local two = cond("`old'"=="","","history(HK)")
	quietly igras full, brow(R) bcol(CR) ival(v1-v4) `one' conflict(rescale)
	matrix E = e(X)
	quietly igras full, brow(RK) bcol(CK) ival(kv*) `two' conflict(rescale)
	matrix K = 1000*e(X)
	assert mreldif(K,E)<1e-12
}
quietly igras full, brow(R) bcol(CR) ival(pv*) conflict(rescale)
matrix E = e(X)
quietly igras full, brow(RK) bcol(CK) ival(qv*) conflict(rescale)
matrix K = 1000*e(X)
assert mreldif(K,E)<1e-6
* The balancing step ends at 1e-10, after at most 1000 sweeps, if nothing else
* is said.
matrix RB = B'
matrix CA = A'
quietly igras full, brow(RB) bcol(CA) `tables' serow(1)
matrix E = e(X)
quietly igras full, brow(RB) bcol(CA) `tables' serow(1)                      ///
	grastolerance(1e-10) grasiterations(1000)
assert mreldif(e(X),E)==0
quietly igras full, brow(RB) bcol(CA) `tables' serow(1) grastolerance(1e-6)
assert mreldif(e(X),E)>0
* Cells of one sign cannot add up to zero or to a total of the other sign.
matrix RM = R
matrix RM[3,1] = 0
matrix RM[4,1] = R[4,1]+R[3,1]
igras_cert_says 459 "row 3 cannot reach the total 0 with"                    ///
	brow(RM) bcol(C) `tables' serow(SR)
local gap = (.5-RN[3,1])/4
matrix CM = CN+J(1,4,`gap')
matrix RM = RN
matrix RM[3,1] = .5
igras_cert_says 459 "row 3 cannot reach the total .5 with"                   ///
	brow(RM) bcol(CM) ival(mv*) history(HN) serow(SR) secol(1)
* The notes count the updates and the cells at a limit.
matrix HB = 1.02*H
igras_cert_says 0 "rest on 1 earlier update instead of 3" `cells'            ///
	history(H) serow(1) secol(1)
igras_cert_says 0 "rest on 2 earlier updates instead of 3" `cells'           ///
	history(HB H) serow(1) secol(1)
igras_cert_says 0 "1 cell is at a limit" `cells' history(H)                  ///
	serow(1) secol(1) lowerbound(`open') upperbound(9 `rest')
igras_cert_says 0 "2 cells are at a limit" `cells' history(H)                ///
	serow(1) secol(1) lowerbound(`open')                                     ///
	upperbound(9 . . . . . . . . . 31 . . . . .)
* Three earlier updates are enough: then there is no note on their number.
quietly mkmat v1-v4, matrix(HX)
quietly igras full, `cells' history(HX HB H) serow(1) secol(1)
assert e(rec_updates)==3 & strpos(`"`e(rec_notes)'"',"instead of 3")==0
* A table of zeros has no errors to learn from.
clear
quietly set obs 2
quietly generate double v1 = 0
quietly generate double v2 = 0
matrix T6 = J(1,2,0)
matrix T7 = J(2,2,0)
quietly igras full, brow(T6) bcol(T6) ival(v1-v2) history(T7)
assert el(e(rec_info),1,colnumb(e(rec_info),"phi"))==0
assert `"`e(rec_notes)'"'==                                                  ///
	`""no earlier update can be judged: no standard errors""'
* The first column is called column 1.
quietly replace v1 = cond(_n==1,1,3)
quietly replace v2 = cond(_n==1,2,4)
quietly mkmat v1 v2, matrix(T7)
matrix T6 = (3,3)
matrix T8 = (-1,7)
igras_cert_says 459 "column 1 cannot reach the total -1 with"                ///
	brow(T6) bcol(T8) ival(v1-v2) history(T7)
* Grand totals of zero have no sign to compare.
quietly replace v1 = cond(_n==1,3,1)
quietly replace v2 = cond(_n==1,-1,2)
quietly mkmat v1 v2, matrix(T7)
matrix T6 = (1,-1)
matrix T8 = (2,-2)
local same the grand totals of the older table and of the new totals must have
igras_cert_says 459 "`same' the same sign"                                   ///
	brow(T6) bcol(T8) ival(v1-v2) history(T7) serow(.1) secol(.1)
quietly replace v2 = -3 in 2
quietly mkmat v1 v2, matrix(T7)
matrix T6 = (2,3)
matrix T8 = (3,2)
igras_cert_says 459 "`same' the same sign"                                   ///
	brow(T6) bcol(T8) ival(v1-v2) history(T7) serow(.1) secol(.1)
* Totals that differ by less than the tolerance of GRAS are not rescaled.
quietly replace v1 = cond(_n==1,.,3)
quietly replace v2 = cond(_n==1,3,93)
matrix T6 = (4,96)
foreach gap in 5e-9 2e-8 {
	matrix T8 = (4,96+`gap')
	quietly igras full, brow(T6) bcol(T8) ival(v1-v2) conflict(rescale)
	assert (strpos(`"`e(rec_notes)'"',"(rescaled to their mean)")>0)==       ///
		(`gap'>1e-8)
}
* Very precise information: rules that no saved case can hold.
* A cell that exact totals determine can miss its limit only by rounding.
* Then it is put there, and the total is missed by as much.
clear
quietly set obs 1
quietly generate double v1 = 1
matrix T1 = 1
local cell brow(T1) bcol(T1) ival(v1) serow(0)
quietly igras full, `cell' lowerbound(1.0000000005)
assert reldif(el(e(X),1,1),1.0000000005)<1e-13
igras_cert_says 459                                                          ///
	"no table meets the exact totals, exact subtotals and bounds"            ///
	`cell' lowerbound(1.0000005)
* If no cell of the older table is known, the update before it tells the size
* of the errors; without one it is unknown.
clear
quietly set obs 2
quietly generate double v1 = .
quietly generate double v2 = .
matrix T2 = (20,20)
matrix T3 = (8,12 \ 12,8)
matrix T4 = J(2,2,10)
matrix T5 = (1,0,0,0)
local blind brow(T2) bcol(T2) ival(v1-v2) arow(T2) acol(T2)
quietly igras full, `blind' history(T3 T4)
assert reldif(el(e(rec_info),1,colnumb(e(rec_info),"phi")),.4)<1e-12
quietly igras full, `blind' history(T3)
assert el(e(rec_info),1,colnumb(e(rec_info),"phi"))>=.
igras_cert_says 0 "phi is unknown" `blind' history(T3)
igras_cert_says 198 "need a known older cell or one more earlier table"      ///
	`blind' history(T3) sub(T5) bsub(12) sesub(.1)
igras_cert_says 0                                                            ///
	"an earlier table predicts the next one without error: phi was set to"   ///
	`blind' history(T3 T3)
* A total that is lost in the rounding of much larger ones is named.
clear
matrix S = J(3,3,.001)
matrix S[1,1] = 1e13
quietly svmat double S, names(v)
mata: st_matrix("R",rowsum(st_matrix("S")))
mata: st_matrix("C",colsum(st_matrix("S")))
capture igras full, brow(R) bcol(C) ival(v1-v3) serow(.0001) secol(.0001)
assert _rc==459

* Version 2.1: doubt, bounded weights, the note on subtotals that do not fit,
* intervals that end at a known sign.
mata:
// The numbers of the subtotals in the note with this text, 0 without it. A note
// has to name a subtotal: there is no subtotal 0.
real rowvector igras_cert_named(string scalar text)
{
	string rowvector notes
	real scalar i
	notes = tokens(st_global("e(rec_notes)"))
	for (i=1; i<=cols(notes); i++) {
		if (!strpos(notes[i],text)) continue
		assert(regexm(notes[i],
			"(for subtotal |above 50%[)]: )([1-9][0-9, ]*)"))
		return(strtoreal(tokens(subinstr(regexs(2),","," "))))
	}
	return(0)
}
real rowvector igras_cert_far()
{
	return(igras_cert_named("disagree more than the standard errors allow"))
}
// Results and notes of the last call against those of a saved case.
void igras_cert_third(string matrix saved, string scalar name)
{
	string matrix z
	igras_cert_second(saved,name)
	z = select(saved,saved[.,1]:==name)
	igras_cert_near(igras_cert_far(),
		igras_cert_table(select(z,z[.,2]:=="note_far")),0,name+", note")
	igras_cert_near(igras_cert_named("doubtful subtotals"),
		igras_cert_table(select(z,z[.,2]:=="note_doubtful")),0,
		name+", doubtful subtotals")
	igras_cert_near(strpos(st_global("e(rec_notes)"),
		"too many subtotals depend on each other")>0,
		igras_cert_table(select(z,z[.,2]:=="note_approximate")),0,
		name+", approximate probabilities")
}
end
quietly use if suite=="doubt" using `"`checks'"', clear
mata: saved = igras_cert_read(108)
mata: st_local("names",invtokens(uniqrows(saved[.,1])'))
assert `: word count `names''==108
foreach name of local names {
	mata: igras_cert_case(igras_cert_whole(saved,"`name'"),"`name'")
	quietly igras full, `opts'
	mata: igras_cert_third(saved,"`name'")
	assert "`e(rec_route)'"!=""
	display "SAVED CASE `name' reproduced"
}

* doubt is the average of its explanations, here calculated by hand.
capture program drop igras_cert_square
program igras_cert_square
	* a 4 x 4 table of 100, one earlier table and the subtotals c_sub, c_bsub,
	* c_sesub; options of igras
	drop _all
	set obs 4
	forvalues j=1/4 {
		generate double v`j' = 100
	}
	matrix c_brow = J(4,1,400)
	matrix c_h1 = J(4,4,100)+6*((1\-1\1\-1)*(1,-1,-1,1)+(1\1\-1\-1)*(1,1,-1,-1))
	igras full, brow(c_brow) bcol(c_brow) ival(v1-v4) history(c_h1)          ///
		sub(c_sub) bsub(c_bsub) sesub(c_sesub) `0'
end
capture program drop igras_cert_hand
program igras_cert_hand
	* the sum of a block of 2 x 2 cells: one or more reports, their standard
	* errors (one number for all, or one for each), options of igras
	gettoken value 0 : 0
	gettoken se 0 : 0
	mata: st_matrix("c_bsub",strtoreal(tokens(st_local("value")))')
	mata: st_matrix("c_sesub",strtoreal(tokens(st_local("se")))')
	local n = rowsof(c_bsub)
	if rowsof(c_sesub)==1 matrix c_sesub = J(`n',1,c_sesub[1,1])
	matrix c_sesub = c_sesub[1..`n',1]
	mata: st_matrix("c_sub",J(`n',1,(1,1,0,0,1,1,J(1,10,0))))
	igras_cert_square `0'
end
mata:
// d: reports less the table, g: variance of the sum for the weights, wide: that
// of its errors. Mean, variance, probabilities of each report and of the table.
// The covariance matrix of d is all+diag(own). It is almost singular if all is
// large, so its inverse and its determinant come from their formulas.
real rowvector igras_cert_by_hand(real colvector d, real colvector se,
	real rowvector share, real scalar g, real scalar wide)
{
	real matrix flags
	real colvector far, wrong, l, m, v, own
	real rowvector K, odds, w
	real scalar n, i, h, jump, more, all, part, mid
	n = rows(d)
	// Variances of the errors of wrong figures: usually a difference of ten
	// standard errors, beyond that the whole distance
	h = 1/mean(1:/(se:^2))
	far = (d:^2)-100*(g:+(se:^2))
	far = far:*(far:>0)
	wrong = (99*(g+h)):+far
	jump = 99*(g+h)+max(far)
	// Prior odds. Reports that are more than ten times less precise than the
	// table say little about it.
	odds = J(1,n,share[1]),share[2]
	odds = odds:/(1:-odds)
	odds[n+1] = odds[n+1]*min((1,10*sqrt(g/h)))^4
	// Table and report of the same sum are never both wrong.
	flags = mod(floor((0::(2^(n+1)-1))*(1:/(2:^(0..n)))),2)
	m = rowsum(flags[.,1..n]):>0
	flags = select(flags,!(m:&flags[.,n+1]))
	l = m = v = J(rows(flags),1,0)
	for (i=1; i<=rows(flags); i++) {
		own = (se:^2)+(wrong:*flags[i,1..n]')
		more = jump*flags[i,n+1]
		all = g+more
		// part, mid: total of the weights 1/own and mean of d with them
		part = sum(1:/own)
		mid = sum(d:/own)/part
		K = (all:/own)'/(1+all*part)
		l[i] = sum(flags[i,.]:*ln(odds))-
			(sum(ln(own))+ln(1+all*part)+
			sum(((d:-mid):^2):/own)+mid^2/(all+1/part))/2
		m[i] = K*d
		v[i] = (1-sum(K))^2*(wide+more)+(K:^2)*own
	}
	w = exp(l:-max(l))'
	w = w/sum(w)
	return((w*m,w*(v+m:^2)-(w*m)^2,w*flags))
}
// The last call against the average by hand. old: subtotals without doubt.
void igras_cert_average(real matrix old, real rowvector share, real scalar g,
                        real scalar wide)
{
	real matrix T
	real rowvector a
	real scalar n, mean
	T = st_matrix("e(rec_subtotals)")
	n = rows(T)
	a = igras_cert_by_hand(old[.,1]:-400,old[.,2],share,g,wide)
	igras_cert_near(T[.,(1,2,3,4,8)],old[.,(1,2,3,4,8)],0,"average, table")
	// Every cell keeps 1/10,000 of its size, so the sum is at most
	// 800 - 4*0.01.
	mean = min((400+a[1],799.96))
	igras_cert_near(T[.,5],sqrt(a[2]:+(mean:-old[.,3]):^2),1e-9,"average, se")
	igras_cert_near(T[.,9],a[3..(n+2)]',1e-9,"average, p_report")
	igras_cert_near(T[.,10],J(n,1,a[n+3]),1e-9,"average, p_table")
}
end
* the two variances: from a precise report and from a useless one
quietly igras_cert_hand 401 1 reports(gls)
matrix T = e(rec_subtotals)
scalar g = (T[1,3]-400)/(401-T[1,3])
quietly igras_cert_hand 401 1e7
matrix T = e(rec_subtotals)
scalar wide = T[1,5]^2
foreach value in 410 420 430 440 460 500 "430 430" "440 440" "440 400"       ///
	"440 360" "420 430 460" 1e4 "4e5 403" "403 4e4 398" "700 1000" {
	foreach se in 4 1 "2 5 9" 150 1e3 "1e5 4 2" "100 1 1" {
		quietly igras_cert_hand "`value'" "`se'"
		mata: old = st_matrix("e(rec_subtotals)")
		foreach share in ".02 .02" ".2 .2" ".05 .3" {
			quietly igras_cert_hand "`value'" "`se'" doubt(`share')
			mata: igras_cert_average(old,strtoreal(tokens("`share'")),       ///
				st_numscalar("g"),st_numscalar("wide"))
		}
	}
}

* doubt changes only the standard errors, and its results are kept by a replay.
mata: igras_cert_case(saved,"gross")
local opts = regexr("`opts'"," doubt\([^)]*\)","")
quietly igras full, `opts'
matrix K = e(X)
matrix V = e(se)
matrix T = e(rec_subtotals)
local before : e(matrices)
assert "`: colnames T'"=="given se_given estimate change se lower upper weight"
foreach off in doubt(0) "doubt(0 0)" {
	quietly igras full, `opts' `off'
	local stored : e(matrices)
	assert mreldif(e(X),K)==0 & mreldif(e(se),V)==0 & "`stored'"=="`before'"
}
quietly igras full, `opts' doubt
matrix D = e(rec_doubt)
matrix P = e(rec_subtotals)
matrix E = e(se)
assert mreldif(e(X),K)==0 & mreldif(E,V)>.01
assert D[1,1]==.02 & D[1,2]==.02 & "`: colnames D'"=="report table"
assert "`: colnames P'"=="`: colnames T' p_report p_table"
mata: igras_cert_near(st_matrix("P")[.,(1,2,3,4,8)],                         ///
	st_matrix("T")[.,(1,2,3,4,8)],0,"table with doubt")
foreach same in doubt(.02) "doubt(.02 .02)" "doubt doubt(.02 .02)" {
	quietly igras full, `opts' `same'
	assert mreldif(e(se),E)==0 & mreldif(e(rec_subtotals),P)==0
}
quietly igras
assert mreldif(e(se),E)==0 & mreldif(e(rec_doubt),D)==0
mata: igras_cert_near(st_matrix("e(rec_subtotals)"),st_matrix("P"),0,"replay")

* A prior share of zero rules an explanation out.
quietly igras_cert_hand 500 4 doubt(.05 0)
matrix T = e(rec_subtotals)
assert T[1,10]==0 & T[1,9]>.99 & T[1,9]<.
quietly igras_cert_hand 500 4 doubt(0 .05)
matrix T = e(rec_subtotals)
assert T[1,9]==0 & T[1,10]>.99 & T[1,10]<.

* Wrong values are explained, also without the other new options.
mata: igras_cert_case(saved,"usual")
local opts = regexr("`opts'"," doubt\([^)]*\)","")
local must doubt() must hold one or two numbers from 0 to 0.5
foreach bad in yes -.1 .51 1 ".1 .1 .1" . ".1 ." ".1 yes" {
	igras_cert_says 198 "`must'" `opts' doubt(`bad')
}
igras_cert_says 198 "`must'" ival(v*) brow(c_brow) bcol(c_bcol) doubt(2)
igras_cert_says 198 "reports() must be huber, gls or bounded"                ///
	`opts' reports(best)
* More than 10 reports of one sum, beside those of other sums and alone
foreach name in c_sub c_bsub c_sesub {
	mata: st_matrix("`name'",st_matrix("`name'")[J(11,1,1)\2\3,.])
}
local same doubt: more than 10 subtotals report the same sum of cells,
local same `same' or sums that exact totals and subtotals tie together
igras_cert_says 198 "`same'" `opts' doubt
local ten = 10*"410 "
capture noisily igras_cert_hand "`ten'410" 4 doubt
assert _rc==198 & "`e(cmd)'"==""
quietly igras_cert_hand "`ten'" 4 doubt
assert rowsof(e(rec_subtotals))==10
* The largest share that is allowed
quietly igras_cert_hand 410 4 doubt(.5)
matrix D = e(rec_doubt)
assert D[1,1]==.5 & D[1,2]==.5
* Without an uncertain subtotal there is nothing to doubt.
foreach name in no_subtotal only_exact {
	mata: igras_cert_case(saved,"`name'")
	local opts = regexr("`opts'"," doubt\([^)]*\)","")
	quietly igras full, `opts' doubt(.05 0)
	assert strpos(`"`e(rec_notes)'"',"nothing was changed")>0
	matrix D = e(rec_doubt)
	assert D[1,1]==.05 & D[1,2]==0
}

* A wrong unit does not make other figures doubtful.
foreach reports in huber gls bounded {
	quietly igras_cert_hand 403 4 doubt reports(`reports')
	matrix T = e(rec_subtotals)
	scalar right = T[1,5]
	foreach unit in 10 100 1e3 1e6 1e12 {
		quietly igras_cert_hand "`=400*`unit'' 403" 4 doubt reports(`reports')
		matrix T = e(rec_subtotals)
		assert T[1,9]>.97 & T[1,9]<. & T[2,9]<.005 & T[1,10]<.005
		if "`reports'"=="huber" assert T[1,5]<1.6*right & right<.
	}
}
* Alone it can be the report or the table, and the error has its size.
foreach value in 1e4 1e8 1e18 1e92 {
	quietly igras_cert_hand `value' 4 doubt
	mata: T = st_matrix("e(rec_subtotals)")
	mata: igras_cert_near(T[.,(9,10)],(.5,.5),1e-3,"far away, probabilities")
	mata: igras_cert_near(T[.,5]/`value',.5,.05,"far away, se")
}
* So far away that no digit of the other figures is left
drop _all
set obs 3
forvalues j=1/3 {
	generate double v`j' = 100
}
matrix c_brow = J(3,1,300)
matrix c_h1 = (108,92,100\92,108,100\100,100,100)
mata: st_matrix("c_sub",I(9)[(1\5),.])
local opts ival(v1-v3) brow(c_brow) bcol(c_brow) history(c_h1)               ///
	sub(c_sub) bsub(c_bsub) sesub(c_sesub)
matrix c_bsub = (1e16\104)
matrix c_sesub = (1\0)
local far subtotal 1 is too far from the table
igras_cert_says 459 "`far' to be used: check its value and its unit"         ///
	`opts' reports(gls)
matrix c_bsub = (1e140\104)
matrix c_sesub = (2\0)
igras_cert_says 459 "doubt: `far', check its value and its unit" `opts' doubt
quietly igras full, `opts'
matrix X = e(X)
assert reldif(X[2,2],104)<1e-8

* A very precise but wrong report cannot change an exact cell.
drop _all
set obs 2
generate double v1 = 100
generate double v2 = 100
matrix c_brow = (200\200)
matrix c_h1 = (106,94\94,106)
matrix c_sub = (1,0,0,0\1,0,0,0)
matrix c_bsub = (1e160\100)
matrix c_sesub = (1e-100\0)
local base ival(v1-v2) brow(c_brow) bcol(c_brow)
local opts `base' history(c_h1) sub(c_sub) bsub(c_bsub) sesub(c_sesub)
quietly igras full, `opts' reports(gls)
matrix X = e(X)
assert abs(X[1,1]-100)<1e-8
assert strpos(`"`e(rec_notes)'"',"most of all for subtotal 1:")>0
foreach b in -1e201 1e201 {
	matrix c_bsub = (`b'\100)
	igras_cert_says 198 "bsub() must be between -1e+200 and 1e+200" `opts'
}
igras_cert_says 198 "level() must be a number between 0 and 100"             ///
	`base' noimpute level(150)

* A trial outside the range of the computer cannot meet the bounds.
matrix c_sub = (1,0,0,0)
matrix c_bsub = (1e200)
matrix c_sesub = (0)
foreach u in 1e-106 1e-120 {
	quietly replace v1 = `u'
	quietly replace v2 = v1
	matrix c_brow = J(2,1,2*`u')
	matrix c_h1 = J(2,2,`u')
	if `u'==1e-106 {
		igras_cert_says 459                                                  ///
			"no table meets the exact totals, exact subtotals and bounds" `opts'
	}
	else {
		igras_cert_says 459 "exact subtotal 1 contradicts the totals" `opts'
	}
}

* The variance of the subtotal is close to the smallest positive number.
quietly replace v1 = 1e-156
quietly replace v2 = v1
matrix c_brow = (2e-156\2e-156)
matrix c_h1 = (1.06e-156,9.4e-157\9.4e-157,1.06e-156)
matrix c_bsub = (1e-100)
matrix c_sesub = (1e-100)
quietly igras full, `opts' doubt
matrix P = e(rec_subtotals)
assert abs(P[1,3]/1e-156-1)<1e-8
assert abs(P[1,5]/6.01082924978e-158-1)<1e-8
assert abs(P[1,9]-.00333678418465)<1e-8

* Very small prior odds for a report of a known sum.
drop _all
set obs 1
generate double v1 = 1
matrix c_one = (1)
local known ival(v1) brow(c_one) bcol(c_one) history(c_one)                  ///
	sub(c_one) sesub(1) doubt(1e-323 0)
quietly igras full, `known' bsub(1)
matrix P = e(rec_subtotals)
assert P[1,9]==0
quietly igras full, `known' bsub(39.8)
matrix P = e(rec_subtotals)
assert abs(P[1,9]-.298027213705797)<1e-8

* A zero row total fixes the other cell when one cell is at its bound.
drop _all
set obs 5
generate double v1 = 100
generate double v2 = cond(inlist(_n,2,3),100,-100)
matrix c_brow = (0\200\200\0\0)
matrix c_bcol = (500,-100)
matrix c_serow = (4\0\4\0\0)
matrix c_h1 = (105,-95\95,105\105,95\105,-95\95,-105)
matrix c_mask = (1,0,1,1,0,1,0,0,0,0)
matrix c_sub = (c_mask\c_mask\J(1,10,1)-c_mask)
matrix c_bsub = (412\367\65)
quietly igras full, ival(v1-v2) brow(c_brow) bcol(c_bcol) history(c_h1)      ///
	serow(c_serow) sub(c_sub) bsub(c_bsub) sesub(1e-12) reports(bounded)
matrix X = (83.5,-83.5\100,100\116.5,83.5\100,-100\100,-100)
assert mreldif(X,e(X))<1e-10

* A redundant exact subtotal must not cost the small block its digits.
drop _all
set obs 4
generate double v1 = _n<=2
generate double v2 = v1
generate double v3 = 0
generate double v4 = 0
matrix c_L = J(3,16,0)
matrix c_L[1,1] = 1
matrix c_L[1,11] = 1
matrix c_L[2,1] = 1
matrix c_L[3,11] = 1
foreach p in 39 40 41 48 200 {
	scalar c_u = 2^(-`p')
	quietly replace v3 = c_u*(_n>2)
	quietly replace v4 = v3
	matrix c_brow = (2\2\2*c_u\2*c_u)
	mkmat v1-v4, matrix(c_h1)
	matrix c_b = 1.125*(1+c_u\1\c_u)
	foreach ix in "1,2,3" "3,1,2" "1,2,3,3" {
		mata: st_matrix("c_sub",st_matrix("c_L")[(`ix'),.])
		mata: st_matrix("c_bsub",st_matrix("c_b")[(`ix'),.])
		quietly igras full, ival(v1-v4) brow(c_brow) bcol(c_brow)            ///
			history(c_h1) sub(c_sub) bsub(c_bsub) sesub(0) level(90)
		matrix X = e(X)
		assert abs(X[1,1]-1.125)<1e-8
		assert abs(X[3,3]/c_u-1.125)<1e-8
	}
}
scalar drop c_u

* Two sums of four cells whose errors are independent.
capture program drop igras_cert_two
program igras_cert_two
	args b u se only
	drop _all
	set obs 4
	forvalues j=1/4 {
		generate double v`j' = 100*`u'
	}
	matrix c_brow = J(4,1,400*`u')
	matrix c_h1 = J(4,4,100)
	matrix c_h1[1,1] = (108,92\92,108)
	matrix c_h1 = `u'*c_h1
	matrix c_sub = (1,1,0,0,1,1,0,J(1,9,0)\0,1,1,0,0,1,1,J(1,9,0))
	matrix c_bsub = `u'*(`b'\403)
	matrix c_sesub = `u'*(`se'\4)
	if "`only'"=="alone" {
		matrix c_sub = c_sub[2,1...]
		matrix c_bsub = c_bsub[2,1]
		matrix c_sesub = c_sesub[2,1]
	}
	local opts ival(v1-v4) brow(c_brow) bcol(c_brow) history(c_h1)           ///
		sub(c_sub) bsub(c_bsub) sesub(c_sesub) doubt
	if "`only'"=="far" {
		igras_cert_says 459 "doubt: subtotal 1 is too far from the table,"   ///
			`opts'
	}
	else if "`only'"=="large" {
		igras_cert_says 459                                                  ///
	"doubt: the standard error of subtotal 1 is too large for the table,"    ///
			`opts'
	}
	else igras full, `opts'
end
quietly igras_cert_two 0 1 4 alone
mata: T = st_matrix("e(rec_subtotals)")
mata: right = (401.5,sqrt(T[1,5]^2+1.5^2),T[1,(9,10)])
foreach u in 1 1e-6 {
	foreach p of numlist 4 6 9 12/24 40 60 {
		quietly igras_cert_two 1e`p' `u' 4
		mata: T = st_matrix("e(rec_subtotals)")
		mata: igras_cert_near((T[2,(3,5)]/`u',T[2,(9,10)]):/right,           ///
			J(1,4,1),1e-6,"another sum")
	}
}
quietly igras_cert_two 1e115 1e-20 4 far
quietly igras_cert_two 440 1e-20 1e115 large
quietly igras_cert_two 440 1 4
mata: right = st_matrix("e(rec_subtotals)")
foreach u in 1e-90 1e-80 1e77 1e90 {
	quietly igras_cert_two 440 `u' 4
	mata: T = st_matrix("e(rec_subtotals)")
	foreach i in 3 5 9 10 {
		mata: igras_cert_near(T[.,`i']/(`i'<9 ? `u' : 1),right[.,`i'],       ///
			1e-9,"unit `u', column `i'")
	}
}
program drop igras_cert_two

* A report of a sum that an exact subtotal determines.
drop _all
set obs 3
mata:
A = (10,41,17\23,12,31\37,29,13)
st_matrix("c_brow",rowsum(A))
st_matrix("c_bcol",colsum(A))
A = A:*(1.1,.95,1\.9,1.05,.9\1,1.1,1.05)
st_matrix("c_h1",A)
st_store(.,st_addvar("double",("v1","v2","v3")),A)
end
local opts ival(v1-v3) brow(c_brow) bcol(c_bcol) history(c_h1)               ///
	sub(c_sub) bsub(c_bsub) sesub(c_sesub) doubt
matrix c_sub = (1,1,0,1,1,0,0,0,0\0,1,1,0,1,1,0,0,0)
matrix c_bsub = (86\104)
matrix c_sesub = (0\3)
quietly igras full, `opts'
mata: right = st_matrix("e(rec_subtotals)")[2,(5,9,10)]
matrix c_sub = (c_sub[1,1...]\c_sub)
matrix c_sesub = (0\2\3)
foreach p of numlist 4 6 9 12/20 40 60 {
	matrix c_bsub = (86\1e`p'\104)
	quietly igras full, `opts'
	mata: T = st_matrix("e(rec_subtotals)")
	mata: igras_cert_near(T[3,(5,9,10)]:/right,J(1,3,1),1e-6,"known sum")
}

* An exact subtotal has zero standard error even beside a gross error.
forvalues j=1/3 {
	quietly replace v`j' = 100
}
matrix c_brow = J(3,1,300)
matrix turn = 12*(0,-1,1\0,1,-1\0,-1,1)
matrix c_h1 = J(3,3,100)+turn
matrix c_h2 = J(3,3,100)-turn
matrix c_sub = (1,1,1,J(1,6,0)\J(1,7,0),1,0)
matrix c_sesub = (10\0)
foreach p in 0 6 14 20 {
	matrix c_bsub = (300*1e`p'\100)
	quietly igras full, ival(v1-v3) brow(c_brow) bcol(c_brow) serow(20)      ///
		secol(20) history(c_h1 c_h2 c_h1 c_h2) sub(c_sub) bsub(c_bsub)       ///
		sesub(c_sesub) doubt
	matrix T = e(rec_subtotals)
	assert T[2,5]==0 & abs(T[2,3]-100)<1e-7
}

* Exact subtotals of very different sizes, including repeated sums.
drop _all
set obs 4
mata:
A = J(4,4,0)
A[1..2,1..2] = J(2,2,100)
A[3..4,3..4] = J(2,2,1e-13)
st_store(.,st_addvar("double",("v1","v2","v3","v4")),A)
st_matrix("c_brow",rowsum(A))
st_matrix("c_h1",A:*(J(2,2,1)#(1.05,.95\.95,1.05)))
L = J(4,16,0)
L[1,(1,11)] = (1,1)
L[2,1] = 1
L[3..4,11] = (1\1)
st_matrix("c_sub",L)
end
matrix c_bsub = (103+1.02e-13\103\1.02e-13\1.02e-13)
quietly igras full, ival(v1-v4) brow(c_brow) bcol(c_brow) history(c_h1)      ///
	sub(c_sub) bsub(c_bsub) sesub(0)
mata: X = st_matrix("e(X)")
mata: igras_cert_near(X[1..2,1..2],(103,97\97,103),1e-9,"large cells")
mata: igras_cert_near(X[3..4,3..4]/1e-13,(1.02,.98\.98,1.02),1e-9,"small cells")

* A report that says little changes little.
quietly igras_cert_hand 410 1e7
mata: alone = st_matrix("e(rec_subtotals)")[.,5]
foreach se in 1e3 1e5 1e9 {
	foreach value in 300 410 1000 {
		quietly igras_cert_hand `value' `se' doubt
		mata: T = st_matrix("e(rec_subtotals)")
		mata: assert(T[1,10]<1e-6)
		mata: igras_cert_near(T[.,5],alone,1e-3,"a report that says little")
	}
}

* bounded: the force of a subtotal is at most limit/s with limit = min(1.345,
* 1.96 s sqrt(h)), where h is its own element of the inverse of all variances.
* All cells are equal, so that the covariance matrix V of the table is known.
mata:
void igras_cert_bounded(real matrix L, real colvector b, real colvector s,
                        real matrix V, real scalar smaller)
{
	real colvector x, limit, r
	real matrix T
	x = colshape(st_matrix("e(X)"),1)
	limit = 1.96*s:*sqrt(diagonal(invsym(L*V*L'+diag(s:^2))))
	limit = rowmin((J(rows(s),1,1.345),limit))
	smaller = smaller+sum(limit:<1.344)
	r = (b-L*x):/s
	igras_cert_near(x,
		100:+V*(L'*(rowmin((rowmax((r,-limit)),limit)):/s)),1e-7,"bounded")
	T = st_matrix("e(rec_subtotals)")
	igras_cert_near(T[.,8],rowmin((J(rows(s),1,1),limit:/abs(r))),1e-7,
	                "bounded, weights")
}
V = I(4):-1/4
V = 72*(V#V)
smaller = 0
end
forvalues k=1/40 {
	mata: L = mod(7919*`k':+20011*(1::5),65535):+1
	mata: L = mod(floor(L*(1:/(2:^(0..15)))),2)
	mata: s = (1 \ 3 \ 8 \ 20 \ .5)[1:+mod(`k':+3*(1::5),5)]
	mata: b = 100*rowsum(L):*                                                ///
		(1 \ 1.02 \ .9 \ 1.1 \ .97)[1:+mod(`k'*(1::5)+(1::5),5)]
	mata: st_matrix("c_sub",L)
	mata: st_matrix("c_bsub",b)
	mata: st_matrix("c_sesub",s)
	quietly igras_cert_square reports(bounded)
	assert reldif(e(rec_phi),.72)<1e-12 & e(rec_held)==0
	assert "`e(rec_reports)'"=="bounded"
	mata: igras_cert_bounded(L,b,s,V,smaller)
}
mata: assert(smaller>40)

* The note comes at its limit: for one subtotal d^2/(g + s^2) = 3.84.
scalar edge = sqrt(3.84*(g+16))
foreach part in .999 1.001 -1.001 {
	quietly igras_cert_hand `=400+`part'*edge' 4
	mata: assert(igras_cert_far()==(`part'!=.999))
}
foreach reports in huber gls bounded {
	quietly igras_cert_hand "400 480" 4 reports(`reports')
	mata: assert(igras_cert_far()==2)
}
* An exact subtotal counts, too.
quietly igras_cert_hand `=400+1.001*sqrt(3.84*g)' 0
mata: assert(igras_cert_far()==1)

* Intervals of the cells do not cross a known sign. A table that changed a lot
* since the earlier one has wide intervals.
clear
input double(v1 v2 v3)
20 90 -40
10 -45 100
-4 12 15
end
mata:
x = st_data(.,"v1 v2 v3")
st_matrix("c_brow",1.1*rowsum(x))
st_matrix("c_bcol",1.1*colsum(x))
st_matrix("c_h1",x:*(.4,1.6,1.5 \ 1.9,.5,.7 \ 1.8,.6,1.7))
end
local opts ival(v1-v3) brow(c_brow) bcol(c_bcol) history(c_h1) level(90)
quietly igras full, `opts'
mata:
x = colshape(st_matrix("e(X)"),1)
wide = invnormal(.95)*colshape(st_matrix("e(se)"),1)
assert(any((x:>0):&(x:<wide)) & any((x:<0):&(-x:<wide)) & any(abs(x):>wide))
low = rowmax((x-wide,(x:>0):*0:+(x:<0):*(x-wide)))
high = rowmin((x+wide,(x:<0):*0:+(x:>0):*(x+wide)))
igras_cert_near(colshape(st_matrix("e(lower)"),1),low,1e-12,"lower")
igras_cert_near(colshape(st_matrix("e(upper)"),1),high,1e-12,"upper")
// Totals and subtotals can be of either sign.
T = st_matrix("e(rec_rows)")
igras_cert_near(T[.,7]-T[.,3],T[.,3]-T[.,6],1e-12,"interval, rows")
// The bounds of the user hold as well.
st_local("low",invtokens(strofreal((x-.5*wide)',"%21.0g")))
st_local("high",invtokens(strofreal((x+.7*wide)',"%21.0g")))
end
quietly igras full, `opts' lowerbound(`low') upperbound(`high')
mata: igras_cert_near(colshape(st_matrix("e(X)"),1),x,1e-9,"inside the bounds")
mata: igras_cert_near(colshape(st_matrix("e(lower)"),1),                     ///
	rowmax((low,x-.5*wide)),1e-9,"lower, bounds")
mata: igras_cert_near(colshape(st_matrix("e(upper)"),1),                     ///
	rowmin((high,x+.7*wide)),1e-9,"upper, bounds")

* The printed text shows the doubt, also after a replay.
tempfile messages
local width = c(linesize)
set linesize 255
foreach option in doubt "" {
	quietly log using "`messages'", text replace name(messages)
	igras_cert_hand 440 4 `option'
	igras
	quietly log close messages
	mata: lines = cat(st_local("messages"))
	mata: assert(sum(strpos(lines,"Doubt: prior shares .02, .02; largest " + ///
		"probability of a wrong report .485, of a wrong sum of the table " + ///
		".485"):>0)==2*("`option'"=="doubt"))
	mata: assert(sum(strpos(lines,"Doubt:"):>0)==2*("`option'"=="doubt"))
	mata: assert(any(strpos(lines,"doubtful subtotals (report or"):>0)==     ///
		("`option'"=="doubt"))
}
set linesize `width'
display "iGRAS certification passed"
