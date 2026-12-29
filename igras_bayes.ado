*! version 2.3.0  29dec2026  I I Bolotov
program define igras_bayes, rclass
	version 16.0
	syntax , IVAL(name) BROW(string) BCOL(string) [AROW(string)              ///
		ACOL(string) SEROW(string) SECOL(string) SUB(name) BSUB(string)      ///
		SESUB(string) HISTORY(name) BOUNDS(name) ZERODIAGONAL(string)        ///
		SOURCE(string) REPORTID(string) PBAD(string) PBADCHANGE(string)      ///
		BADSCALE(string) RHO(string) CORRELATION(namelist) TABLES(name)      ///
		PROB(string) CHANGED(string) MEAN(string) SD(string) SHIFT(string)   ///
		INFLATION(string) PCHANGE(string) DIRECTIONS(name) ORDER(string)     ///
		LEVEL(string) KEEP(string) SCALABLE(string) REDUCED(string)          ///
		PREDICTIONONLY]
	if "`predictiononly'"!="" {
		if "`reduced'"=="" exit 198
		foreach k in serow secol sub bsub sesub history bounds source        ///
			reportid pbad                                                    ///
			pbadchange badscale rho correlation tables prob changed mean sd  ///
				shift                                                        ///
			inflation pchange directions order level keep scalable {
			if "``k''"!="" exit 198
		}
	}
	tempname work hold br bc ar ac
	_estimates hold `hold', restore nullok
	frame create `work'
	local nh = 0
	if "`history'"!="" local nh = rowsof(`history')
	local past
	forvalues j=1/`nh' {
		tempname h
		local past `past' `h'
	}
	frame `work': mata: _ib_prepare()
	if "`reduced'"=="" | "`history'"!="" {
		frame `work': quietly igras full, ival(v*) brow(`br') bcol(`bc')     ///
			serow(0) `older'
	}
	local fields x mean sd lower upper prediction x_seed expected_wape       ///
		totals                                                               ///
		sources source_keys counted_as source scenarios support probability  ///
		regime errors p_change prior_change copies approximate level reduction
	foreach k of local fields {
		tempname out_`k'
	}
	mata: _ib_main()
	foreach k of local fields {
		capture confirm matrix `out_`k''
		if !_rc {
			if inlist("`k'","p_change","prior_change","copies",              ///
				"approximate","level") {
				return scalar `k' = `out_`k''[1,1]
			}
			else return matrix `k' = `out_`k''
		}
	}
end

version 16.0
quietly findfile igras_bayes.mata
include "`r(fn)'"
