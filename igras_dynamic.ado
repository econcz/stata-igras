*! version 2.3.0  29dec2026  I I Bolotov
version 16.0
quietly findfile igras_bayes.mata
include "`r(fn)'"
program define igras_dynamic, rclass
	version 16.0
	syntax , IVAL(name) BROW(string) BCOL(string) [HISTORY(name)             ///
		GROUPS(string) DISCOUNT(string) INNOVATION(string)                   ///
		INDIVIDUAL(string) POOLED(string) ROBUST(string) RESERVE(string)     ///
		TABLES(name) PROB(string) MUTABLE(string) MOVES(name) SUB(name)      ///
		BSUB(string) SESUB(string) SOURCE(string) PBAD(string)               ///
		BADSCALE(string) RHO(string) QUERY(name) RESOLUTION(string)          ///
		MISTAKE(string) COST(string) LEVEL(string) REDUCED(name)]
	if "`tables'"=="" & "`reduced'"=="" {
		tempname block
		matrix `block' = (33,33)
		local reduced `block'
	}
	local fields x mean sd lower upper expected_wape drift forecast_sd hyper ///
		candidates weights sources opened closed flipped acquisition
	tempname out_reduction
	foreach k of local fields {
		tempname out_`k'
	}
	mata: _id_main()
	foreach k of local fields {
		capture confirm matrix `out_`k''
		if !_rc return matrix `k' = `out_`k''
	}
end

mata:
struct _id_fit {
	real colvector drift, sd, last, hyper, u, labels
	real scalar v
}

real matrix _id_rows(string scalar key, real scalar n)
{
	real matrix x
	x = _ib_get(key, J(0, n, 0))
	_ib_ok(cols(x)==n & !hasmissing(x), "Invalid matrix")
	return(x)
}

real colvector _id_keys(real colvector x)
{
	real scalar i
	real colvector k
	k = J(0, 1, 0)
	for (i=1;i<=rows(x);i++) if (!any(k:==x[i])) k = k \ x[i]
	return(k)
}

real scalar _id_sd(string scalar key, real scalar unit, real scalar positive)
{
	real scalar a
	if (st_local(key)=="") return(.)
	a = _ib_vec(key, ., 1, 0)/unit
	_ib_ok(a>=0 & (!positive | a>0), "Invalid prior scale")
	return(a)
}

// The cells of a group share one random effect. Compute its variance
// separately from that of the individual changes.
struct _id_fit scalar _id_learn(real matrix H, real colvector group,
	real scalar discount, real scalar unit)
{
	struct _id_fit scalar f
	real matrix D
	real scalar n, t, a, j, ng, e, r, ss, alpha, sigma, tau, kappa, fallback,
		den, rest
	real colvector idx, w, d, m, z, beta, left
	n = cols(H)
	t = rows(H)-1
	f.labels = _id_keys(group)
	ng = rows(f.labels)
	fallback = .1*sum(abs(H[t+1, .]))/n
	sigma = _id_sd("innovation", unit, 1)
	tau = _id_sd("individual", unit, 0)
	kappa = _id_sd("pooled", unit, 0)
	a = e = 0
	d = f.last = J(n, 1, 0)
	if (t) {
		D = H[2..(t+1), .]-H[1..t, .]
		f.last = D[t, .]'
		w = discount:^((t-1)::0)
		a = sum(w)
		d = D'w/a
	}
	if (sigma==.) {
		sigma = 0
		if (t>1) {
			den = 2*(w[2..t, 1]'runningsum(w[1..(t-1), 1]))/a
			sigma = sqrt((w'rowsum((D:-d'):^2))/(n*den))
		}
		if (sigma<=1e-10*fallback | sigma>=.) sigma = fallback
	}
	ss = 0
	m = z = J(ng, 1, 0)
	for (j=1;j<=ng;j++) {
		idx = _ib_ix(group:==f.labels[j])
		m[j] = rows(idx)
		z[j] = sum(d[idx, 1])/m[j]
		ss = ss+sum((d[idx, 1]:-z[j]):^2)
	}
	if (t) e = sigma^2/a
	if (tau==.) tau = sqrt(max((0, ss/max((1, n-ng))-e)))
	r = e+tau^2
	if (kappa==.) kappa = sqrt(max((0, sum(z:^2-r:/m)/ng)))
	alpha = t ? tau^2/r : 0
	beta = t ? (m*kappa^2):/(r:+(m*kappa^2)) : J(ng, 1, 0)
	rest = t ? e/r : 1
	left = t ? r:/(r:+(m*kappa^2)) : J(ng, 1, 1)
	f.v = sigma^2+rest*tau^2
	f.u = rest^2*left*kappa^2
	f.drift = f.sd = J(n, 1, 0)
	for (j=1;j<=ng;j++) {
		idx = _ib_ix(group:==f.labels[j])
		f.drift[idx, 1] = alpha*d[idx, 1]:+rest*beta[j]*z[j]
		f.sd[idx, 1] = J(rows(idx), 1, sqrt(f.v+f.u[j]))
	}
	f.hyper = (sigma\tau\kappa\a\alpha)
	return(f)
}

real colvector _id_score(real matrix Y, real colvector group,
	struct _id_fit scalar f)
{
	real matrix R, X
	real scalar j, m
	real colvector z, score
	R = Y:-f.drift'
	score = J(rows(Y), 1, 0)
	for (j=1;j<=rows(f.labels);j++) {
		X = R[., _ib_ix(group:==f.labels[j])]
		m = cols(X)
		z = rowsum(X)/m
		score = score-.5*(rowsum((X:-z):^2)/f.v+m*z:^2/(f.v+m*f.u[j]))
	}
	return(score)
}

real matrix _id_candidates(real scalar nr, real scalar nc, real colvector v,
	real scalar unit, struct _id_fit scalar f)
{
	real scalar j, q
	real colvector s, ii, jj
	real rowvector y
	real matrix T, A, D, M, B
	T = J(0, rows(v), 0)
	D = (J(rows(v), 1, 0), f.drift, f.last)
	for (j=1;j<=3;j++) {
		s = sign(v):*rowmax((.05*abs(v), sign(v):*(v+D[., j])))
		A = colshape(unit*s, nc)
		_ib_reduced(A, B=.)
		y = colshape(B, 1)'
		if (!rows(T)) T = y
		else if (min(rowmax(abs(T:-y)))>1e-10*unit) T = T \ y
	}
	M = _ib_get("moves", J(0, 5, 0))
	_ib_ok(cols(M)==5 & !hasmissing(M), "Invalid move")
	for (j=1;j<=rows(M);j++) {
		ii = M[j, 1..2]'
		jj = M[j, 3..4]'
		q = M[j, 5]
		_ib_ok(all((ii\jj):==floor(ii\jj)) & min(ii\jj)>=1 & max(ii)<=nr &
			max(jj)<=nc & ii[1]!=ii[2] & jj[1]!=jj[2] & q!=0, "Invalid move")
		A = colshape(T[1, .], nc)
		B = A[ii, jj]+(q, -q \ -q, q)
		A[ii, jj] = B:*(abs(B):>=1e-13*abs(q))
		T = T \ colshape(A, 1)'
	}
	return(T)
}

// All reports from a source have the same error state. Take their
// joint density before averaging over the two states.
real colvector _id_update(real matrix T, real colvector p, real matrix S,
	real colvector b, real colvector se, real colvector logbase,
		real colvector historycost)
{
	real scalar k, j, t, m, r, l
	real matrix flag, X, R
	real colvector ids, keys, bad, scale, rho, lp, i, keep, counts, z, q, small,
		a, h, peak, den, w
	real colvector penalty, lost, term, total
	k = rows(T)
	ids = _ib_vec("source", rows(S) ? 1::rows(S) : J(0, 1, 0), rows(S), 0)
	_ib_ok(!any(ids:<1) & !any(ids:!=floor(ids)), "Invalid group labels")
	keys = _id_keys(ids[_ib_ix(se:>0), 1])
	l = rows(keys)
	bad = _ib_vec("pbad", .02, l, 1)
	scale = _ib_vec("badscale", 10, l, 1)
	rho = _ib_vec("rho", 0, l, 1)
	_ib_ok(!any(bad:<0) & !any(bad:>1) & !any(scale:<1), "Invalid reliability")
	flag = J(k, l, 0)
	counts = J(l, 1, 0)
	lp = logbase
	penalty = historycost
	lost = J(k, 1, 0)
	for (j=1;j<=l;j++) {
		i = _ib_ix((se:>0):&(ids:==keys[j]))
		X = (S[i, .], b[i, 1], se[i, 1])
		keep = 1
		for (t=2;t<=rows(i);t++) {
			if (!any(rowsum(X[keep, .]:!=X[t, .]):==0)) keep = keep \ t
		}
		i = i[keep, 1]
		counts[j] = m = rows(i)
		r = rho[j]
		_ib_ok(abs(r)<1 & 1+(m-1)*r>0, "Invalid source correlation")
		R = (b[i, 1]:-S[i, .]*T'):/se[i, 1]
		z = colsum(R)'/m
		q = .5*(colsum((R:-z'):^2)'/(1-r)+m*z:^2/(1+(m-1)*r))
		small = bad[j]==0 ? q : q/scale[j]^2
		term = rowmax((J(k, 1, 0), small:-min(small[_ib_ix(p:>0), 1])))
		total = penalty+term
		_ib_ok(!hasmissing(total), "Source outside numerical range")
		lost = lost+((rowmax((penalty, term))-total)+rowmin((penalty, term)))
		penalty = total
		a = bad[j]==1 ? J(k, 1, -1e300) : ln1p(-bad[j]):-(q-small)
		h = J(k, 1, bad[j]==0 ? -1e300 : ln(bad[j])-m*ln(scale[j]))
		peak = rowmax((a, h))
		_ib_ok(!hasmissing(q) & !hasmissing(peak),
			"Source outside numerical range")
		den = exp(a-peak)+exp(h-peak)
		flag[., j] = exp(h-peak):/den
		lp = lp+(peak:-max(peak[_ib_ix(p:>0), 1]))+ln(den)
	}
	i = _ib_ix(p:>0)
	lp = lp-((penalty:-min(penalty[i, 1]))+lost)
	w = J(k, 1, 0)
	w[i, 1] = exp(lp[i, 1]:-max(lp[i, 1]))
	w = w/sum(w)
	if (l) _ib_put("sources", (keys, counts, bad, flag'w))
	return(w)
}

// For each possible reading, choose the table again. Weight the
// resulting losses by the probabilities of the readings.
void _id_acquire(struct _ib_post scalar post, struct _ib_hard scalar h,
	real scalar risk, real scalar unit)
{
	struct _ib_post scalar trial
	struct _ib_result scalar R
	real scalar i, j, t, g, m, anchor, loss, gain
	real matrix Q, out
	real colvector width, err, price, y, idx, bins, q
	Q = _id_rows("query", cols(post.T))
	m = rows(Q)
	if (!m) return
	_ib_ok(all((Q:==0):|(Q:==1)) & min(rowsum(Q))>0, "Invalid query mask")
	width = _ib_vec("resolution", 0, m, 1)/unit
	err = _ib_vec("mistake", 0, m, 1)
	price = _ib_vec("cost", 1, m, 1)
	_ib_ok(min(width)>=0 & min(err)>=0 & max(err)<=1 & min(price)>0,
		"Invalid query controls")
	out = J(m, 5, 0)
	trial.T = post.T
	for (i=1;i<=m;i++) {
		y = post.T*Q[i, .]'
		if (width[i]>0) y = floor(y/width[i]:+.5:+1e-12)
		bins = J(rows(y), 1, 0)
		g = anchor = loss = 0
		idx = order(y, 1)
		for (t=1;t<=rows(y);t++) {
			j = idx[t]
			if (post.w[j]<=0) continue
			if (!g | y[j]>anchor+1e-10) {
				g++
				anchor = y[j]
			}
			bins[j] = g
		}
		for (j=1;j<=g;j++) {
			q = post.w:*((1-err[i])*(bins:==j):+err[i]/g)
			trial.w = q/sum(q)
			R.stats = post.T'trial.w
			_ib_decide(trial, h, R)
			loss = loss+sum(q)*R.risk[1]
		}
		_ib_ok(loss<=risk+1e-8, "Negative information value")
		gain = max((0, risk-loss))
		out[i, 1..4] = (g, loss, gain, gain/price[i])
	}
	for (i=1;i<=m;i++) out[i, 5] = 1+sum(out[., 4]:>out[i, 4]+1e-10)
	_ib_put("acquisition", out)
}

void _id_main()
{
	struct _id_fit scalar f
	struct _ib_hard scalar h
	struct _ib_post scalar post
	struct _ib_result scalar R
	real scalar nr, nc, n, k, j, unit, discount, robust, reserve, level
	real matrix V, H, T, S, C, Y, terms
	real colvector v, r, c, group, change, b, se, ix, ok, p, score, model,
		prior, w, live, logbase, ml, penalty, good, top
	V = _ib_get("ival", .)
	_ib_ok(!hasmissing(V), "Invalid table")
	nr = rows(V)
	nc = cols(V)
	n = nr*nc
	unit = max(abs(V))
	_ib_ok(unit>0, "Zero baseline")
	v = colshape(V, 1)/unit
	discount = _ib_vec("discount", .9, 1, 0)
	robust = _ib_vec("robust", .05, 1, 0)
	level = _ib_vec("level", .95, 1, 0)
	reserve = _ib_vec("reserve", 0, 1, 0)
	_ib_ok(discount>0 & discount<=1 & robust>=0 & robust<=1 & reserve>=0 &
		reserve<=1 & level>0 & level<1, "Invalid controls")
	r = _ib_vec("brow", ., nr, 0)
	c = _ib_vec("bcol", ., nc, 0)
	H = _id_rows("history", n)/unit \ v'
	group = _ib_vec("groups", J(n, 1, 1), n, 0)
	_ib_ok(min(group)>=1 & all(group:==floor(group)), "Invalid group labels")
	change = _ib_vec("mutable", J(n, 1, 0), n, 0)
	_ib_ok(all((change:==0):|(change:==1)), "Invalid mutable mask")
	f = _id_learn(H, group, discount, unit)
	if (st_local("tables")=="") T = _id_candidates(nr, nc, v, unit, f)
	else {
		_ib_ok(st_local("reduced")=="" & st_local("moves")=="",
			"Moves and reduced require automatic tables")
		T = _id_rows("tables", n)
	}
	k = rows(T)
	S = _id_rows("sub", n)
	j = rows(S)
	_ib_ok(k*n<=3000000 & (nr+nc+j)*n<=32000000, "Design too large")
	_ib_ok(min(rowsum(abs(T)))>0, "Zero candidate")
	_ib_ok(all((sign(T):==sign(v)'):|(change':==1)),
		"Undeclared structural change")
	_ib_ok(!any((S:!=0):&(S:!=1)) & !any(rowsum(S):==0), "Invalid report mask")
	b = _ib_vec("bsub", J(0, 1, 0), j, 0)
	se = _ib_vec("sesub", 0, j, 1)
	_ib_ok(!any(se:<0), "Invalid report error")
	C = (I(nr)#J(1, nc, 1)) \ (J(1, nr, 1)#I(nc))
	Y = T/unit
	_ib_ok(max(abs(Y*C':-(r\c)'/unit))<=1e-10, "Inconsistent margins")
	ix = _ib_ix(se:==0)
	h.C = C \ S[ix, .]
	h.b = (r\c\b[ix, 1])/unit
	ok = rowmax(abs(Y*h.C':-h.b')):<=1e-10
	p = _ib_vec("prob", J(k, 1, 1), k, 0)
	_ib_ok(min(p)>=0 & any(ok:&(p:>0)), "No feasible prior")
	// Retain every feasible positive weight through the source update.
	live = ok:&(p:>0)
	good = _ib_ix(live)
	logbase = ln(p:*ok)
	logbase = logbase:-max(logbase[good, 1])
	logbase = logbase:-ln(sum(exp(logbase[good, 1])))
	p = J(k, 1, 0)
	p[good, 1] = exp(logbase[good, 1])
	score = rows(H)>1 ? _id_score((T:-colshape(V, 1)')/unit, group, f) : J(k, 1,
		0)
	_ib_ok(!hasmissing(score), "History outside numerical range")
	penalty = rowmax((J(k, 1, 0), max(score[good, 1]):-score))
	ml = logbase-penalty
	ml = ml:-max(ml[good, 1])
	ml = ml:-ln(sum(exp(ml[good, 1])))
	model = J(k, 1, 0)
	model[good, 1] = exp(ml[good, 1])
	if (!robust & !reserve) prior = model
	else {
		terms = J(rows(good), 3, -1e300)
		if (reserve<1 & robust<1) terms[., 1] = ml[good, 1]:+(ln1p(-reserve)+
			ln1p(-robust))
		if (reserve<1 & robust>0) terms[., 2] = logbase[good,
			1]:+(ln1p(-reserve)+ln(robust))
		if (reserve>0) terms[., 3] = J(rows(good), 1, ln(reserve)-ln(rows(
			good)))
		top = rowmax(terms)
		logbase[good, 1] = top+ln(rowsum(exp(terms:-top)))
		prior = J(k, 1, 0)
		prior[good, 1] = exp(logbase[good, 1])
		penalty = J(k, 1, 0)
	}
	w = _id_update(T, live, S, b, se, logbase, penalty)
	h.lo = -1e300*((change:==1):|(v:<0))
	h.hi =  1e300*((change:==1):|(v:>0))
	post.T = Y
	post.w = w
	R.stats = _ib_moments(Y, w, level)
	_ib_decide(post, h, R)
	_ib_put("x", colshape(unit*R.x, nc))
	for (j=1;j<=4;j++) _ib_put(tokens("mean sd lower upper")[j],
		colshape(unit*R.stats[., j], nc))
	_ib_put("expected_wape", R.risk)
	_ib_put("drift", colshape(unit*f.drift, nc))
	_ib_put("forecast_sd", colshape(unit*f.sd, nc))
	_ib_put("hyper", f.hyper:*(unit\unit\unit\1\1))
	_ib_put("candidates", T)
	_ib_put("weights", (p, model, prior, w))
	_ib_put("opened", colshape(w'((v':==0):&(T:!=0)), nc))
	_ib_put("closed", colshape(w'((v':!=0):&(T:==0)), nc))
	_ib_put("flipped", colshape(w'((sign(v)':*sign(T)):<0), nc))
	_id_acquire(post, h, R.risk[1], unit)
}
end
