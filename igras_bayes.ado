*! version 2.2.0  29dec2026  I I Bolotov
program define igras_bayes, rclass
    version 16.0
    syntax , IVAL(name) BROW(string) BCOL(string) [AROW(string) ACOL(string) ///
        SEROW(string) SECOL(string) SUB(name) BSUB(string) SESUB(string) ///
        HISTORY(name) BOUNDS(name) ZERODIAGONAL(string) SOURCE(string) ///
        REPORTID(string) PBAD(string) PBADCHANGE(string) BADSCALE(string) ///
        RHO(string) CORRELATION(namelist) TABLES(name) PROB(string) ///
        CHANGED(string) MEAN(string) SD(string) SHIFT(string) ///
        INFLATION(string) PCHANGE(string) DIRECTIONS(name) ORDER(string) ///
        LEVEL(string) KEEP(string) SCALABLE(string) REDUCED(string) PREDICTIONONLY]
    if "`predictiononly'"!="" {
        if "`reduced'"=="" exit 198
        foreach k in serow secol sub bsub sesub history bounds source reportid pbad ///
            pbadchange badscale rho correlation tables prob changed mean sd shift ///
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
        frame `work': quietly igras full, ival(v*) brow(`br') bcol(`bc') serow(0) `older'
    }
    local fields x mean sd lower upper prediction x_seed expected_wape totals ///
        sources source_keys counted_as source scenarios support probability ///
        regime errors p_change prior_change copies approximate level reduction
    foreach k of local fields {
        tempname out_`k'
    }
    mata: _ib_main()
    foreach k of local fields {
        capture confirm matrix `out_`k''
        if !_rc {
            if inlist("`k'","p_change","prior_change","copies","approximate","level") {
                return scalar `k' = `out_`k''[1,1]
            }
            else return matrix `k' = `out_`k''
        }
    }
end

version 16.0
mata:
// Row-major cell order throughout. The finite sentinel is used for open bounds.
void _ib_ok(real scalar ok, string scalar msg)
{
    if (!ok) {
        errprintf("igras_bayes: %s\n",msg)
        _error(198)
    }
}

real colvector _ib_ix(real colvector q)
{
    if (!any(q)) return(J(0,1,0))
    return(colshape(selectindex(q),1))
}

real scalar _ib_arg(real colvector x)
{
    real colvector i
    i = _ib_ix(x:==max(x))
    return(i[1])
}

real colvector _ib_clip(real colvector v, real colvector lo, real colvector hi)
{
    return(rowmin((hi,rowmax((lo,v)))))
}

real matrix _ib_get(string scalar key, real matrix fallback)
{
    string scalar z
    real matrix x
    z = st_local(key)
    if (z=="") return(fallback)
    if (strtoreal(z)<.) return(strtoreal(z))
    x = st_matrix(z)
    _ib_ok(length(x)>0,"unknown matrix in "+key+"()")
    return(x)
}

real colvector _ib_vec(string scalar key, real matrix fallback, real scalar n, real scalar repeatok)
{
    real matrix x
    x = _ib_get(key,fallback)
    _ib_ok(!hasmissing(x),"missing value in "+key+"()")
    if (length(x)==1 & repeatok) return(J(n,1,x[1,1]))
    _ib_ok(length(x)==n,"wrong length in "+key+"()")
    if (!n) return(J(0,1,0))
    return(colshape(x,1))
}

real colvector _ib_field(string scalar key, real matrix fallback, real scalar nr, real scalar nc)
{
    real matrix x
    x = _ib_get(key,fallback)
    _ib_ok(length(x)==1 | (rows(x)==nr & cols(x)==nc),"wrong shape in "+key+"()")
    return(_ib_vec(key,x,nr*nc,1))
}

void _ib_prepare()
{
    real matrix V,H
    real colvector r,c,s
    real scalar nr,nc,j,z
    string rowvector names,history
    string scalar args
    V = _ib_get("ival",.)
    nr = rows(V)
    nc = cols(V)
    if (st_local("predictiononly")=="" & (_ib_vec("scalable",0,1,0)==1 | st_local("reduced")!="")) {
        z = nr+nc+length(_ib_get("bsub",J(0,1,0)))
        _ib_ok(z*max((z,nr*nc))<=32000000,"scalable design too large")
    }
    r = _ib_vec("brow",.,nr,0)
    c = _ib_vec("bcol",.,nc,0)
    s = _ib_vec("serow",0,nr,1) \ _ib_vec("secol",0,nc,1)
    _ib_ok(min(s)>=0,"negative standard error")
    args = ""
    _ib_ok((st_local("arow")=="")== (st_local("acol")==""),"supply both older margins")
    if (st_local("arow")!="") {
        st_matrix(st_local("ar"),_ib_vec("arow",.,nr,0))
        st_matrix(st_local("ac"),_ib_vec("acol",.,nc,0))
        args = "arow("+st_local("ar")+") acol("+st_local("ac")+")"
    }
    if (any(s) | (st_local("reduced")!="" & st_local("history")!="")) {
        if (!any(s)) _ib_ok(!hasmissing(V) | st_local("arow")!="","reduced history needs older totals")
        _ib_ok(!hasmissing(V) | st_local("arow")!="","older margins required for incomplete table")
        r = _ib_vec("arow",rowsum(V),nr,0)
        c = _ib_vec("acol",colsum(V)',nc,0)
    }
    st_matrix(st_local("br"),r)
    st_matrix(st_local("bc"),c)
    z = _ib_vec("zerodiagonal",0,1,0)
    _ib_ok(z==0 | z==1,"invalid diagonal option")
    if (st_local("reduced")!="" & st_local("history")=="") return
    if (z) args = args+" exactdiagonal"
    if (st_local("history")!="") {
        H = _ib_get("history",.)
        _ib_ok(cols(H)==nr*nc,"wrong history width")
        history = tokens(st_local("past"))
        for (j=1;j<=rows(H);j++) st_matrix(history[j],colshape(H[j,.],nc))
        args = args+" history("+invtokens(history)+")"
    }
    st_local("older",args)
    st_addobs(nr)
    names = "v":+strofreal(1..nc)
    (void) st_addvar("double",names)
    st_store(.,names,V)
}

struct _ib_hard {
    real matrix C
    real colvector b,lo,hi
    real colvector offset,ray,active
}
struct _ib_sources {
    real colvector keys,used,groups,n,scale
    real matrix P
    transmorphic scalar Z,raw,chol
}
struct _ib_post {
    real matrix T,bad,scenarios,lines
    real colvector w,c
    real scalar prior,approx
}
struct _ib_result {
    real colvector x,risk
    real matrix stats,sums
}
real colvector _ib_labels(string scalar key, real scalar n, real scalar k)
{
    real colvector g,x
    g = -(1::n)
    if (st_local(key)=="") return(g)
    x = colshape(_ib_get(key,.),1)
    _ib_ok(!hasmissing(x) & all(x:>0) & all(x:==floor(x)),"invalid labels")
    _ib_ok(rows(x)==k | rows(x)==n,"wrong number of labels")
    g[|n-rows(x)+1\ n|] = x
    return(g)
}

struct _ib_sources scalar _ib_obs(real matrix A, real colvector b, real colvector s, real scalar k, real scalar u)
{
    struct _ib_sources scalar a
    real colvector g,r,used,keys,ix,rho,i
    real scalar n,m,j,t,id,same
    real matrix C,L
    string rowvector custom
    n = rows(s)
    g = _ib_labels("source",n,k)
    r = _ib_labels("reportid",n,k)
    id = st_local("reportid")!=""
    used = 1::n
    keys = J(0,1,0)
    for (t=1;t<=n;t++) {
        for (j=1;j<t;j++) {
            if (g[t]!=g[j] | (id & r[t]!=r[j])) continue
            same = (s[t]==s[j] & b[t]==b[j] & A[t,.]==A[j,.])
            _ib_ok(!id | same,"inconsistent copies")
            if (same) {
                used[t] = j
                break
            }
        }
        if (s[t]>0 & used[t]==t & !any(keys:==g[t])) keys = keys \ g[t]
    }
    a.groups = g
    a.used = used
    a.keys = keys
    n = rows(keys)
    a.P = _ib_vec("pbad",.02,n,1)
    a.P = a.P,_ib_vec("pbadchange",a.P,n,1)
    a.scale = _ib_vec("badscale",10,n,1)
    rho = _ib_vec("rho",0,n,1)
    custom = tokens(st_local("correlation"))
    _ib_ok((!n | (all(a.P:>=0) & all(a.P:<=1) & all(a.scale:>1) & all(abs(rho):<1))) & cols(custom)<=n,"invalid source prior")
    a.n = J(n,1,0)
    a.Z = asarray_create("real",1)
    a.raw = asarray_create("real",1)
    a.chol = asarray_create("real",1)
    ix = _ib_ix((s:>0):&(used:==(1::rows(s))))
    for (j=1;j<=n;j++) {
        i = ix[_ib_ix(g[ix]:==keys[j])]
        m = a.n[j] = rows(i)
        C = rho[j]:+(1-rho[j])*I(m)
        if (j<=cols(custom)) {
            if (custom[j]!="_") {
                _ib_ok(!rho[j],"use either rho or a correlation matrix")
                C = st_matrix(custom[j])
            }
        }
        _ib_ok(rows(C)==m & cols(C)==m & !hasmissing(C),"wrong correlation shape")
        _ib_ok(max(abs(C-C'))<1e-12 & max(abs(diagonal(C):-1))<1e-12,"invalid correlation")
        L = cholesky(C)
        _ib_ok(!hasmissing(L),"correlation must be positive definite")
        asarray(a.Z,j,lusolve(L,(b[i]/u,A[i,.]):/(s[i]/u)))
        asarray(a.raw,j,(b[i],s[i],A[i,.]))
        asarray(a.chol,j,L)
    }
    return(a)
}

real colvector _ib_feasible(real matrix T, struct _ib_hard scalar h, real scalar tol)
{
    real colvector ok
    ok = rowsum((T:<h.lo':-tol):|(T:>h.hi':+tol):|((h.lo':>0):&(T:<=0)):|
        ((h.hi':<0):&(T:>=0)):|((h.lo':==0):&(h.hi':==0):&(T:!=0))):==0
    if (rows(h.C)) ok = ok :& (rowsum(abs(T*h.C':-h.b'):>tol*rowmax((J(rows(h.b),1,1),abs(h.b)))'):==0)
    return(ok)
}

real colvector _ib_norm(real colvector x)
{
    real colvector w
    _ib_ok(!hasmissing(x),"likelihood out of range")
    w = exp(x:-max(x))
    return(w/sum(w))
}
real scalar _ib_lse(real colvector x)
{
    return(max(x)+log(sum(exp(x:-max(x)))))
}

struct _ib_post scalar _ib_discrete(struct _ib_hard scalar h, real scalar u, struct _ib_sources scalar a)
{
    struct _ib_post scalar z
    real colvector p,c,q,ok,i,lw,out,v,bad,pr,l,d
    real scalar n,j,t,offset
    real matrix T,X,e,raw
    raw = _ib_get("tables",.)
    T = raw/u
    n = rows(T)
    _ib_ok(!hasmissing(T) & cols(T)==rows(h.lo) & st_local("order")=="","invalid scenarios")
    p = _ib_vec("prob",.,n,0)
    c = _ib_vec("changed",.,n,0)
    _ib_ok(min(p)>=0 & max(p)>0 & all((c:==0):|(c:==1)),"invalid scenario probabilities or labels")
    p = p/max(p)
    p = p/sum(p)
    ok = _ib_feasible(T,h,1e-9)
    q = p:*ok
    _ib_ok(sum(q)>0,"no possible scenario")
    q = q/sum(q)
    i = _ib_ix(q:>0)
    z.T = T[i,.]
    z.c = c[i]
    z.prior = q'c
    lw = log(q[i])
    z.bad = J(rows(i),rows(a.keys),0)
    for (j=1;j<=rows(a.keys);j++) {
        X = asarray(a.raw,j)
        e = lusolve(asarray(a.chol,j),(X[.,1]:-X[.,3..cols(X)]*raw[i,.]'):/X[.,2])
        pr = (1:-z.c)*a.P[j,1]+z.c*a.P[j,2]
        l = -.5*colsum(e:^2)'
        d = -.5*colsum((e/a.scale[j]):^2)'
        offset = max((l[_ib_ix(pr:<1),1] \ d[_ib_ix(pr:>0),1]))
        l = l:-offset
        d = (d:-offset):-a.n[j]*log(a.scale[j])
        for (t=1;t<=rows(i);t++) {
            if (pr[t]==0) d[t] = -1e300
            else d[t] = d[t]+log(pr[t])
            if (pr[t]==1) l[t] = -1e300
            else l[t] = l[t]+ln1p(-pr[t])
        }
        v = rowmax((l,d)):+ln1p(exp(-abs(l-d)))
        z.bad[.,j] = exp(d-v)
        lw = lw+(v:-max(v))
    }
    z.w = _ib_norm(lw)
    out = J(n,1,0)
    out[i] = z.w
    z.scenarios = c,ok,p,q,out
    z.approx = 0
    return(z)
}

// Condition the Gaussian on exact observations. Fix the rotation of the
// remaining coordinates before applying a product rule for integration.
void _ib_condition(real colvector m, real matrix D, struct _ib_hard scalar h)
{
    real colvector fixed,y,i,mag,s,z
    real matrix B,U,V,N,Q
    real scalar r,j,normz
    fixed = _ib_ix(h.lo:==h.hi)
    if (cols(D)) {
        B = h.C*D
        B = B:*(abs(B):>1e-13*(abs(h.C)*abs(D)))
        y = h.b-h.C*m
        if (rows(fixed)) {
            B = B \ D[fixed,.]
            y = y \ (h.lo[fixed]-m[fixed])
        }
        i = _ib_ix(rowsum(abs(B)):>0)
        if (rows(i)) {
            mag = rowmax(abs(B[i,.]))
            fullsvd(B[i,.]:/mag,U=.,s=.,V=.)
            r = sum(s:>1e-12*s[1])
            m = m+D*(V[1..r,.]'*((U[.,1..r]'*(y[i]:/mag)):/s[1..r]))
            Q = J(cols(D),0,0)
            if (r<cols(D)) {
                N = V[(r+1)..cols(D),.]'
                for (j=1;j<=rows(N) & cols(Q)<cols(N);j++) {
                    z = N*N[j,.]'
                    if (cols(Q)) {
                        z = z-Q*(Q'z)
                        z = z-Q*(Q'z)
                    }
                    normz = sqrt(z'z)
                    if (normz>1e-10) Q = Q,z/normz
                }
                _ib_ok(cols(Q)==cols(N),"unstable null space")
            }
            D = D*Q
        }
    }
    _ib_ok(cols(D)<=4,"more than four free dimensions")
    _ib_ok(!rows(h.b) | all(abs(h.C*m-h.b):<=1e-9*rowmax((J(rows(h.b),1,1),abs(h.b)))),"conflicting exact restrictions")
    if (rows(fixed)) {
        _ib_ok(max(abs(m[fixed]-h.lo[fixed]))<=1e-9,"conflicting fixed cells")
        m[fixed] = h.lo[fixed]
        if (cols(D)) D[fixed,.] = J(rows(fixed),cols(D),0)
    }
}

transmorphic scalar _ib_regions(real colvector m, real matrix D, struct _ib_hard scalar h)
{
    real matrix A,B,up,dn,delta
    real colvector r,i,v,mag
    real scalar j,k,n
    transmorphic scalar regions
    regions = asarray_create("real",1)
    A = D \ -D
    r = (h.hi-m) \ (m-h.lo)
    i = _ib_ix(abs(r):<1e299)
    A = A[i,.]
    r = r[i,1]
    for (j=cols(D);j>0;j--) {
        mag = rowmax(abs(A))
        i = mag:>1e-13*max(abs(D))
        _ib_ok(!any((i:==0):&(r:<-1e-10)),"infeasible determined cell")
        i = _ib_ix(i)
        A = A[i,.]:/mag[i,1]
        r = r[i,1]:/mag[i,1]
        v = A[.,j]
        B = r
        if (j>1) B = r,-A[.,1..(j-1)]
        i = _ib_ix(v:>1e-13)
        up = B[i,.]:/v[i,1]
        i = _ib_ix(v:<-1e-13)
        dn = B[i,.]:/v[i,1]
        asarray(regions,j,up)
        asarray(regions,-j,dn)
        if (j>1) {
            n = rows(up)*rows(dn)
            _ib_ok(n<=10000,"too many projected bounds")
            delta = J(n,j,0)
            if (n) {
                for (k=1;k<=rows(up);k++) {
                    delta[(k-1)*rows(dn):+(1::rows(dn)),.] = up[k,.]:-dn
                }
            }
            i = _ib_ix(abs(v):<=1e-13)
            A = A[i,1..(j-1)] \ -delta[.,2..j]
            r = r[i,1] \ delta[.,1]
        }
    }
    return(regions)
}

real matrix _ib_rule(real scalar n)
{
    real matrix G,V
    real vector z
    real colvector ix
    real scalar i
    G = J(n,n,0)
    for (i=1;i<n;i++) G[i,i+1] = G[i+1,i] = i/sqrt(4*i^2-1)
    symeigensystem(G,V=.,z=.)
    ix = order(colshape(z,1),-1)
    return(((1:+colshape(z[ix],1))/2,log((V[1,ix]'):^2)))
}

real matrix _ib_invlog(real matrix p)
{
    real matrix z
    real scalar i,j,k,t
    z = invnormal(exp(p))
    if (min(p)<-30) {
        for (i=1;i<=rows(p);i++) {
            for (j=1;j<=cols(p);j++) {
                if (p[i,j]>=-30) continue
                t = -sqrt(-2*p[i,j])
                for (k=1;k<=6;k++) t = t-(lnnormal(t)-p[i,j])*exp(lnnormal(t)-lnnormalden(t))
                z[i,j] = t
            }
        }
    }
    return(z)
}

void _ib_grid(real colvector m, real matrix D, struct _ib_hard scalar h,
              real matrix rule, real matrix X, real colvector w)
{
    transmorphic scalar reg
    real matrix Z,E,a,z
    real colvector lo,hi,b,width,signs,ix
    real scalar j,n
    Z = J(1,0,0)
    w = 0
    if (cols(D)) reg = _ib_regions(m,D,h)
    for (j=1;j<=cols(D);j++) {
        E = J(rows(w),1,1),Z
        a = asarray(reg,j)
        hi = rows(a) ? rowmin(E*a') : J(rows(w),1,1e100)
        a = asarray(reg,-j)
        lo = rows(a) ? rowmax(E*a') : J(rows(w),1,-1e100)
        signs = 1:-2*(lo:>0)
        ix = _ib_ix(lo:>0)
        if (rows(ix)) {
            b = -lo[ix]
            lo[ix] = -hi[ix]
            hi[ix] = b
        }
        b = lnnormal(hi)
        width = -expm1(lnnormal(lo)-b)
        _ib_ok(!hasmissing(b) & !hasmissing(width) & min(width)>0,"empty integration interval")
        w = w+b+log(width)
        if (!rows(rule)) {
            X = J(0,0,0)
            return
        }
        z = _ib_invlog(b:+ln1p(-width*(1:-rule[.,1]'))):*signs
        n = length(z)
        if (j==1) Z = colshape(z,1)
        else Z = Z[ceil((1::n)/rows(rule)),.],colshape(z,1)
        w = colshape(w*J(1,rows(rule),1):+rule[.,2]',1)
    }
    X = m':+Z*D'
    _ib_ok(!hasmissing(X) & all(_ib_feasible(X,h,1e-9)),"grid violates bounds")
}

// For each repeated eigenvalue, project the cell axes and retain each
// equally well resolved pivot once, up to sign. Each basis defines a grid.
real scalar _ib_orient(real colvector m, real matrix D, struct _ib_hard scalar h,
                struct _ib_sources scalar a, transmorphic scalar bases)
{
    real matrix Z,V,B,P,R,rays
    real colvector v,i,w,scale,len,use,u
    real vector z
    real scalar j,b,g,d,k,t,r,n,naxes,nb,last
    transmorphic scalar dirs,more
    bases = asarray_create("real",1)
    asarray(bases,1,D)
    if (cols(D)<2) return(1)
    v = rowsum(D:^2)
    Z = D
    for (j=1;j<=rows(a.keys);j++) {
        B = asarray(a.Z,j)
        Z = Z \ B[.,2..cols(B)]*D
    }
    i = _ib_ix((v:>0):&(h.lo:> -1e299))
    if (rows(i)) Z = Z \ D[i,.]:/sqrt(v[i,1]+(m[i,1]-h.lo[i,1]):^2)
    i = _ib_ix((v:>0):&(h.hi:<1e299))
    if (rows(i)) Z = Z \ D[i,.]:/sqrt(v[i,1]+(m[i,1]-h.hi[i,1]):^2)
    if (!max(abs(Z))) return(1)
    Z = Z/max(abs(Z))
    symeigensystem(Z'Z,V=.,z=.)
    i = order(colshape(z,1),-1)
    w = colshape(z[i],1)
    V = V[.,i]
    nb = 1
    asarray(bases,1,J(rows(D),0,0))
    for (g=1;g<=rows(w);g=last+1) {
        last = g
        while (last<rows(w)) {
            if (w[last]-w[last+1]>1e-7*w[1]) break
            last++
        }
        B = D*V[.,g..last]
        d = cols(B)
        if (d==1) {
            for (j=1;j<=nb;j++) asarray(bases,j,(asarray(bases,j),B))
            continue
        }
        scale = sqrt(rowsum(B:^2))
        dirs = asarray_create("real",1)
        asarray(dirs,1,J(d,0,0))
        naxes = 1
        for (j=1;j<=d;j++) {
            more = asarray_create("real",1)
            n = 0
            for (k=1;k<=naxes;k++) {
                R = asarray(dirs,k)
                P = B
                if (cols(R)) {
                    P = P-P*R*R'
                    P = P-P*R*R'
                }
                len = sqrt(rowsum(P:^2))
                use = len:>=max(len)/4
                use = use:&(scale:<=min(select(scale,use))+1e-9*max(scale))
                i = _ib_ix(use:&(len:>=(1-1e-9)*max(select(len,use))))
                rays = J(d,0,0)
                for (b=1;b<=rows(i);b++) {
                    t = i[b]
                    u = P[t,.]'/len[t]
                    if (cols(rays)) {
                        if (max(abs(rays'u))>1-1e-12) continue
                    }
                    rays = rays,u
                    asarray(more,++n,(R,u))
                    _ib_ok(n*nb<=64,"over 64 tied grids")
                }
            }
            dirs = more
            naxes = n
        }
        more = asarray_create("real",1)
        n = 0
        for (j=1;j<=nb;j++) {
            for (r=1;r<=naxes;r++) asarray(more,++n,(asarray(bases,j),B*asarray(dirs,r)))
        }
        bases = more
        nb = n
    }
    return(nb)
}

struct _ib_post scalar _ib_normal(real scalar p, real colvector m, real matrix D0, real colvector sd,
    real colvector shift, real colvector infl, struct _ib_hard scalar h, struct _ib_sources scalar a,
    real scalar quick)
{
    struct _ib_post scalar post
    transmorphic scalar states,bases
    real scalar count,d,c,mass,j,n,compact,nq,last,mask,ll,base,nb,ng,ns,l
    real colvector v,scale,free,pr,flags,w,lw,f,y,t,z,i
    real matrix D,U,rule,X,G,Q,R,W,S,B,stack,design
    states = asarray_create("real",1)
    nb = rows(a.keys)
    count = 0
    ns = 0
    d = .
    for (c=0;c<=1;c++) {
        mass = c ? p : 1-p
        if (!mass) continue
        scale = c ? infl : J(rows(m),1,1)
        v = m+c*shift
        if (rows(h.offset)) {
            free = h.active
            D = J(rows(m),0,0)
            if (rows(free)) {
                t = sd[free,1]:*scale[free,1]
                _ib_ok(min(t)>0,"nonpositive prior SD")
                z = h.ray/sqrt(sum((h.ray:/t):^2))
                D = J(rows(m),1,0)
                D[free,1] = z
                v = h.offset+D*sum((z:/t):*((v[free,1]-h.offset[free,1]):/t))
            }
            else v = h.offset
        }
        else if (!cols(D0)) {
            free = _ib_ix(h.lo:==h.hi)
            if (rows(free)) v[free] = h.lo[free]
            free = _ib_ix(h.lo:!=h.hi)
            _ib_ok(rows(free)<=4+rows(h.b) & (!rows(free) | all(sd[free,1]:>0)),"check prior SD and dimension")
            D = J(rows(m),rows(free),0)
            if (rows(free)) D[free,.] = diag(sd[free]:*scale[free])
        }
        else D = D0:*scale
        if (!rows(h.offset)) _ib_condition(v,D,h)
        ng = _ib_orient(v,D,h,a,bases)
        if (d==.) d = cols(D)
        _ib_ok(d==cols(D),"unstable rank")
        pr = a.P[.,c+1]
        flags = _ib_ix((pr:>0):&(pr:<1))
        _ib_ok(rows(flags)<=10,"more than ten uncertain sources")
        for (l=1;l<=ng;l++) {
            asarray(states,++ns,(J(rows(v),1,c),J(rows(v),1,mass/ng),v,asarray(bases,l)))
        }
        count = count+ng*2^rows(flags)
    }
    nq = _ib_vec("order",(1,121,25,11,7)[d+1],1,0)
    _ib_ok(!d | (nq>=3 & nq<=301 & nq==floor(nq)),"invalid quadrature order")
    compact = quick & d==1
    n = compact ? count : count*nq^d
    _ib_ok(n<=250000 & n*(rows(m)+nb)<=3000000,"quadrature too large")
    rule = J(0,2,0)
    if (d & !compact) rule = _ib_rule(nq)
    post.T = J(compact ? 0 : n,rows(m),0)
    post.bad = J(n,nb,0)
    post.c = lw = J(n,1,0)
    post.lines = J(0,2*rows(m)+1,0)
    last = 0
    for (l=1;l<=ns;l++) {
        S = asarray(states,l)
        c = S[1,1]
        mass = S[1,2]
        v = S[.,3]
        U = d ? S[.,4..cols(S)] : J(rows(v),0,0)
        pr = a.P[.,c+1]
        flags = _ib_ix((pr:>0):&(pr:<1))
        _ib_grid(v,U,h,rule,X=.,w=.)
        base = _ib_lse(w)
        for (mask=0;mask<2^rows(flags);mask++) {
            f = pr:==1
            for (j=1;j<=rows(flags);j++) f[flags[j]] = mod(floor(mask/(2^(j-1))),2)
            ll = log(mass)
            z = v
            G = U
            if (nb) {
                stack = J(0,d+1,0)
                for (j=1;j<=nb;j++) {
                    B = asarray(a.Z,j)
                    design = B[.,2..cols(B)]
                    B = B[.,1]-design*v,design*U
                    if (f[j]) {
                        ll = ll+log(pr[j])-a.n[j]*log(a.scale[j])
                        B = B/a.scale[j]
                    }
                    else ll = ll+ln1p(-pr[j])
                    stack = stack \ B
                }
                y = stack[.,1]
                if (d) {
                    W = stack[.,2..(d+1)]
                    qrd(W\I(d),Q=.,R=.)
                    R = R[1..d,1..d]
                    t = lusolve(R,Q[1..rows(y),1..d]'*y)
                    ll = ll-.5*(t't)-sum(log(abs(diagonal(R))))
                    y = y-W*t
                    z = v+U*t
                    G = lusolve((R:*sign(diagonal(R)))',U')'
                }
                ll = ll-.5*(y'y)
                _ib_grid(z,G,h,rule,X,w)
            }
            if (d==1) post.lines = post.lines \ (z',G',ll+_ib_lse(w)-base)
            i = last:+(1::rows(w))
            last = last+rows(w)
            if (!compact) post.T[i,.] = X
            lw[i] = ll:+w:-base
            if (nb) post.bad[i,.] = J(rows(i),1,1)*f'
            post.c[i] = J(rows(i),1,c)
        }
    }
    post.prior = p
    post.w = _ib_norm(lw)
    post.approx = d>0
    return(post)
}

real matrix _ib_moments(real matrix T, real colvector w, real scalar level)
{
    real colvector m,sd,i,p
    real matrix q
    real scalar j,tail,tie
    tail = (1-level)/2
    tie = min((4e-15,tail/2))
    m = T[_ib_arg(w),.]'
    m = m+(T:-m')'*w
    sd = sqrt(((T:-m'):^2)'*w)
    q = J(cols(T),2,0)
    for (j=1;j<=cols(T);j++) {
        i = order(T[.,j],1)
        p = runningsum(w[i])
        p[rows(p)] = 1
        q[j,.] = T[i[1+sum(p:<(tail-tie))],j],T[i[1+sum(p:<(1-tail-tie))],j]
    }
    return((m,sd,q))
}

real matrix _ib_face(transmorphic scalar lines, struct _ib_hard scalar h, real colvector price)
{
    real matrix box,L
    real colvector s,z
    real scalar j
    box = h.lo,h.hi
    for (j=1;j<=rows(box);j++) {
        L = asarray(lines,j)
        s = L[.,2]:-price[j]
        z = L[.,1]\1e300
        box[j,1] = min((h.hi[j],max((h.lo[j],z[1+sum(s:<-1e-11)]))))
        box[j,2] = min((h.hi[j],max((h.lo[j],z[1+sum(s:<=1e-11)]))))
    }
    return(box)
}

// Feasible active set. For the LP, one extra variable per cell bounds
// the posterior absolute loss. For a tie, project onto its optimal face.
real colvector _ib_solve(real colvector start, real colvector mu, real matrix C, real colvector lo,
    real colvector hi, transmorphic scalar lines, real scalar lp, real colvector price, real scalar opt)
{
    real scalar n,k,j,p,l,it,i,step
    real colvector x,a,rhs,ix,active,s,pos,down,mult,d,slack,leave,speed,block
    real matrix L,U,V,eq,F,M,Q,R
    n = rows(mu)
    k = n*(1+lp)
    _ib_ok(k<=4096,"joint decision too large for dense active set")
    a = J(n,1,1) \ J(n,1,-1)
    rhs = hi \ -lo
    ix = (1::n) \ (1::n)
    active = J(0,1,0)
    x = start
    if (lp) {
        x = x \ J(n,1,0)
        for (j=1;j<=n;j++) {
            L = asarray(lines,j)
            s = L[.,2]*x[j]+L[.,3]
            x[n+j] = max(s)
            active = active \ (rows(rhs)+_ib_arg(s))
            ix = ix \ J(rows(L),1,j)
            a = a \ L[.,2]
            rhs = rhs \ -L[.,3]
        }
    }
    eq = J(0,n,0)
    if (rows(C)) {
        if (rows(C)<cols(C)) {
            svd(C',U=.,s=.,V=.)
            V = U'
        }
        else svd(C,U=.,s=.,V=.)
        l = sum(s:>max((rows(C),n))*epsilon(1)*s[1])
        if (l) eq = V[1..l,.]
    }
    l = rows(eq)
    F = eq,J(l,k-n,0)
    if (lp) pos = (2*n+1)::rows(a)
    for (it=1;it<=20000;it++) {
        M = F \ J(rows(active),k,0)
        for (j=1;j<=rows(active);j++) {
            i = active[j]
            M[l+j,ix[i]] = a[i]
            if (i>2*n) M[l+j,n+ix[i]] = -1
        }
        down = lp ? (J(n,1,0)\J(n,1,-1)) : mu-x
        // Avoid cancellation of the large multipliers of nearly parallel lines.
        d = down
        if (rows(M)) {
            qrd(M',Q=.,R=.)
            Q = Q[.,1..rows(M)]
            d = d-Q*(Q'd)
            d = d-Q*(Q'd)
        }
        slack = rhs-a:*x[ix]
        if (lp) slack[pos] = slack[pos]+x[n:+ix[pos]]
        if (max(abs(d))<1e-10) {
            mult = rows(M) ? qrsolve(M',down) : J(0,1,0)
            _ib_ok(!hasmissing(mult),"dependent active restrictions")
            leave = J(0,1,0)
            if (rows(active)) leave = _ib_ix(mult[(l+1)..rows(mult),1]:<-1e-10)
            if (!rows(leave)) {
                _ib_ok(min(slack)>=-1e-8,"decision infeasible")
                if (lp) {
                    price = l ? -eq'*mult[1..l,1] : J(n,1,0)
                    opt = sum(x[(n+1)..k])
                }
                return(x[1..n,1])
            }
            p = min(active[leave])
            active = active[_ib_ix(active:!=p),1]
            continue
        }
        speed = a:*d[ix]
        if (lp) speed[pos] = speed[pos]-d[n:+ix[pos]]
        if (rows(active)) speed[active] = J(rows(active),1,0)
        block = _ib_ix(speed:>1e-11)
        step = .
        if (rows(block)) {
            s = slack[block]:/speed[block]
            step = min(s)
            p = _ib_arg(-s)
        }
        if (!lp & step>=1) x = x+d
        else {
            _ib_ok(step<.,"unbounded decision")
            x = x+max((0,step))*d
            active = active \ block[p]
        }
    }
    _ib_ok(0,"no active set convergence")
    return(x)
}

void _ib_decide(struct _ib_post scalar post, struct _ib_hard scalar h, struct _ib_result scalar R)
{
    transmorphic scalar lines
    real matrix T,box
    real colvector g,i,w,mu,z,p,a,b,x,price
    real scalar j,opt
    g = rowsum(abs(post.T))
    _ib_ok(min(g)>0,"zero gross")
    i = _ib_ix(post.w:>0)
    w = post.w[i]:/g[i]
    T = post.T[i,.]
    mu = R.stats[.,1]
    lines = asarray_create("real",1)
    for (j=1;j<=cols(T);j++) {
        i = order(T[.,j],1)
        z = T[i,j]
        p = w[i]/sum(w)
        a = 2*(0\runningsum(p)):-1
        b = (p'z):-2*(0\runningsum(p:*z))
        asarray(lines,j,((-1e300\z),a,b))
    }
    box = _ib_face(lines,h,J(rows(mu),1,0))
    x = _ib_clip(mu,box[.,1],box[.,2])
    if (!_ib_feasible(x',h,1e-10)) {
        x = _ib_solve(mu,mu,h.C,h.lo,h.hi,lines,1,price=.,opt=.)
        box = _ib_face(lines,h,price)
        if (any(box[.,2]:>box[.,1])) {
            x = _ib_solve(x,mu,h.C,rowmin((box[.,1],x)),rowmax((box[.,2],x)),lines,0,price,opt)
        }
        _ib_ok(abs(w'rowsum(abs(T:-x'))/sum(w)-opt)<=1e-8*max((1,opt)),"WAPE gap")
    }
    R.x = x
    R.risk = 100*(w'rowsum(abs(T:-x')) \ w'rowsum(abs(T:-mu')))
}

// For one common line use the mixture CDF directly. If the gross amount
// varies, integrate the loss and its derivative in standard normal units.
real scalar _ib_gauss(real scalar l, real scalar r, real rowvector par)
{
    real colvector nodes,w,x,y,f
    nodes = (.1834346424956498\.5255324099163290\.7966664774136267\.9602898564975363)
    w = (.3626837833783620\.3137066458778873\.2223810344533745\.1012285362903763)
    x = (l+r)/2:+(r-l)/2*(nodes\-nodes)
    y = par[1]:+par[2]*x
    f = normalden(x):/(par[3]:+par[4]*y)
    if (par[6]) f = f:*abs(par[5]:-y)
    return((r-l)/2*((w\w)'*f))
}
real scalar _ib_integrate(real scalar l, real scalar r, real rowvector par, real scalar depth)
{
    real scalar m,y
    if (l>=r) return(0)
    m = (l+r)/2
    y = _ib_gauss(l,m,par)+_ib_gauss(m,r,par)
    if (abs(y-_ib_gauss(l,r,par))<=1e-11*max((1e-16,abs(y)))) return(y)
    _ib_ok(depth<30,"inverse-gross integration failed")
    return(_ib_integrate(l,m,par,depth+1)+_ib_integrate(m,r,par,depth+1))
}
real scalar _ib_area(real matrix par, real scalar t, real scalar absolute)
{
    real scalar i,l,r,k,y,val
    real rowvector arg
    val = 0
    for (i=1;i<=rows(par);i++) {
        l = max((-12,par[i,5]))
        r = min((12,par[i,6]))
        k = max((l,min((r,(t-par[i,1])/par[i,2]))))
        arg = par[i,1..4],t,absolute
        y = _ib_integrate(l,k,arg,0)
        if (absolute) y = y+_ib_integrate(k,r,arg,0)
        val = val+par[i,7]*y
    }
    return(val)
}

real matrix _ib_stats(real colvector b, real colvector v, real scalar cen, real scalar spread,
                      real scalar lo, real scalar hi)
{
    real matrix M
    M = (b+v*lo,b+v*hi)
    return((b+v*cen,abs(v)*spread,rowmin(M),rowmax(M)))
}
real scalar _ib_line(struct _ib_post scalar post, struct _ib_hard scalar h,
                     real matrix A, real scalar level, struct _ib_result scalar R)
{
    real colvector v,b,signs,i,mu,sd,w,a,z,mass,r,variance,avg,tails,q,risk
    real matrix E,W,Z,par
    real scalar n,j,g,s,lo,hi,cen,spread,constant,denom,k,l,u,t,f,iter
    real scalar mid,half,prev,cur,m0,m1,m2,step,width
    n = rows(h.lo)
    Z = post.lines[.,1..n]
    W = post.lines[.,(n+1)..(2*n)]
    j = _ib_arg(abs(W[1,.]'))
    if (any(W[.,j]:==0)) return(0)
    v = W[1,.]'/W[1,j]
    b = Z[1,.]'-v*Z[1,j]
    if (max(abs((W:/W[.,j]):-v'))>1e-11 | max(abs((Z-Z[.,j]*v'):-b'))>1e-11) return(0)
    signs = (h.lo:>0)-(h.hi:<0)
    g = signs'b
    s = signs'v
    i = _ib_ix(v:!=0)
    E = ((h.lo[i],h.hi[i]):-b[i]):/v[i]
    lo = max(rowmin(E))
    hi = min(rowmax(E))
    mu = Z[.,j]
    sd = abs(W[.,j])
    w = _ib_norm(post.lines[.,2*n+1])
    a = rowmax((J(rows(mu),1,-1e20),(lo:-mu):/sd))
    z = rowmin((J(rows(mu),1,1e20),(hi:-mu):/sd))
    mass = normal(z)-normal(a)
    if (min(mass)<1e-5) return(0)
    r = (normalden(a)-normalden(z)):/mass
    variance = 1:+(a:*normalden(a)-z:*normalden(z)):/mass-r:^2
    // Centering the density on a narrow box avoids loss of variance.
    for (k=1;k<=rows(a);k++) if (z[k]-a[k]<.1) {
        mid = (a[k]+z[k])/2
        half = (z[k]-a[k])/2
        prev = m1 = 0
        cur = m0 = 1
        m2 = 1/3
        for (iter=1;iter<=16;iter++) {
            step = -half*(mid*cur+half*prev)/iter
            prev = cur
            cur = step
            if (mod(iter,2)) m1 = m1+cur/(iter+2)
            else {
                m0 = m0+cur/(iter+1)
                m2 = m2+cur/(iter+3)
            }
        }
        r[k] = mid+half*m1/m0
        variance[k] = half^2*(m2/m0-(m1/m0)^2)
    }
    if (min(variance)<1e-8) return(0)
    avg = mu+sd:*r
    cen = w'avg
    spread = sqrt(w'*((avg:-cen):^2+sd:^2:*variance))
    constant = max(abs((lo,hi)))<1e299 & abs(s)*max(abs((lo,hi)))<=1e-12*g
    if (!constant) {
        par = mu,sd,J(rows(mu),1,g),J(rows(mu),1,s),a,z,w:/mass
        denom = _ib_area(par,1e100,0)
    }
    tails = ((1-level)/2\(1-level)/2\.5)
    q = J(3,1,.)
    for (k=1;k<=3;k++) {
        l = max((lo,min(mu-12*sd)))
        u = min((hi,max(mu+12*sd)))
        for (iter=1;iter<=100;iter++) {
            t = (l+u)/2
            if (t==l | t==u) break
            if (k==3 & !constant) f = _ib_area(par,t,0)/denom-.5
            else if (k==2) f = tails[k]-w'*((normal((mu:-t):/sd)-normal(-z)):/mass)
            else f = w'*((normal((t:-mu):/sd)-normal(a)):/mass)-tails[k]
            if (f<0) l = t
            else u = t
        }
        q[k] = t
    }
    risk = J(2,1,.)
    for (k=1;k<=2;k++) {
        t = k==1 ? q[3] : cen
        if (constant) {
            r = (t:-mu):*(normal((t:-mu):/sd)-normal(a))+sd:*(normalden((t:-mu):/sd)-normalden(a))
            // Integrate the lower partial moment directly in narrow boxes.
            for (j=1;j<=rows(a);j++) if (z[j]-a[j]<.1) {
                width = (t-mu[j])/sd[j]-a[j]
                prev = 0
                cur = 1
                m0 = .5
                for (iter=1;iter<=16;iter++) {
                    step = -width*(a[j]*cur+width*prev)/iter
                    prev = cur
                    cur = step
                    m0 = m0+cur/((iter+1)*(iter+2))
                }
                r[j] = sd[j]*normalden(a[j])*width^2*m0
            }
            risk[k] = w'*((avg:-t)+2*r:/mass)/g
        }
        else risk[k] = _ib_area(par,t,1)
    }
    risk = (100*sum(abs(v)))*risk
    if (hasmissing(risk) | min(risk)<0 | risk[1]>risk[2]+1e-9 | !_ib_feasible((b+v*q[3])',h,1e-9)) return(0)
    R.x = b+v*q[3]
    R.risk = risk
    R.stats = _ib_stats(b,v,cen,spread,q[1],q[2])
    R.sums = _ib_stats(A*b,A*v,cen,spread,q[1],q[2])
    post.approx = !constant
    return(1)
}

void _ib_put(string scalar key, real matrix x)
{
    if (length(x)) {
        _ib_ok(!hasmissing(x),"nonfinite result: "+key)
        st_matrix(st_local("out_"+key),x)
    }
}

// Reduced conditioning. Keep only the independent exact equations.
struct _ib_space {
    real colvector i,v,y,lo,hi
    real matrix E
}

struct _ib_space scalar _ib_free(struct _ib_hard scalar h)
{
    struct _ib_space scalar w
    real colvector fixed,i,v,b,d,take,k,z,pin,y
    real matrix C,B,V,U,E
    real rowvector val
    fixed = h.lo:==h.hi
    v = h.lo:*fixed
    while (1) {
        i = _ib_ix(1:-fixed)
        b = h.b-h.C*v
        if (!rows(i)) {
            if (rows(b)) _ib_ok(max(abs(b))<=1e-9,"inconsistent exact observations")
            E = J(0,0,0)
            y = J(0,1,0)
            break
        }
        C = h.C[.,i]
        d = sqrt(rowsum(C:^2))
        take = _ib_ix(d:>0)
        E = J(0,rows(i),0)
        y = J(0,1,0)
        if (rows(take)) {
            B = C[take,.]:/d[take,1]
            symeigensystem(B*B',V=.,val=.)
            k = _ib_ix(val':>1e-12*max(val))
            U = V[.,k]':/sqrt(val[1,k]')
            E = U*B
            y = U*(b[take,1]:/d[take,1])
        }
        z = E'*y
        if (rows(b)) _ib_ok(all(abs(C*z-b):<=1e-9*rowmax((J(rows(b),1,1),abs(b)))),"inconsistent exact observations")
        pin = _ib_ix(colsum(E:^2)':>=1-1e-12)
        if (!rows(pin)) break
        v[i[pin,1],1] = z[pin,1]
        fixed[i[pin,1],1] = J(rows(pin),1,1)
        _ib_ok(all((1:-fixed):|((v:>=h.lo:-1e-10):&(v:<=h.hi:+1e-10))),"an exact amount contradicts a bound")
    }
    w.i = i
    w.v = v
    w.E = E
    w.y = y
    w.lo = h.lo[i,1]
    w.hi = h.hi[i,1]
    return(w)
}

struct _ib_epfit {
    real scalar logZ
    real colvector x,sigma,loc,scale,l,mass,sums,sumsd
}

struct _ib_epfit scalar _ib_ep(real colvector m,real colvector sd,struct _ib_space scalar w,
    real matrix A,real colvector b,real colvector noise,real matrix totals,real scalar want)
{
    struct _ib_epfit scalar fit
    real scalar iter,logZ,residual
    real colvector i,u,d,lo,hi,r,tau,eta,v,a,z,mu,var,den,t,s,l,h,mass,f,g,delta,factor,prec,c0,vv
    real matrix B,D,L,Z,U,X,P,Q
    real colvector v0,k
    i = w.i
    u = m[i,1]
    d = sd[i,1]
    _ib_ok(min(d)>0,"nonpositive prior SD")
    lo = (w.lo-u):/d
    hi = (w.hi-u):/d
    B = A:*d'
    r = b-A*u
    tau = eta = J(rows(i),1,0)
    for (iter=1;iter<=150;iter++) {
        v = 1:/(1:+tau)
        a = v:*eta
        D = B:*sqrt(v)'
        if (rows(B)) {
            L = cholesky(D*D'+diag(noise))
            _ib_ok(!hasmissing(L),"singular Gaussian conditioning")
            Z = lusolve(L,(r-B*a,D))
            z = Z[.,1]
            U = Z[.,2..cols(Z)]
            mu = a+sqrt(v):*(U'z)
            var = v:*(1:-colsum(U:^2)')
            logZ = -sum(log(diagonal(L)))-.5*sum(z:^2)
        }
        else {
            U = D
            mu = a
            var = v
            logZ = 0
        }
        den = 1:-tau:*var
        _ib_ok(min((var,den))>0 & !hasmissing((var,den,mu)),"singular Gaussian conditioning")
        t = (mu-eta:*var):/den
        s = sqrt(var:/den)
        // Avoid squaring the finite sentinel for an open bound.
        l = _ib_clip((lo-t):/s,J(rows(i),1,-40),J(rows(i),1,40))
        h = _ib_clip((hi-t):/s,J(rows(i),1,-40),J(rows(i),1,40))
        mass = normal(h)-normal(l)
        _ib_ok(min(mass)>1e-9,"EP encountered severe truncation")
        f = normalden(l)
        g = normalden(h)
        delta = (f-g):/mass
        factor = 1:+(l:*f-h:*g):/mass-delta:^2
        _ib_ok(min(factor)>1e-7,"EP encountered a very narrow bound")
        residual = max(abs(((t+s:*delta-mu):/s,factor-den)))
        if (residual<1e-13) break
        prec = rowmax((J(rows(i),1,0),1:/factor:-1)):/s:^2
        tau = tau+.65*(prec-tau)
        eta = eta+.65*(prec:*t+delta:/(s:*factor)-eta)
    }
    _ib_ok(residual<1e-13,"bound approximation did not converge")
    c0 = log(mass)-.5*log(factor)+.5*((t:/s):^2-(t:/s+delta):^2:/factor)
    fit.logZ = logZ+sum(c0+.5*(log(v)+eta:*a))
    if (!want) return(fit)
    fit.x = w.v
    fit.x[i,1] = u+d:*mu
    fit.sigma = d:*sqrt(var)
    fit.loc = u+d:*t
    fit.scale = d:*s
    fit.l = l
    fit.mass = mass
    if (!rows(totals)) return(fit)
    X = totals[.,i]:*(d:*sqrt(v))'
    P = X*U'
    v0 = rowsum(X:^2)
    vv = v0-rowsum(P:^2)
    k = _ib_ix(vv:<1e-7*v0)
    if (rows(k)) {
        Q = P[k,.]
        Z = lusolve(L',Q')
        vv[k,1] = rowsum((X[k,.]-Q*U):^2)+(Z:^2)'*noise
    }
    fit.sums = totals*fit.x
    fit.sumsd = sqrt(rowmax((J(rows(vv),1,0),vv)))
    return(fit)
}

real matrix _ib_epcdf(real colvector x,real matrix loc,real matrix scale,real matrix base,real matrix mass)
{
    real matrix a
    a = (normal((x:-loc):/scale)-base):/mass
    return((a:>0):*a-(a:>1):*(a:-1))
}

real matrix _ib_epquant(real matrix M,real matrix S,real colvector w,real scalar level,
    real matrix base,real matrix mass)
{
    real matrix out,F
    real colvector a,b,t,left
    real scalar j,step,tail
    tail = (1-level)/2
    out = J(rows(M),2,0)
    for (j=1;j<=2;j++) {
        a = rowmin(M-14*S)
        b = rowmax(M+14*S)
        for (step=1;step<=52;step++) {
            t = (a+b)/2
            if (rows(mass)) F = _ib_epcdf(t,M,S,base,mass)
            else F = (S:>0):*normal((t:-M):/(S+(S:==0)))+(S:==0):*(t:>=M)
            left = F*w:<tail
            a = a:+left:*(t-a)
            b = b:+(1:-left):*(t-b)
        }
        out[.,j] = (a+b)/2
        tail = 1-tail
    }
    return(out)
}

real scalar _ib_eprisk(real colvector x,real matrix X,real matrix loc,real matrix scale,
    real matrix l,real matrix base,real matrix mass,real colvector weight)
{
    real matrix dx,F,loss
    dx = x:-loc
    F = _ib_epcdf(x,loc,scale,base,mass)
    loss = (X:-x)+2*(dx:*F+scale:*(normalden(dx:/scale)-normalden(l)):/mass)
    return(100*sum(loss*weight))
}

void _ib_large(real scalar p,real colvector m,real colvector sd,real colvector shift,
    real colvector infl,struct _ib_hard scalar h,struct _ib_sources scalar a,real matrix A,
    real scalar level,struct _ib_post scalar post,struct _ib_result scalar R,real colvector soft)
{
    struct _ib_space scalar w
    struct _ib_epfit scalar prior,fit
    real colvector i,y,u,d,prob,flags,bad,noise,logs,weight,q,center,ym,x,grad,w2,dir
    real matrix B,E,Z,X,T,sigma,loc,scale,l,mass,M,S,base,proj,varying
    real scalar j,k,nb,reg,pr,r,ll,step,initial,alpha,slope,old,err,n
    w = _ib_free(h)
    i = w.i
    E = B = w.E
    y = w.y
    if (rows(i)-rows(E)<=1) {
        h.offset = w.v
        h.active = i
        if (rows(i)) {
            h.offset[i,1] = E'*y
            j = _ib_arg(1:-colsum(E:^2)')
            h.ray = -(E'*E[.,j])
            h.ray[j] = h.ray[j]+1
        }
        return
    }
    nb = rows(a.keys)
    n = 0
    for (reg=1;reg<=2;reg++) {
        if (!(reg==1 ? 1-p : p)) continue
        prob = a.P[.,reg]
        j = sum((prob:>0):&(prob:<1))
        _ib_ok(j<=10,"over ten uncertain sources")
        n = n+2^j
    }
    _ib_ok(n*max((rows(A),cols(A)))<=3000000,"too many cells times source patterns")
    if (rows(soft)) {
        X = A[soft,i]
        Z = X-(X*E')*E
        soft = soft[_ib_ix(rowsum(Z:^2):>1e-24*rowmax((J(rows(soft),1,1),rowsum(X:^2)))),1]
    }
    varying = A[soft,.]
    for (j=1;j<=nb;j++) {
        Z = asarray(a.Z,j)
        B = B \ Z[.,i:+1]
        y = y \ (Z[.,1]-Z[.,2..cols(Z)]*w.v)
    }
    post.c = logs = J(n,1,0)
    post.bad = J(n,nb,0)
    X = J(rows(m),n,0)
    sigma = loc = scale = l = mass = J(rows(i),n,0)
    M = S = J(rows(soft),n,0)
    k = 0
    for (reg=1;reg<=2;reg++) {
        pr = (reg==1 ? 1-p : p)
        if (pr==0) continue
        u = (reg==1 ? m : m+shift)
        d = (reg==1 ? sd : sd:*infl)
        prior = _ib_ep(u,d,w,E,w.y,J(rows(E),1,0),varying,!nb)
        prob = a.P[.,reg]
        flags = _ib_ix((prob:>0):&(prob:<1))
        for (r=0;r<2^rows(flags);r++) {
            bad = prob:==1
            for (j=1;j<=rows(flags);j++) bad[flags[j]] = mod(floor(r/2^(j-1)),2)
            ll = log(pr)
            noise = J(rows(E),1,0)
            for (j=1;j<=nb;j++) {
                noise = noise \ J(a.n[j],1,bad[j] ? a.scale[j]^2 : 1)
                ll = ll+log(bad[j] ? prob[j] : 1-prob[j])
            }
            if (nb) fit = _ib_ep(u,d,w,B,y,noise,varying,1)
            else fit = prior
            k++
            logs[k] = ll+(fit.logZ-prior.logZ)
            post.c[k] = reg==2
            if (nb) post.bad[k,.] = bad'
            X[.,k] = fit.x
            sigma[.,k] = fit.sigma
            loc[.,k] = fit.loc
            scale[.,k] = fit.scale
            l[.,k] = fit.l
            mass[.,k] = fit.mass
            if (rows(soft)) {
                M[.,k] = fit.sums
                S[.,k] = fit.sumsd
            }
        }
    }
    post.w = _ib_norm(logs)
    post.prior = p
    post.approx = 1
    post.scenarios = J(0,5,0)
    center = X*post.w
    T = X[i,.]
    weight = post.w:/colsum(abs(X))'
    q = weight/sum(weight)
    base = normal(l)
    R.stats = center,J(rows(m),1,0),center,center
    R.stats[i,2] = sqrt((sigma:^2+(T:-center[i,1]):^2)*post.w)
    R.stats[i,3..4] = _ib_epquant(loc,scale,post.w,level,base,mass)
    ym = A*center
    R.sums = ym,0*ym,ym,ym
    if (rows(soft)) {
        ym = M*post.w
        R.sums[soft,.] = ym,sqrt((S:^2+(M:-ym):^2)*post.w),_ib_epquant(M,S,post.w,level,J(0,1,0),J(0,1,0))
    }
    x = center[i,1]
    initial = _ib_eprisk(x,T,loc,scale,l,base,mass,weight)
    for (step=1;step<=70;step++) {
        grad = _ib_epcdf(x,loc,scale,base,mass)*q:-.5
        w2 = 1:/rowmax((J(rows(i),1,1e-7),(normalden((x:-loc):/scale):/scale:/mass)*q))
        dir = -w2:*grad
        if (rows(E)) {
            proj = E:*sqrt(w2)'
            dir = dir-w2:*(E'*lusolve(proj*proj',E*dir))
        }
        err = max(abs(dir:/w2))
        if (err<1e-13) break
        alpha = 1
        for (j=1;j<=rows(i);j++) {
            if (dir[j]<0) alpha = min((alpha,.995*(w.lo[j]-x[j])/dir[j]))
            if (dir[j]>0) alpha = min((alpha,.995*(w.hi[j]-x[j])/dir[j]))
        }
        slope = 200*(grad'dir)*sum(weight)
        old = _ib_eprisk(x,T,loc,scale,l,base,mass,weight)
        while (alpha>1e-12 & _ib_eprisk(x+alpha*dir,T,loc,scale,l,base,mass,weight)>old+.01*alpha*slope+1e-13*max((1,old))) alpha = alpha/2
        _ib_ok(alpha>1e-12,"unstable WAPE step")
        x = x+alpha*dir
    }
    _ib_ok(err<1e-13,"WAPE approximation did not converge")
    R.x = center
    R.x[i,1] = x
    R.risk = _ib_eprisk(x,T,loc,scale,l,base,mass,weight) \ initial
}

// Shared partitions. Accumulate a single vector of residuals at the end
// of each sweep, including the two incomplete strips at the edges.
real colvector _ib_axis(real scalar n, real scalar cap, real scalar shift)
{
    real scalar i,m
    real colvector cuts
    m = min((n,cap))
    if (shift) m = max((1,floor(m/2)))
    cuts = 1 \ (m+1)
    for (i=m+1;i<=n;i=i+cap) cuts = cuts \ min((n+1,i+cap))
    return(cuts)
}

void _ib_tilesums(real matrix X, real colvector I, real colvector K, real colvector r, real colvector c)
{
    real scalar a,b
    real colvector i,j
    real matrix Y
    r = J(rows(X),1,0)
    c = J(cols(X),1,0)
    for (a=1;a<rows(I);a++) {
        i = I[a]::(I[a+1]-1)
        for (b=1;b<rows(K);b++) {
            j = K[b]::(K[b+1]-1)
            Y = X[i,j]
            r[i,1] = r[i,1]+rowsum(Y)
            c[j,1] = c[j,1]+colsum(Y)'
        }
    }
}

real matrix _ib_tilefill(real matrix V, real colvector ar, real colvector ac, real colvector I,
    real colvector K, real scalar zero, real scalar err)
{
    real scalar u,k,a,b,sq,old,den,tol
    real matrix G,base,X,P,given
    real colvector i,j,r,c,s,t
    err = 0
    if (!hasmissing(V)) return(V)
    given = V:<.
    base = editmissing(V,0)
    u = max((max(abs(base)),max(abs(ar))/cols(V),max(abs(ac))/rows(V)))
    if (!u) return(base)
    r = (ar-rowsum(base))/u
    c = (ac-colsum(base)')/u
    X = P = J(rows(V),cols(V),0)
    old = 1
    for (k=0;k<=4000;k++) {
        _ib_tilesums(X,I,K,s=.,t=.)
        G = -X:*given
        for (a=1;a<rows(I);a++) {
            i = I[a]::(I[a+1]-1)
            for (b=1;b<rows(K);b++) {
                j = K[b]::(K[b+1]-1)
                G[i,j] = G[i,j]+(r[i,1]-s[i,1])*J(1,rows(j),1)+J(rows(i),1,1)*(c[j,1]-t[j,1])'
            }
        }
        if (zero) for (a=1;a<=min((rows(V),cols(V)));a++) G[a,a]=0
        err = max(abs(G))/max((1,max(abs(X)),max(abs(r)),max(abs(c))))
        if (err<=2e-14) break
        sq = sum(G:^2)
        P = G+(sq/old)*P
        _ib_tilesums(P,I,K,s,t)
        den = s's+t't+sum((P:^2):*given)
        _ib_ok(den>0 & den<.,"reduced completion breakdown")
        X = X+(sq/den)*P
        old = sq
    }
    _ib_ok(err<=2e-14 & !hasmissing(X),"reduced completion did not converge")
    X = base+u*X
    tol = 1e-12*max(abs(X))
    G = abs(X):<=tol
    return(X:*(1:-G)+base:*G:*(abs(base):<=tol))
}

real colvector _ib_tilefactor(real colvector p, real colvector n, real colvector b)
{
    real colvector f
    real scalar i,t
    f = J(rows(b),1,1)
    for (i=1;i<=rows(b);i++) {
        if (!p[i] & !n[i] & !b[i]) continue
        _ib_ok((p[i]>0 | b[i]<0) & (n[i]>0 | b[i]>0),"reduced GRAS: incompatible signs")
        t = abs(b[i])/2+sqrt((b[i]/2)^2+p[i]*n[i])
        f[i] = b[i]>=0 ? t/p[i] : n[i]/t
    }
    _ib_ok(!hasmissing(f) & min(f)>0,"reduced GRAS: invalid factor")
    return(f)
}

real matrix _ib_tilegras(real matrix X, real colvector br, real colvector bc,
    real colvector I, real colvector K, real scalar err)
{
    real scalar u,k,a,b,h
    real matrix Z,Y,F
    real colvector r,c,pr,pc,nr,nc,i,j,f
    u = max((max(abs(X)),max(abs(br)),max(abs(bc))))
    _ib_ok(u>0 & u<.,"invalid reduced table")
    r = br/u
    c = bc/u
    Z = X/u
    for (k=0;k<=1000;k++) {
        for (h=1;h<=2;h++) {
            _ib_tilesums(Z:*(Z:>0),I,K,pr=.,pc=.)
            _ib_tilesums(-Z:*(Z:<0),I,K,nr=.,nc=.)
            if (h==1) {
                err = max(abs((pr-nr-r \ pc-nc-c)))
                if (err<=2e-14) break
                f = _ib_tilefactor(pr,nr,r)
            }
            else f = _ib_tilefactor(pc,nc,c)
            for (a=1;a<rows(I);a++) {
                i = I[a]::(I[a+1]-1)
                for (b=1;b<rows(K);b++) {
                    j = K[b]::(K[b+1]-1)
                    Y = Z[i,j]
                    F = h==1 ? f[i,1] : f[j,1]'
                    Z[i,j] = (Y:*(Y:>0)):*F + (Y:*(Y:<0)):/F
                }
            }
        }
        if (err<=2e-14) break
    }
    Z = Z*u
    _ib_ok(err<=2e-14 & !hasmissing(Z) & all(sign(Z):==sign(X)),
        "reduced GRAS did not converge or lost a sign")
    return(Z)
}

void _ib_reduced(real matrix seed, real matrix center)
{
    real matrix V,A,B
    real colvector d,ar,ac,r,c,I,K,info
    real scalar nr,nc,j,zero,fixed,loss,err,g,h
    d = colshape(_ib_get("reduced",.),1)
    _ib_ok(rows(d)==2 & !hasmissing(d) & min(d)>=3 & all(d:==floor(d)),
        "reduced size needs two integers >= 3")
    V = seed
    nr = rows(V)
    nc = cols(V)
    zero = _ib_vec("zerodiagonal",0,1,0)
    if (zero) for (j=1;j<=min((nr,nc));j++) {
        _ib_ok(V[j,j]>=. | V[j,j]==0,"reduced diagonal must be zero")
        V[j,j] = 0
    }
    r = _ib_vec("brow",.,nr,0)
    c = _ib_vec("bcol",.,nc,0)
    fixed = !any(_ib_vec("serow",0,nr,1) \ _ib_vec("secol",0,nc,1))
    ar = _ib_vec("arow",fixed ? r : rowsum(V),nr,0)
    ac = _ib_vec("acol",fixed ? c : colsum(V)',nc,0)
    if (!hasmissing(V) & st_local("arow")!="") {
        _ib_ok(max(abs((rowsum(V)-ar \ colsum(V)'-ac)))<=1e-6*max(abs((1\ar\ac))),
            "older totals differ from the table")
    }
    _ib_ok(abs(sum(ar)-sum(ac))<=1e-12*max(abs((ar\ac))) &
        (!fixed | abs(sum(r)-sum(c))<=1e-12*max(abs((r\c)))),"reduced margins have different sums")
    for (j=0;j<=1;j++) {
        I = _ib_axis(nr,d[1]-1,j)
        K = _ib_axis(nc,d[2]-1,j)
        A = _ib_tilefill(V,ar,ac,I,K,zero,loss=.)
        err = 0
        if (fixed) B = _ib_tilegras(A,r,c,I,K,err)
        else B = A
        if (!j) {
            seed = A
            center = B
            info = d \ (rows(I)-1) \ (rows(K)-1) \ loss \ err
        }
    }
    g = max(abs(seed-A))/max((1e-300,max(abs(seed)),max(abs(A))))
    h = max(abs(center-B))/max((1e-300,max(abs(center)),max(abs(B))))
    _ib_ok(max((g,h))<=1e-9,"reduced estimates depend on partition")
    _ib_put("reduction",info \ g \ h)
}

void _ib_main()
{
    struct _ib_hard scalar h
    struct _ib_sources scalar a
    struct _ib_post scalar post
    struct _ib_result scalar R
    real matrix seed,center,A,L,range,D,src
    real scalar u,n,nr,nc,k,level,keep,j,p,phi,direct,scalable
    real colvector y,b,s,exact,m,sd,infl,shift,z,c,w
    if (st_local("reduced")!="" & st_local("history")=="") seed = _ib_get("ival",.)
    else seed = st_matrix("e(X_seed)")
    if (st_local("reduced")!="") {
        _ib_reduced(seed,center=.)
        if (st_local("predictiononly")!="") {
            _ib_put("x_seed",seed)
            _ib_put("x",center)
            return
        }
    }
    nr = rows(seed)
    nc = cols(seed)
    n = nr*nc
    level = _ib_vec("level",.95,1,0)
    keep = _ib_vec("keep",0,1,0)
    scalable = _ib_vec("scalable",0,1,0)
    _ib_ok(scalable==0 | scalable==1,"invalid scalable option")
    if (scalable) _ib_ok(st_local("tables")+st_local("directions")+st_local("order")=="" & !keep,
        "scalable requires cell SDs, no integration order and keep(0)")
    _ib_ok(level>0 & level<1 & (keep==0 | keep==1),"invalid level or keep")
    k = length(_ib_get("bsub",J(0,1,0)))
    L = _ib_get("sub",J(0,n,0))
    _ib_ok((k | st_local("sesub")=="") & rows(L)==k & cols(L)==n &
        (!k | (all((L:==0):|(L:==1)) & all(rowsum(L):>0))),"invalid subtotal mask")
    A = (I(nr)#J(1,nc,1)) \ (J(1,nr,1)#I(nc)) \ L
    b = _ib_vec("brow",.,nr,0) \ _ib_vec("bcol",.,nc,0) \ _ib_vec("bsub",J(0,1,0),k,0)
    s = _ib_vec("serow",0,nr,1) \ _ib_vec("secol",0,nc,1) \ _ib_vec("sesub",0,k,1)
    _ib_ok(min(s)>=0,"negative standard error")
    exact = _ib_ix(s:==0)
    if (st_local("reduced")=="") center = any(s[1..(nr+nc)]) ? seed : st_matrix("e(X)")
    y = colshape(center,1)
    u = max(abs(y))
    _ib_ok(!hasmissing(y) & u>0,"invalid gross")
    range = _ib_get("bounds",(.,.))
    if (rows(range)==1) range = J(n,1,1)#range
    _ib_ok(rows(range)==n & cols(range)==2,"invalid bounds")
    h.lo = range[.,1]
    h.offset = J(0,1,0)
    h.hi = range[.,2]
    for (j=1;j<=n;j++) {
        if (h.lo[j]>=.) h.lo[j] = -1e300
        else h.lo[j] = h.lo[j]/u
        if (h.hi[j]>=.) h.hi[j] = 1e300
        else h.hi[j] = h.hi[j]/u
        _ib_ok(h.lo[j]<=h.hi[j] & !(y[j]>0 & h.hi[j]<=0) & !(y[j]<0 & h.lo[j]>=0) &
            !(y[j]==0 & (h.lo[j]>0 | h.hi[j]<0)),"bounds contradict signs")
        if (y[j]>0) h.lo[j] = max((h.lo[j],min((1e-4*y[j]/u,.01*h.hi[j]))))
        else if (y[j]<0) h.hi[j] = min((h.hi[j],max((1e-4*y[j]/u,.01*h.lo[j]))))
        else h.lo[j] = h.hi[j] = 0
    }
    h.C = A[exact,.]
    h.b = b[exact,1]/u
    a = _ib_obs(A,b,s,k,u)
    direct = 0
    if (st_local("tables")!="") post = _ib_discrete(h,u,a)
    else {
        _ib_ok(st_local("changed")+st_local("prob")=="","missing scenarios")
        m = _ib_field("mean",center,nr,nc)
        infl = _ib_field("inflation",10,nr,nc)
        shift = _ib_field("shift",0,nr,nc)/u
        p = _ib_vec("pchange",.02,1,0)
        _ib_ok(min(infl)>=1 & p>=0 & p<=1,"invalid inflation or change probability")
        D = J(n,0,0)
        sd = J(0,1,0)
        if (st_local("directions")!="") {
            D = _ib_get("directions",.)'/u
            _ib_ok(st_local("sd")=="" & rows(D)==n & cols(D)<=4 & !hasmissing(D) &
                all(colsum(abs(D)):>0),"invalid directions or SD")
        }
        else {
            phi = .
            if (st_local("reduced")=="" | st_local("history")!="") phi = st_numscalar("e(rec_phi)")
            if (st_local("sd")!="") sd = _ib_field("sd",.,nr,nc)
            else if (phi>0 & phi<.) sd = sqrt(phi)*sqrt(abs(m))
            else sd = .1*abs(m)
            _ib_ok(min(sd)>=0,"negative prior SD")
            sd = sd/u
        }
        if (scalable) {
            _ib_large(p,m/u,sd,shift,infl,h,a,A,level,post,R,_ib_ix(s:>0))
            direct = scalable = !rows(h.offset)
        }
        if (!scalable) post = _ib_normal(p,m/u,D,sd,shift,infl,h,a,!keep)
        if (!scalable & rows(post.lines)) {
            direct = _ib_line(post,h,A,level,R)
            if (!direct & !rows(post.T)) post = _ib_normal(p,m/u,D,sd,shift,infl,h,a,0)
        }
    }
    w = post.w
    if (!direct) {
        R.stats = _ib_moments(post.T,w,level)
        R.sums = _ib_moments(post.T*A',w,level)
        _ib_decide(post,h,R)
    }
    _ib_ok(_ib_feasible(R.x',h,1e-8) & R.risk[1]<=R.risk[2]+1e-7*max((1,R.risk[2])),"invalid decision")
    if (rows(exact)) R.sums[exact,.] = h.b*(1,0,1,1)
    src = J(rows(a.keys),7,0)
    c = post.c
    for (j=1;j<=rows(a.keys);j++) {
        z = post.bad[.,j]
        src[j,.] = a.n[j],a.P[j,.]*(1-post.prior\post.prior),
            w'*(z,(1:-c):*(1:-z),(1:-c):*z,c:*(1:-z),c:*z)
    }
    _ib_put("x",colshape(u*R.x,nc))
    _ib_put("mean",colshape(u*R.stats[.,1],nc))
    _ib_put("sd",colshape(u*R.stats[.,2],nc))
    _ib_put("lower",colshape(u*R.stats[.,3],nc))
    _ib_put("upper",colshape(u*R.stats[.,4],nc))
    _ib_put("x_seed",seed)
    _ib_put("prediction",center)
    _ib_put("level",level)
    _ib_put("p_change",w'c)
    _ib_put("prior_change",post.prior)
    _ib_put("expected_wape",R.risk)
    _ib_put("copies",sum(a.used:!=(1::rows(s))))
    _ib_put("approximate",post.approx)
    _ib_put("totals",u*(A*R.x,R.sums))
    _ib_put("sources",src)
    _ib_put("source_keys",a.keys)
    _ib_put("counted_as",a.used)
    _ib_put("source",a.groups)
    _ib_put("scenarios",post.scenarios)
    if (keep) {
        _ib_put("support",u*post.T)
        _ib_put("probability",w)
        _ib_put("regime",c)
        _ib_put("errors",post.bad)
    }
}
end
