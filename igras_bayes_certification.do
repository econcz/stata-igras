version 16.0

tempname V S T P C X W L
matrix `V' = (60,40\40,60)
matrix `S' = (100,100)
matrix `T' = (60,40,40,60\70,30,30,70)
matrix `P' = (.6,.4)
matrix `C' = (0,1)
igras_bayes, ival(`V') brow(`S') bcol(`S') tables(`T') prob(`P') changed(`C')
matrix `X' = r(x)
matrix `W' = r(expected_wape)
assert mreldif(`X',`V') < 1e-11
assert abs(`W'[1,1]-8) < 1e-10
matrix `V'[1,1] = .
matrix `L' = (3,3)
igras_reduced, ival(`V') brow(`S') bcol(`S') reduced(`L')
matrix `X' = r(x)
assert abs(`X'[1,1]-60) < 1e-10
