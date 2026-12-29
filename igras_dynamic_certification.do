version 16.0

tempname V S T P Q X
matrix `V' = (60,40\40,60)
matrix `S' = (100,100)
matrix `T' = (60,40,40,60\70,30,30,70)
matrix `P' = (.6,.4)
matrix `Q' = (1,0,0,0\0,1,0,1)
igras_dynamic, ival(`V') brow(`S') bcol(`S') tables(`T') prob(`P') query(`Q')
matrix `X' = r(acquisition)
assert abs(`X'[1,3]-8) < 1e-10
assert abs(`X'[2,3]) < 1e-10

* Equal and opposite log likelihoods restore the initial odds.
tempname H L W D
matrix `H' = (60,40,40,60)
matrix `L' = (1,0,0,0)
igras_dynamic, ival(`V') brow(`S') bcol(`S') history(`H') tables(`T')        ///
	prob(`P') innovation(.25) individual(0) pooled(0) robust(0)              ///
	sub(`L') bsub(70) sesub(.125) pbad(0)
matrix `W' = r(weights)
assert abs(`W'[1,4]-.6) < 1e-11 & abs(`W'[2,4]-.4) < 1e-11
igras_dynamic, ival(`V') brow(`S') bcol(`S') history(`H') tables(`T')        ///
	innovation(1) individual(1e10) pooled(0)
matrix `D' = r(forecast_sd)
assert abs(`D'[1,1]-sqrt(2)) < 1e-11
