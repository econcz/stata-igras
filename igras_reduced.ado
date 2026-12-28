*! version 2.2.0  29dec2026  I I Bolotov
program define igras_reduced, rclass
    version 16.0
    syntax , IVAL(name) BROW(string) BCOL(string) REDUCED(string) ///
        [AROW(string) ACOL(string) ZERODIAGONAL(string)]
    igras_bayes `0' predictiononly
    return add
end
