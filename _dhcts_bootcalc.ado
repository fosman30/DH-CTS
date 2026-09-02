*! _dhcts_bootcalc version 1.4.2 02sep2026
capture program drop _dhcts_bootcalc
program define _dhcts_bootcalc, rclass
    version 16.0

    syntax , ///
        OUTCOMES(varlist min=2 numeric) ///
        TIMES(varlist min=2 numeric) ///
        GROUP(varname numeric) ///
        [ ///
          COUNTS(varlist numeric) ///
          RECURRENT(numlist integer >=1) ///
          TERMINAL(numlist integer >=1) ///
          HORIZON(real 12) ///
        ]

    local nout : word count `outcomes'
    local ntime : word count `times'

    if `nout' != `ntime' {
        exit 198
    }

    tempvar cutoff raw severity score state
    gen double `cutoff' = `horizon'
    gen double `raw' = 0

    local cvars ""
    local qvars ""

    forvalues j = 1/`nout' {
        tempvar ctmp qtmp
        local cvars "`cvars' `ctmp'"
        local qvars "`qvars' `qtmp'"

        local oj : word `j' of `outcomes'
        gen double `ctmp' = cond(`oj'==1,1,0)
        replace `ctmp' = . if missing(`oj')
        gen double `qtmp' = 0
    }

    if "`recurrent'" != "" {
        local k = 0
        foreach j of numlist `recurrent' {
            local ++k
            local cv : word `k' of `counts'
            local oj : word `j' of `outcomes'
            local cj : word `j' of `cvars'

            replace `cj' = `cv'
            replace `cj' = 0 if `oj' == 0
            replace `cj' = 1 if `oj' == 1 & missing(`cj')
        }
    }

    if "`terminal'" != "" {
        foreach j of numlist `terminal' {
            local oj : word `j' of `outcomes'
            local tj : word `j' of `times'

            replace `cutoff' = `tj' ///
                if `oj' == 1 ///
                & !missing(`tj') ///
                & `tj' >= 0 ///
                & `tj' < `cutoff'
        }
    }

    forvalues j = 1/`nout' {
        local oj : word `j' of `outcomes'
        local tj : word `j' of `times'
        local wj = 2^(`j'-1)
        local qj : word `j' of `qvars'

        local ister = 0
        if "`terminal'" != "" {
            foreach z of numlist `terminal' {
                if `z' == `j' local ister = 1
            }
        }

        if `ister' {
            replace `qj' = (`horizon' - `tj')/`horizon' ///
                if `oj' == 1 ///
                & !missing(`tj') ///
                & `tj' >= 0 ///
                & `tj' <= `horizon'
        }
        else {
            replace `qj' = (`horizon' - `tj')/`horizon' ///
                if `oj' == 1 ///
                & !missing(`tj') ///
                & `tj' >= 0 ///
                & `tj' <= `horizon' ///
                & `tj' <= `cutoff'
        }

        replace `raw' = `raw' + `wj'*`qj'
    }

    if "`recurrent'" != "" {
        foreach j of numlist `recurrent' {
            local wj = 2^(`j'-1)
            local cj : word `j' of `cvars'
            replace `raw' = `raw' + `wj' * max(`cj' - 1, 0)
        }
    }

    gen int `state' = 0
    forvalues j = 1/`nout' {
        local cj : word `j' of `cvars'
        replace `state' = `j' if `cj' > 0 & !missing(`cj')
    }

    gen double `severity' = 0
    forvalues j = 1/`nout' {
        local wj = 2^(`j'-1)
        replace `severity' = `wj' if `state' == `j'
    }

    gen double `score' = `severity' + .99 * (`raw'/(1 + `raw'))

    quietly levelsof `group' if !missing(`group'), local(grps)
    local ng : word count `grps'
    if `ng' != 2 {
        exit 459
    }

    local g1 : word 1 of `grps'
    local g2 : word 2 of `grps'

    quietly summarize `score' if `group' == `g1'
    local mean1 = r(mean)

    quietly summarize `score' if `group' == `g2'
    local mean2 = r(mean)

    preserve

    tempvar pid
    gen long `pid' = _n
    tempfile master grp1 grp2
    save `master', replace

    keep if `group' == `g1'
    keep `pid' `score'
    rename `pid' id1
    rename `score' score1
    save `grp1', replace

    use `master', clear
    keep if `group' == `g2'
    keep `pid' `score'
    rename `pid' id2
    rename `score' score2
    save `grp2', replace

    use `grp2', clear
    cross using `grp1'

    gen double __dhcts_diff = score1 - score2

    quietly count
    local npairs = r(N)

    quietly count if __dhcts_diff > 1e-12
    local n_g2better = r(N)

    quietly count if __dhcts_diff < -1e-12
    local n_g1better = r(N)

    quietly count if abs(__dhcts_diff) <= 1e-12
    local n_tie = r(N)

    local netbenefit = (`n_g2better' - `n_g1better')/`npairs'

    restore

    return scalar mean_difference = `mean1' - `mean2'
    return scalar netbenefit = `netbenefit'
    return scalar P_group2_better = `n_g2better'/`npairs'
    return scalar P_group1_better = `n_g1better'/`npairs'
    return scalar P_tie = `n_tie'/`npairs'
end
