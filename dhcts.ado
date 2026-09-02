*! dhcts version 1.4.2 02sep2026
*! Dua-Hollnagel Clinical Trajectory Score (DH-CTS)
*! Hierarchy-preserving clinical trajectory score
*! Authors and affiliations:
*!   Fauzia Hollnagel, PhD. Department of Medicine, School of Medicine and Public Health, University of Wisconsin-Madison, Madison, WI
*!   Anahita Dua, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!   Shiv Patel, BA. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!   Shezan Fouzdar, MBBS, MS. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!   Marc Bonaca, MD. Department of Cardiovascular Medicine, University of Colorado School of Medicine, Denver, CO
*!   Isabella Cieri, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!   Adriana Rodriguez, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!   Radha Bansal, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!   Swechha Bhatt, MD. Division of Vascular and Endovascular Surgery, Heart and Vascular Institute, Department of Surgery, Massachusetts General Hospital/Harvard Medical School, Boston, MA
*!
*! Citation:
*!   If you use DH-CTS in published work, please cite the Dua-Hollnagel Clinical
*!   Trajectory Score methodology and the DH-CTS Stata software.
*!
*! Outcomes must be ordered from least severe to most severe.

capture program drop dhcts
program define dhcts, rclass
    version 16.0

    syntax , ///
        OUTCOMES(varlist min=2 numeric) ///
        TIMES(varlist min=2 numeric) ///
        [ ///
          COUNTS(varlist numeric) ///
          RECURRENT(numlist integer >=1) ///
          TERMINAL(numlist integer >=1) ///
          GROUP(varname numeric) ///
          HORIZON(real 12) ///
          BOOTstrap(integer 0) ///
          SEED(integer 8122026) ///
          GRAPH(string) ///
          TABLES(string) ///
          EXPORT(string asis) ///
          GENerate(name) ///
          STATE(name) ///
          MODifier(name) ///
          REPLACE ///
          NODISPLAY ///
        ]

    if `horizon' <= 0 {
        di as error "horizon() must be greater than 0"
        exit 198
    }

    if `bootstrap' < 0 {
        di as error "bootstrap() must be 0 or a positive integer"
        exit 198
    }

    if `bootstrap' > 0 & "`group'" == "" {
        di as error "bootstrap() requires group()"
        exit 198
    }

    if "`graph'" != "" {
        local graph = lower("`graph'")
        if !inlist("`graph'","hierarchy","trajectory","pairwise","classification","netbenefit","all") {
            di as error "graph() must be hierarchy, trajectory, pairwise, classification, netbenefit, or all"
            exit 198
        }
        if inlist("`graph'","trajectory","pairwise","classification","netbenefit","all") & "`group'" == "" {
            di as error "graph(`graph') requires group()"
            exit 198
        }
    }

    if "`tables'" != "" {
        local tables = lower("`tables'")
        if !inlist("`tables'","main","recurrence","all") {
            di as error "tables() must be main, recurrence, or all"
            exit 198
        }
        if "`group'" == "" {
            di as error "tables(`tables') requires group()"
            exit 198
        }
    }

    if `"`export'"' != "" & "`tables'" == "" {
        di as error "export() requires tables()"
        exit 198
    }

    local nout : word count `outcomes'
    local ntime : word count `times'

    if `nout' != `ntime' {
        di as error "outcomes() and times() must contain the same number of variables"
        exit 198
    }

    if `nout' < 2 {
        di as error "DH-CTS requires at least two ordered outcomes"
        exit 198
    }

    if `nout' > 30 {
        di as error "DH-CTS currently supports at most 30 ordered outcomes"
        exit 198
    }

    foreach v of local outcomes {
        quietly count if !missing(`v') & !inlist(`v',0,1)
        if r(N) > 0 {
            di as error "`v' must be coded 0/1; missing values are allowed"
            exit 459
        }
    }

    if "`counts'" != "" & "`recurrent'" == "" {
        di as error "counts() requires recurrent()"
        exit 198
    }

    if "`recurrent'" != "" & "`counts'" == "" {
        di as error "recurrent() requires counts()"
        exit 198
    }

    if "`recurrent'" != "" {
        local nrec : word count `recurrent'
        local ncounts : word count `counts'

        if `nrec' != `ncounts' {
            di as error "recurrent() and counts() must contain the same number of entries"
            exit 198
        }

        foreach j of numlist `recurrent' {
            if `j' < 1 | `j' > `nout' {
                di as error "recurrent() indices must be between 1 and `nout'"
                exit 198
            }
        }
    }

    if "`terminal'" != "" {
        foreach j of numlist `terminal' {
            if `j' < 1 | `j' > `nout' {
                di as error "terminal() indices must be between 1 and `nout'"
                exit 198
            }
        }
    }

    if "`generate'" == "" local generate "dhcts_score"
    if "`state'"    == "" local state    "dhcts_state"
    if "`modifier'" == "" local modifier "dhcts_modifier"

    foreach newvar in `generate' `state' `modifier' {
        capture confirm variable `newvar'
        if !_rc {
            if "`replace'" == "" {
                di as error "variable `newvar' already exists; specify replace or choose another name"
                exit 110
            }
            drop `newvar'
        }
    }

    tempvar cutoff raw severity timingcomp recurcomp
    gen double `cutoff' = `horizon'
    gen double `raw' = 0
    gen double `timingcomp' = 0
    gen double `recurcomp' = 0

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

            quietly count if !missing(`cj') & `cj' < 0
            if r(N) > 0 {
                di as error "`cv' contains negative counts"
                exit 459
            }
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

        local ister = 0
        if "`terminal'" != "" {
            foreach z of numlist `terminal' {
                if `z' == `j' local ister = 1
            }
        }

        local qj : word `j' of `qvars'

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
        replace `timingcomp' = `timingcomp' + `wj'*`qj'
    }

    if "`recurrent'" != "" {
        foreach j of numlist `recurrent' {
            local wj = 2^(`j'-1)
            local cj : word `j' of `cvars'
            replace `raw' = `raw' + `wj' * max(`cj' - 1, 0)
            replace `recurcomp' = `recurcomp' + `wj' * max(`cj' - 1, 0)
        }
    }

    gen int `state' = 0

    forvalues j = 1/`nout' {
        local cj : word `j' of `cvars'
        replace `state' = `j' if `cj' > 0 & !missing(`cj')
    }

    label variable `state' "DH-CTS highest hierarchical outcome state"

    capture label drop dhcts_state_lbl
    label define dhcts_state_lbl 0 "No event"
    forvalues j = 1/`nout' {
        label define dhcts_state_lbl `j' "Outcome `j'", add
    }
    label values `state' dhcts_state_lbl

    gen double `severity' = 0
    forvalues j = 1/`nout' {
        local wj = 2^(`j'-1)
        replace `severity' = `wj' if `state' == `j'
    }

    gen double `modifier' = .99 * (`raw'/(1 + `raw'))
    label variable `modifier' "DH-CTS bounded timing/recurrence modifier"

    gen double `generate' = `severity' + `modifier'
    label variable `generate' "Dua-Hollnagel Clinical Trajectory Score"

    local hierarchy_fail = 0
    forvalues j = 1/`=`nout'-1' {
        local nextw = 2^`j'
        quietly count if `state' == `j' & `generate' >= `nextw'
        local hierarchy_fail = `hierarchy_fail' + r(N)
    }

    if `hierarchy_fail' > 0 {
        di as error "Internal DH-CTS hierarchy validation failed"
        exit 459
    }

    quietly summarize `generate'
    return scalar N       = r(N)
    return scalar mean    = r(mean)
    return scalar sd      = r(sd)
    return scalar min     = r(min)
    return scalar max     = r(max)
    return scalar horizon = `horizon'
    return scalar noutcomes = `nout'
    return scalar hierarchy_failures = `hierarchy_fail'

    return local scorevar "`generate'"
    return local statevar "`state'"
    return local modifiervar "`modifier'"
    return local outcomes "`outcomes'"
    return local times "`times'"
    return local terminal "`terminal'"
    return local recurrent "`recurrent'"

    if "`group'" != "" {
        quietly levelsof `group' if !missing(`group'), local(grps)
        local ng : word count `grps'

        if `ng' != 2 {
            di as error "group() must contain exactly two nonmissing values"
            exit 459
        }

        local g1 : word 1 of `grps'
        local g2 : word 2 of `grps'

        quietly summarize `generate' if `group' == `g1'
        local N1 = r(N)
        local M1 = r(mean)

        quietly summarize `generate' if `group' == `g2'
        local N2 = r(N)
        local M2 = r(mean)

        return scalar group1 = `g1'
        return scalar group2 = `g2'
        return scalar N_group1 = `N1'
        return scalar N_group2 = `N2'
        return scalar mean_group1 = `M1'
        return scalar mean_group2 = `M2'
        return scalar mean_difference = `M1' - `M2'

        preserve
        tempvar pid
        gen long `pid' = _n

        tempfile master grp1 grp2
        save `master', replace

        keep if `group' == `g1'
        keep `pid' `generate' `state' `timingcomp' `recurcomp'
        rename `pid' id1
        rename `generate' score1
        rename `state' state1
        rename `timingcomp' timing1
        rename `recurcomp' recur1
        save `grp1', replace

        use `master', clear
        keep if `group' == `g2'
        keep `pid' `generate' `state' `timingcomp' `recurcomp'
        rename `pid' id2
        rename `generate' score2
        rename `state' state2
        rename `timingcomp' timing2
        rename `recurcomp' recur2
        save `grp2', replace

        use `grp2', clear
        cross using `grp1'

        gen double dhcts_pairdiff = score1 - score2
        gen byte dhcts_pairresult = 0
        replace dhcts_pairresult = 1  if dhcts_pairdiff >  1e-12
        replace dhcts_pairresult = -1 if dhcts_pairdiff < -1e-12

        quietly count
        local npairs = r(N)

        quietly count if dhcts_pairresult == 1
        local n_g2better = r(N)

        quietly count if dhcts_pairresult == -1
        local n_g1better = r(N)

        quietly count if dhcts_pairresult == 0
        local n_tie = r(N)

        quietly summarize dhcts_pairdiff
        local pair_mean_diff = r(mean)

        local p_g2better = `n_g2better'/`npairs'
        local p_g1better = `n_g1better'/`npairs'
        local p_tie      = `n_tie'/`npairs'
        local netbenefit = (`n_g2better' - `n_g1better')/`npairs'

        /* Hierarchical attribution: severity -> timing -> recurrence */
        gen byte dhcts_attribution = .

        replace dhcts_attribution = 1 if state2 < state1
        replace dhcts_attribution = -1 if state2 > state1

        replace dhcts_attribution = 2 if ///
            state2 == state1 & ///
            timing2 < timing1 - 1e-10

        replace dhcts_attribution = -2 if ///
            state2 == state1 & ///
            timing2 > timing1 + 1e-10

        replace dhcts_attribution = 3 if ///
            state2 == state1 & ///
            abs(timing2-timing1) <= 1e-10 & ///
            recur2 < recur1

        replace dhcts_attribution = -3 if ///
            state2 == state1 & ///
            abs(timing2-timing1) <= 1e-10 & ///
            recur2 > recur1

        replace dhcts_attribution = 0 if ///
            state2 == state1 & ///
            abs(timing2-timing1) <= 1e-10 & ///
            abs(recur2-recur1) <= 1e-10

        quietly count if dhcts_attribution == 1
        local na_g2sev = r(N)
        quietly count if dhcts_attribution == -1
        local na_g1sev = r(N)
        quietly count if dhcts_attribution == 2
        local na_g2tim = r(N)
        quietly count if dhcts_attribution == -2
        local na_g1tim = r(N)
        quietly count if dhcts_attribution == 3
        local na_g2rec = r(N)
        quietly count if dhcts_attribution == -3
        local na_g1rec = r(N)
        quietly count if dhcts_attribution == 0
        local na_equiv = r(N)

        local p_g2_severity = `na_g2sev'/`npairs'
        local p_g1_severity = `na_g1sev'/`npairs'
        local p_g2_timing   = `na_g2tim'/`npairs'
        local p_g1_timing   = `na_g1tim'/`npairs'
        local p_g2_recur    = `na_g2rec'/`npairs'
        local p_g1_recur    = `na_g1rec'/`npairs'
        local p_attr_equiv  = `na_equiv'/`npairs'

        local net_severity = `p_g2_severity' - `p_g1_severity'
        local net_timing   = `p_g2_timing' - `p_g1_timing'
        local net_recur    = `p_g2_recur' - `p_g1_recur'

        restore

        return scalar npairs = `npairs'
        return scalar P_group2_better = `p_g2better'
        return scalar P_group1_better = `p_g1better'
        return scalar P_tie = `p_tie'
        return scalar netbenefit_group2 = `netbenefit'
        return scalar pair_mean_difference = `pair_mean_diff'
        return scalar P_group2_severity_advantage = `p_g2_severity'
        return scalar P_group1_severity_advantage = `p_g1_severity'
        return scalar P_group2_timing_advantage = `p_g2_timing'
        return scalar P_group1_timing_advantage = `p_g1_timing'
        return scalar P_group2_recurrence_advantage = `p_g2_recur'
        return scalar P_group1_recurrence_advantage = `p_g1_recur'
        return scalar P_attribution_equivalent = `p_attr_equiv'
        return scalar net_severity_advantage_group2 = `net_severity'
        return scalar net_timing_advantage_group2 = `net_timing'
        return scalar net_recurrence_advantage_group2 = `net_recur'

        /*----------------------------------------------------------*
          Patient-level stratified bootstrap inference

          Patients are resampled WITH replacement within group.
          DH-CTS and the all-pairs net trajectory benefit are fully
          recomputed in every replication.
        *----------------------------------------------------------*/
        if `bootstrap' > 0 {

            local recopt ""
            local termopt ""

            if "`recurrent'" != "" {
                local recopt "recurrent(`recurrent') counts(`counts')"
            }

            if "`terminal'" != "" {
                local termopt "terminal(`terminal')"
            }

            tempfile bsresults bsmaster
            tempname posth

            preserve
            save `bsmaster', replace

            postfile `posth' double netbenefit mean_difference ///
                p_group2 p_group1 p_tie using `bsresults', replace

            quietly set seed `seed'

            forvalues b = 1/`bootstrap' {
                use `bsmaster', clear

                quietly bsample, strata(`group')

                quietly _dhcts_bootcalc, ///
                    outcomes(`outcomes') ///
                    times(`times') ///
                    group(`group') ///
                    horizon(`horizon') ///
                    `recopt' ///
                    `termopt'

                post `posth' (r(netbenefit)) (r(mean_difference)) ///
                    (r(P_group2_better)) (r(P_group1_better)) (r(P_tie))
            }

            postclose `posth'

            use `bsresults', clear

            quietly _pctile netbenefit, p(2.5 97.5)
            local net_lci = r(r1)
            local net_uci = r(r2)

            quietly summarize netbenefit
            local boot_mean = r(mean)
            local boot_se   = r(sd)
            local B         = r(N)

            quietly count if netbenefit <= 0
            local nle0 = r(N)

            quietly count if netbenefit >= 0
            local nge0 = r(N)

            local pboot = 2 * min((`nle0'+1)/(`B'+1), ///
                                  (`nge0'+1)/(`B'+1))
            if `pboot' > 1 local pboot = 1

            quietly _pctile mean_difference, p(2.5 97.5)
            local md_lci = r(r1)
            local md_uci = r(r2)

            quietly summarize mean_difference
            local md_boot_mean = r(mean)
            local md_boot_se   = r(sd)

            quietly count if mean_difference <= 0
            local md_nle0 = r(N)

            quietly count if mean_difference >= 0
            local md_nge0 = r(N)

            local md_pboot = 2 * min((`md_nle0'+1)/(`B'+1), ///
                                     (`md_nge0'+1)/(`B'+1))
            if `md_pboot' > 1 local md_pboot = 1

            quietly _pctile p_group2, p(2.5 97.5)
            local p2_lci = r(r1)
            local p2_uci = r(r2)

            quietly _pctile p_group1, p(2.5 97.5)
            local p1_lci = r(r1)
            local p1_uci = r(r2)

            quietly _pctile p_tie, p(2.5 97.5)
            local pt_lci = r(r1)
            local pt_uci = r(r2)

            restore

            return scalar bootstrap_reps = `B'
            return scalar bootstrap_seed = `seed'
            return scalar netbenefit_boot_mean = `boot_mean'
            return scalar netbenefit_boot_se = `boot_se'
            return scalar netbenefit_lci = `net_lci'
            return scalar netbenefit_uci = `net_uci'
            return scalar netbenefit_p = `pboot'
            return scalar meandiff_boot_mean = `md_boot_mean'
            return scalar meandiff_boot_se = `md_boot_se'
            return scalar meandiff_lci = `md_lci'
            return scalar meandiff_uci = `md_uci'
            return scalar meandiff_p = `md_pboot'
            return scalar P_group2_better_lci = `p2_lci'
            return scalar P_group2_better_uci = `p2_uci'
            return scalar P_group1_better_lci = `p1_lci'
            return scalar P_group1_better_uci = `p1_uci'
            return scalar P_tie_lci = `pt_lci'
            return scalar P_tie_uci = `pt_uci'
        }
    }

    if "`nodisplay'" == "" {
        di ""
        di as result "Dua-Hollnagel Clinical Trajectory Score (DH-CTS)"
        di as text "{hline 74}"
        di as text "Ordered outcomes: least severe -> most severe"
        di as text "Number of outcomes = " as result `nout'
        di as text "Follow-up horizon   = " as result %9.3g `horizon'
        di ""

        di as text "Fixed hierarchical weights"
        forvalues j = 1/`nout' {
            local wj = 2^(`j'-1)
            local oj : word `j' of `outcomes'
            di as text "  Outcome " %2.0f `j' ///
                " (" "`oj'" ")" ///
                _col(45) as result %10.0g `wj'
        }

        if "`terminal'" != "" {
            di ""
            di as text "Terminal/cutoff outcome indices: " as result "`terminal'"
        }

        if "`recurrent'" != "" {
            di as text "Recurrent outcome indices:       " as result "`recurrent'"
        }

        di as text "{hline 74}"
        di as text "Patient-level DH-CTS"
        tabstat `generate', statistics(n mean sd p25 median p75 min max)

        if "`group'" != "" {
            di ""
            di as text "DH-CTS by group"
            tabstat `generate', by(`group') statistics(n mean sd p25 median p75 min max)

            di ""
            di as text "Mean DH-CTS difference (Group 1 - Group 2): " ///
                as result %8.4f (`M1' - `M2')
            if `bootstrap' > 0 {
                di as text "Bootstrap 95% CI for mean difference: " ///
                    as result %8.4f `md_lci' " to " %8.4f `md_uci'
                di as text "Empirical two-sided bootstrap P = " ///
                    as result %7.4f `md_pboot'
            }

            di ""
            di as text "All-pairs trajectory comparison"
            di as text "Group 1 value: " as result `g1'
            di as text "Group 2 value: " as result `g2'
            di as text "Number of Group 2 x Group 1 pairs: " as result %12.0fc `npairs'
            di ""
            di as text "Group 2 favorable: " as result %6.2f (100*`p_g2better') "%"
            di as text "Equivalent trajectory: " as result %6.2f (100*`p_tie') "%"
            di as text "Group 1 favorable: " as result %6.2f (100*`p_g1better') "%"
            di as text "Net trajectory benefit for Group 2: " ///
                as result %7.2f (100*`netbenefit') " percentage points"

            if `bootstrap' > 0 {
                di as text "Bootstrap 95% CI: " ///
                    as result %7.2f (100*`net_lci') ///
                    " to " %7.2f (100*`net_uci') ///
                    " percentage points"
                di as text "Empirical two-sided bootstrap P = " ///
                    as result %7.4f `pboot'
                di as text "Bootstrap replications: " ///
                    as result %9.0f `B'
            }

            di ""
            di as text "Hierarchical trajectory-advantage attribution"
            di as text "  Clinical severity: Group 2 " ///
                as result %6.2f (100*`p_g2_severity') "%" ///
                as text " vs Group 1 " ///
                as result %6.2f (100*`p_g1_severity') "%" ///
                as text "; net " ///
                as result %7.2f (100*`net_severity') " pp"
            di as text "  Event timing:      Group 2 " ///
                as result %6.2f (100*`p_g2_timing') "%" ///
                as text " vs Group 1 " ///
                as result %6.2f (100*`p_g1_timing') "%" ///
                as text "; net " ///
                as result %7.2f (100*`net_timing') " pp"
            di as text "  Recurrence:        Group 2 " ///
                as result %6.2f (100*`p_g2_recur') "%" ///
                as text " vs Group 1 " ///
                as result %6.2f (100*`p_g1_recur') "%" ///
                as text "; net " ///
                as result %7.2f (100*`net_recur') " pp"
            di as text "  Equivalent on attribution hierarchy: " ///
                as result %6.2f (100*`p_attr_equiv') "%"
        }

        di as text "{hline 74}"
        di as text "Generated score:    " as result "`generate'"
        di as text "Generated state:    " as result "`state'"
        di as text "Generated modifier: " as result "`modifier'"
        di as text "Use {cmd:return list} to view stored results."
    }

    /*==============================================================*
      15. OPTIONAL GRAPHS
    *==============================================================*/

    if "`graph'" != "" {

        /*----------------------------------------------------------*
          A. DH-CTS CONCEPT / HIERARCHY DIAGRAM

          Presentation-style design:
          ordered outcome symbols + arrows + explanatory framework.
        *----------------------------------------------------------*/
        if inlist("`graph'","hierarchy","all") {

            /* Capture labels before clearing the working dataset */
            forvalues j = 1/`nout' {
                local oj : word `j' of `outcomes'
                local vlab`j' : variable label `oj'
                if `"`vlab`j''"' == "" local vlab`j' "`oj'"
                local wlab`j' = 2^(`j'-1)
            }

            preserve
            clear
            set obs `nout'

            gen double __x = _n
            gen double __y = 5
            gen int __outcome = _n

            /* Arrowhead positions between adjacent outcomes */
            gen double __arrowx = .
            if `nout' > 1 {
                forvalues j = 1/`=`nout'-1' {
                    replace __arrowx = `j' + .80 in `j'
                }
            }
            gen double __arrowy = 5

            /*------------------------------------------------------*
              Construct the horizontal connecting segments.
              Up to 30 outcomes are supported by the score; the
              concept graph scales automatically.
            *------------------------------------------------------*/

            local plots ""

            if `nout' > 1 {
                forvalues j = 1/`=`nout'-1' {
                    local x1 = `j' + .20
                    local x2 = `j' + .80
                    local plots `"`plots' (pci 5 `x1' 5 `x2', lcolor(gs10) lwidth(medthick))"'
                }
            }

            local plots `"`plots' (scatter __arrowy __arrowx if _n<`nout', msymbol(>) mcolor(gs8) msize(medsmall))"'

            /* Outcome marker styles. First four reproduce the
               presentation palette from the original concept figure.
               Additional outcomes cycle through readable marker styles. */

            forvalues j = 1/`nout' {

                local sym "O"
                local clr `"70 70 70"'

                if `j' == 1 {
                    local sym "S"
                    local clr `"55 126 184"'
                }
                else if `j' == 2 {
                    local sym "D"
                    local clr `"255 190 70"'
                }
                else if `j' == 3 {
                    local sym "T"
                    local clr `"230 110 45"'
                }
                else if `j' == 4 {
                    local sym "O"
                    local clr `"190 45 45"'
                }
                else {
                    local rem = mod(`j'-5,4)
                    if `rem' == 0 local sym "S"
                    if `rem' == 1 local sym "D"
                    if `rem' == 2 local sym "T"
                    if `rem' == 3 local sym "O"
                }

                local plots `"`plots' (scatter __y __x if __outcome==`j', msymbol(`sym') mcolor("`clr'") msize(vlarge))"'
            }

            /* Dynamic x center and graph range */
            local xmid = (`nout' + 1)/2
            local xmax = `nout' + .55

            /* Build text() calls for outcome labels */
            local textopts ""

            forvalues j = 1/`nout' {

                local clr `"70 70 70"'
                if `j' == 1 local clr `"55 126 184"'
                else if `j' == 2 local clr `"190 135 25"'
                else if `j' == 3 local clr `"200 85 30"'
                else if `j' == 4 local clr `"175 35 35"'

                local textopts `"`textopts' text(5.70 `j' "`vlab`j''" "Weight = `wlab`j''", size(medsmall) color("`clr'") justification(center))"'
            }

            twoway ///
                `plots' ///
                , ///
                text(6.35 `xmid' ///
                    "INCREASING CLINICAL SEVERITY", ///
                    size(medsmall) color(gs5)) ///
                `textopts' ///
                text(3.75 `xmid' ///
                    "Severity  +  Timing  +  Recurrence", ///
                    size(medium) color(gs3)) ///
                text(2.85 `xmid' ///
                    "Dua-Hollnagel Clinical Trajectory Score", ///
                    size(large) color(navy)) ///
                text(2.05 `xmid' ///
                    "DH-CTS = Severity Tier + Trajectory Modifier", ///
                    size(medlarge) color(gs2)) ///
                text(1.15 `xmid' ///
                    "Higher score = greater clinical trajectory burden", ///
                    size(medsmall) color(gs4)) ///
                xscale(range(.45 `xmax') off) ///
                yscale(range(.7 6.7) off) ///
                xlabel(none) ///
                ylabel(none) ///
                xtitle("") ///
                ytitle("") ///
                legend(off) ///
                graphregion(color(white) margin(medium)) ///
                plotregion(color(white) margin(medium)) ///
                name(DHCTS_Hierarchy, replace)

            restore
        }

        /*----------------------------------------------------------*
          B. Observed group trajectory curve

          The curve evaluates accumulated DH-CTS at integer monthly
          follow-up points from 0 through horizon().
        *----------------------------------------------------------*/
        if inlist("`graph'","trajectory","all") {

            preserve

            quietly levelsof `group' if !missing(`group'), local(grps)
            local gg1 : word 1 of `grps'
            local gg2 : word 2 of `grps'

            local glabname : value label `group'
            local gg1lab "`gg1'"
            local gg2lab "`gg2'"

            if "`glabname'" != "" {
                local tmp1 : label `glabname' `gg1'
                local tmp2 : label `glabname' `gg2'
                if `"`tmp1'"' != "" local gg1lab `"`tmp1'"'
                if `"`tmp2'"' != "" local gg2lab `"`tmp2'"'
            }

            tempfile original trajres
            save `original', replace

            tempname ph
            postfile `ph' double month mean1 mean2 using `trajres', replace

            local Hceil = ceil(`horizon')

            forvalues mm = 0/`Hceil' {

                local curtime = `mm'
                if `curtime' > `horizon' local curtime = `horizon'

                use `original', clear

                tempvar traw tstate tcut tsev tscore
                gen double `tcut' = `curtime'
                gen double `traw' = 0
                gen int `tstate' = 0

                /* Terminal cutoff occurring by current month */
                if "`terminal'" != "" {
                    foreach j of numlist `terminal' {
                        local oj : word `j' of `outcomes'
                        local tj : word `j' of `times'

                        replace `tcut' = `tj' ///
                            if `oj' == 1 ///
                            & !missing(`tj') ///
                            & `tj' >= 0 ///
                            & `tj' <= `curtime' ///
                            & `tj' < `tcut'
                    }
                }

                /* Timing burden and current worst state */
                forvalues j = 1/`nout' {

                    local oj : word `j' of `outcomes'
                    local tj : word `j' of `times'
                    local wj = 2^(`j'-1)

                    tempvar tq
                    gen double `tq' = 0

                    local ister = 0
                    if "`terminal'" != "" {
                        foreach z of numlist `terminal' {
                            if `z' == `j' local ister = 1
                        }
                    }

                    if `ister' {
                        replace `tq' = (`horizon' - `tj')/`horizon' ///
                            if `oj' == 1 ///
                            & !missing(`tj') ///
                            & `tj' >= 0 ///
                            & `tj' <= `curtime' ///
                            & `tj' <= `horizon'
                    }
                    else {
                        replace `tq' = (`horizon' - `tj')/`horizon' ///
                            if `oj' == 1 ///
                            & !missing(`tj') ///
                            & `tj' >= 0 ///
                            & `tj' <= `curtime' ///
                            & `tj' <= `horizon' ///
                            & `tj' <= `tcut'
                    }

                    replace `traw' = `traw' + `wj'*`tq'

                    replace `tstate' = `j' ///
                        if `oj' == 1 ///
                        & !missing(`tj') ///
                        & `tj' >= 0 ///
                        & `tj' <= `curtime' ///
                        & `tj' <= `horizon'
                }

                /* Recurrence counts do not contain recurrence dates.
                   To avoid assigning future recurrent events early,
                   recurrence burden is incorporated only at horizon. */
                if "`recurrent'" != "" & abs(`curtime' - `horizon') < 1e-10 {

                    local kk = 0

                    foreach j of numlist `recurrent' {

                        local ++kk
                        local cv : word `kk' of `counts'
                        local oj : word `j' of `outcomes'
                        local wj = 2^(`j'-1)

                        tempvar rc
                        gen double `rc' = `cv'

                        replace `rc' = 0 if `oj' == 0
                        replace `rc' = 1 if `oj' == 1 & missing(`rc')

                        replace `traw' = `traw' + ///
                            `wj'*max(`rc'-1,0)
                    }
                }

                gen double `tsev' = 0

                forvalues j = 1/`nout' {
                    local wj = 2^(`j'-1)
                    replace `tsev' = `wj' if `tstate' == `j'
                }

                gen double `tscore' = ///
                    `tsev' + .99*(`traw'/(1+`traw'))

                quietly summarize `tscore' if `group' == `gg1'
                local tm1 = r(mean)

                quietly summarize `tscore' if `group' == `gg2'
                local tm2 = r(mean)

                post `ph' (`curtime') (`tm1') (`tm2')

                if `curtime' == `horizon' continue, break
            }

            postclose `ph'

            use `trajres', clear
            sort month

            local m1txt = string(`M1',"%5.3f")
            local m2txt = string(`M2',"%5.3f")
            local dftxt = string((`M1'-`M2'),"%5.3f")

            local trajnote ///
                `"12-month mean DH-CTS: `gg1lab' `m1txt' vs `gg2lab' `m2txt'; difference = `dftxt'"'

            if `bootstrap' > 0 {
                local lcitxt = string(`md_lci',"%5.3f")
                local ucitxt = string(`md_uci',"%5.3f")
                local ptxt = string(`md_pboot',"%5.3f")

                local trajnote ///
                    `"12-month mean DH-CTS: `gg1lab' `m1txt' vs `gg2lab' `m2txt'; difference = `dftxt' (95% CI `lcitxt' to `ucitxt'), P=`ptxt'"'
            }

            twoway ///
                (line mean1 month, ///
                    sort ///
                    lcolor(navy) ///
                    lwidth(medthick)) ///
                (line mean2 month, ///
                    sort ///
                    lcolor(maroon) ///
                    lpattern(dash) ///
                    lwidth(medthick)) ///
                , ///
                title("DH-CTS Clinical Trajectories Over Time") ///
                subtitle("Mean accumulated clinical trajectory burden") ///
                xtitle("Months since index procedure") ///
                ytitle("Mean DH-CTS burden") ///
                xlabel(0(1)`Hceil') ///
                ylabel(, angle(horizontal)) ///
                legend(order(1 `"`gg1lab'"' 2 `"`gg2lab'"') ///
                    rows(1) position(6)) ///
                note(`"`trajnote'"', size(vsmall)) ///
                graphregion(color(white) margin(medium)) ///
                plotregion(color(white) margin(medium)) ///
                name(DHCTS_Trajectory, replace)

            restore
        }

        /*----------------------------------------------------------*
          C. Pairwise trajectory comparison
        *----------------------------------------------------------*/
        if inlist("`graph'","pairwise","all") {

            /* Resolve readable group labels */
            quietly levelsof `group' if !missing(`group'), local(pgrps)
            local pg1 : word 1 of `pgrps'
            local pg2 : word 2 of `pgrps'

            local pvlab : value label `group'
            local pg1lab "`pg1'"
            local pg2lab "`pg2'"

            if "`pvlab'" != "" {
                local ptmp1 : label `pvlab' `pg1'
                local ptmp2 : label `pvlab' `pg2'
                if `"`ptmp1'"' != "" local pg1lab `"`ptmp1'"'
                if `"`ptmp2'"' != "" local pg2lab `"`ptmp2'"'
            }

            local ntbtxt = string(100*`netbenefit',"%5.2f")

            local pairsnote ///
                `"Net trajectory benefit for `pg2lab' = `ntbtxt' percentage points"'

            if `bootstrap' > 0 {
                local ntblci = string(100*`net_lci',"%5.2f")
                local ntbuci = string(100*`net_uci',"%5.2f")
                local ntbp = string(`pboot',"%5.3f")

                local pairsnote ///
                    `"Net trajectory benefit for `pg2lab' = `ntbtxt' percentage points (95% CI `ntblci' to `ntbuci'), P=`ntbp'"'
            }

            preserve
            clear
            set obs 3

            gen byte __cat = _n
            gen double __pct = .

            replace __pct = 100*`p_g2better' in 1
            replace __pct = 100*`p_tie'       in 2
            replace __pct = 100*`p_g1better' in 3

            gen str40 __label = ""
            replace __label = "`pg2lab' favorable" in 1
            replace __label = "Equivalent trajectory" in 2
            replace __label = "`pg1lab' favorable" in 3

            gen str8 __pctlab = string(__pct,"%4.1f") + "%"

            twoway ///
                (bar __pct __cat if __cat==1, ///
                    barwidth(.62) ///
                    color("165 45 55")) ///
                (bar __pct __cat if __cat==2, ///
                    barwidth(.62) ///
                    color(gs10)) ///
                (bar __pct __cat if __cat==3, ///
                    barwidth(.62) ///
                    color("30 80 125")) ///
                (scatter __pct __cat, ///
                    msymbol(none) ///
                    mlabel(__pctlab) ///
                    mlabposition(12) ///
                    mlabsize(medium) ///
                    mlabcolor(gs2)) ///
                , ///
                title("DH-CTS Pairwise Trajectory Comparison") ///
                subtitle("All `=string(`npairs',"%12.0fc")' cross-group patient pairs") ///
                xtitle("") ///
                ytitle("Percent of all-pairs comparisons") ///
                xlabel(1 `"`pg2lab' favorable"' ///
                       2 "Equivalent trajectory" ///
                       3 `"`pg1lab' favorable"', ///
                       noticks labsize(medsmall)) ///
                ylabel(0(10)50, angle(horizontal)) ///
                yscale(range(0 55)) ///
                legend(off) ///
                note(`"`pairsnote'"', size(vsmall)) ///
                graphregion(color(white) margin(medium)) ///
                plotregion(color(white) margin(medium)) ///
                name(DHCTS_Pairwise, replace)

            restore
        }


        /*----------------------------------------------------------*
          D. Clinical trajectory classification
        *----------------------------------------------------------*/
        if inlist("`graph'","classification","all") {

            quietly levelsof `group' if !missing(`group'), local(cgrps)
            local cg1 : word 1 of `cgrps'
            local cg2 : word 2 of `cgrps'

            local cvlab : value label `group'
            local cg1lab "`cg1'"
            local cg2lab "`cg2'"
            if "`cvlab'" != "" {
                local ctmp1 : label `cvlab' `cg1'
                local ctmp2 : label `cvlab' `cg2'
                if `"`ctmp1'"' != "" local cg1lab `"`ctmp1'"'
                if `"`ctmp2'"' != "" local cg2lab `"`ctmp2'"'
            }

            forvalues j = 1/`nout' {
                local coj : word `j' of `outcomes'
                local clab`j' : variable label `coj'
                if `"`clab`j''"' == "" local clab`j' "`coj'"
                if "`coj'" == "vessel_reintervention_n" local clab`j' "Reintervention"
                if "`coj'" == "thrombosis_12m" local clab`j' "Thrombosis / Stenosis"
                if "`coj'" == "major_amp_12m" local clab`j' "Major Amputation"
                if "`coj'" == "death_12m" local clab`j' "Death"
            }

            preserve
            tempvar classj
            quietly set seed `seed'
            gen double `classj' = `state' + (runiform()-.5)*.28

            local ylabels `"0 "Class 0: Event-free""'
            forvalues j = 1/`nout' {
                local roman "`j'"
                if `j'==1 local roman "I"
                if `j'==2 local roman "II"
                if `j'==3 local roman "III"
                if `j'==4 local roman "IV"
                if `j'==5 local roman "V"
                local ylabels `"`ylabels' `j' "Class `roman': `clab`j''""'
            }

            local xlines ""
            local xlabels `"0 "0""'
            forvalues j = 1/`nout' {
                local wj = 2^(`j'-1)
                local xlines "`xlines' `wj'"
                local xlabels `"`xlabels' `wj' "`wj'""'
            }
            local finaltop = 2^(`nout'-1)+1
            local xlabels `"`xlabels' `finaltop' "`finaltop'""'

            twoway ///
                (scatter `classj' `generate' if `group'==`cg1', ///
                    msymbol(O) mcolor("205 75 45%45") msize(small)) ///
                (scatter `classj' `generate' if `group'==`cg2', ///
                    msymbol(O) mcolor("45 105 185%45") msize(small)) ///
                , ///
                xline(`xlines', lcolor(gs13) lpattern(dot)) ///
                ylabel(`ylabels', angle(horizontal) labsize(small) noticks) ///
                xlabel(`xlabels', labsize(small)) ///
                xtitle("DH-CTS trajectory burden", size(medsmall)) ///
                ytitle("") ///
                title("DH-CTS Clinical Trajectory Classification", size(medlarge)) ///
                subtitle("Clinical state defines class; timing and recurrence define within-class burden", size(small)) ///
                legend(order(1 `"`cg1lab'"' 2 `"`cg2lab'"') ///
                    cols(2) position(6) region(lcolor(none))) ///
                graphregion(color(white) margin(medium)) ///
                plotregion(color(white) margin(medium)) ///
                name(DHCTS_Classification, replace)

            restore
        }

        /*----------------------------------------------------------*
          E. Net trajectory benefit and driver tree
        *----------------------------------------------------------*/
        if inlist("`graph'","netbenefit","all") {

            quietly levelsof `group' if !missing(`group'), local(ngrps)
            local ng1 : word 1 of `ngrps'
            local ng2 : word 2 of `ngrps'

            local nvlab : value label `group'
            local ng1lab "`ng1'"
            local ng2lab "`ng2'"
            if "`nvlab'" != "" {
                local ntmp1 : label `nvlab' `ng1'
                local ntmp2 : label `nvlab' `ng2'
                if `"`ntmp1'"' != "" local ng1lab `"`ntmp1'"'
                if `"`ntmp2'"' != "" local ng2lab `"`ntmp2'"'
            }

            local ng2bettertxt = string(100*`p_g2better',"%4.1f")
            local ntietxt = string(100*`p_tie',"%4.1f")
            local ng1bettertxt = string(100*`p_g1better',"%4.1f")
            local nnetval = 100*`netbenefit'
            local nnetprefix ""
            if `nnetval' > 0 local nnetprefix "+"
            local nnettxt = "`nnetprefix'" + string(`nnetval',"%5.1f")

            local sev2txt = string(100*`p_g2_severity',"%5.2f")
            local sev1txt = string(100*`p_g1_severity',"%5.2f")
            local sevnetval = 100*`net_severity'
            local sevnetprefix ""
            if `sevnetval' > 0 local sevnetprefix "+"
            local sevnettxt = "`sevnetprefix'" + string(`sevnetval',"%5.2f")
            local tim2txt = string(100*`p_g2_timing',"%5.2f")
            local tim1txt = string(100*`p_g1_timing',"%5.2f")
            local timnetval = 100*`net_timing'
            local timnetprefix ""
            if `timnetval' > 0 local timnetprefix "+"
            local timnettxt = "`timnetprefix'" + string(`timnetval',"%5.2f")
            local rec2txt = string(100*`p_g2_recur',"%5.2f")
            local rec1txt = string(100*`p_g1_recur',"%5.2f")
            local recnetval = 100*`net_recur'
            local recnetprefix ""
            if `recnetval' > 0 local recnetprefix "+"
            local recnettxt = "`recnetprefix'" + string(`recnetval',"%5.2f")

            local cinfotxt "Bootstrap CI/P available with bootstrap()"
            if `bootstrap' > 0 {
                local nlcival = 100*`net_lci'
                local nucival = 100*`net_uci'
                local nlciprefix ""
                local nuciprefix ""
                if `nlcival' > 0 local nlciprefix "+"
                if `nucival' > 0 local nuciprefix "+"
                local nlci = "`nlciprefix'" + string(`nlcival',"%5.1f")
                local nuci = "`nuciprefix'" + string(`nucival',"%5.1f")
                local nptxt = string(`pboot',"%5.3f")
                local cinfotxt `"95% CI: `nlci' to `nuci' pp; P = `nptxt'"'
            }

            preserve
            clear
            set obs 1

            twoway ///
                (scatteri 16 7, msymbol(none)) ///
                (pci 14.2 7 13.3 7, lcolor(gs8) lwidth(medthick)) ///
                (pci 13.3 7 12.4 2.3, lcolor(gs8) lwidth(medthick)) ///
                (pci 13.3 7 12.4 7.0, lcolor(gs8) lwidth(medthick)) ///
                (pci 13.3 7 12.4 11.7, lcolor(gs8) lwidth(medthick)) ///
                (pci 8.0 7 7.3 7, lcolor(gs8) lwidth(medthick)) ///
                (pci 7.3 7 6.3 2.5, lcolor(gs8) lwidth(medthick)) ///
                (pci 7.3 7 6.3 7.0, lcolor(gs8) lwidth(medthick)) ///
                (pci 7.3 7 6.3 11.5, lcolor(gs8) lwidth(medthick)) ///
                , ///
                text(15.4 7 "`npairs' `ng2lab' x `ng1lab' trajectory comparisons", ///
                    size(large) color(black)) ///
                text(11.65 2.3 "`ng2lab' better" "`ng2bettertxt'%", ///
                    size(medlarge) color("45 105 185")) ///
                text(11.65 7 "Equivalent trajectory" "`ntietxt'%", ///
                    size(medlarge) color(gs3)) ///
                text(11.65 11.7 "`ng1lab' better" "`ng1bettertxt'%", ///
                    size(medlarge) color("205 75 45")) ///
                text(9.55 7 "Net trajectory benefit = `nnettxt' pp", ///
                    size(vlarge) color(navy)) ///
                text(8.75 7 `"`cinfotxt'"', ///
                    size(medsmall) color(gs4)) ///
                text(7.85 7 "What drives the `ng2lab' advantage?", ///
                    size(medlarge) color(black)) ///
                text(5.45 2.5 "Clinical severity", ///
                    size(medlarge) color("190 55 55")) ///
                text(4.65 2.3 "`ng2lab' `sev2txt'%" "`ng1lab' `sev1txt'%", ///
                    size(small) color(black)) ///
                text(3.70 2.5 "`sevnettxt' pp", ///
                    size(large) color(navy)) ///
                text(3.05 2.5 "net contribution", ///
                    size(small) color(gs5)) ///
                text(5.45 7 "Event timing", ///
                    size(medlarge) color("215 145 35")) ///
                text(4.65 7 "`ng2lab' `tim2txt'%" "`ng1lab' `tim1txt'%", ///
                    size(small) color(black)) ///
                text(3.70 7 "`timnettxt' pp", ///
                    size(large) color(navy)) ///
                text(3.05 7 "net contribution", ///
                    size(small) color(gs5)) ///
                text(5.45 11.5 "Recurrence", ///
                    size(medlarge) color("80 130 75")) ///
                text(4.65 11.7 "`ng2lab' `rec2txt'%" "`ng1lab' `rec1txt'%", ///
                    size(small) color(black)) ///
                text(3.70 11.5 "`recnettxt' pp", ///
                    size(large) color(navy)) ///
                text(3.05 11.5 "net contribution", ///
                    size(small) color(gs5)) ///
                text(1.35 7 ///
                    "Attribution hierarchy: severity -> timing -> recurrence -> equivalent trajectory", ///
                    size(small) color(gs5)) ///
                xscale(range(0 14) off) ///
                yscale(range(0 16) off) ///
                xlabel(none) ///
                ylabel(none) ///
                xtitle("") ///
                ytitle("") ///
                legend(off) ///
                graphregion(color(white) margin(medium)) ///
                plotregion(color(white) margin(medium)) ///
                xsize(16) ///
                ysize(10) ///
                name(DHCTS_NetBenefit, replace)

            restore
        }
    }

    /*==============================================================*
      16. OPTIONAL MANUSCRIPT TABLES
    *==============================================================*/
    if "`tables'" != "" {
        local table_recopts ""
        if "`recurrent'" != "" {
            local table_recopts "recurrent(`recurrent') counts(`counts')"
        }

        tempname table_stats table_bstats
        matrix `table_stats' = (`g1', `g2', `npairs', ///
            `p_g2better', `p_g1better', `p_tie', `netbenefit', ///
            `p_g2_severity', `p_g1_severity', ///
            `p_g2_timing', `p_g1_timing', ///
            `p_g2_recur', `p_g1_recur', `p_attr_equiv')

        local table_bootopts ""
        if `bootstrap' > 0 {
            matrix `table_bstats' = (`md_lci', `md_uci', `md_pboot', ///
                `net_lci', `net_uci', `pboot', ///
                `p2_lci', `p2_uci', `p1_lci', `p1_uci', ///
                `pt_lci', `pt_uci')
            local table_bootopts "bootstrap(`bootstrap') bstats(`table_bstats')"
        }

        local table_exportopt ""
        if `"`export'"' != "" {
            local table_exportopt `"export(`"`export'"')"'
        }

        _dhcts_tables, ///
            outcomes(`outcomes') ///
            score(`generate') ///
            state(`state') ///
            group(`group') ///
            stats(`table_stats') ///
            tables(`tables') ///
            seed(`seed') ///
            `table_recopts' ///
            `table_bootopts' ///
            `table_exportopt'
    }
end
