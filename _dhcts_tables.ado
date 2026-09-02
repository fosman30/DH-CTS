*! _dhcts_tables version 1.4.2 02sep2026
capture program drop _dhcts_tables
program define _dhcts_tables
    version 16.0

    syntax , OUTCOMES(varlist min=2 numeric) SCORE(varname numeric) ///
        STATE(varname numeric) GROUP(varname numeric) ///
        STATS(name) TABLES(string) ///
        [ COUNTS(varlist numeric) RECURRENT(numlist integer >=1) ///
          BOOTSTRAP(integer 0) BSTATS(name) SEED(integer 8122026) ///
          EXPORT(string asis) ]

    local group1  = `stats'[1,1]
    local group2  = `stats'[1,2]
    local npairs  = `stats'[1,3]
    local pg2     = `stats'[1,4]
    local pg1     = `stats'[1,5]
    local ptie    = `stats'[1,6]
    local net     = `stats'[1,7]
    local p2sev   = `stats'[1,8]
    local p1sev   = `stats'[1,9]
    local p2tim   = `stats'[1,10]
    local p1tim   = `stats'[1,11]
    local p2rec   = `stats'[1,12]
    local p1rec   = `stats'[1,13]
    local paequiv = `stats'[1,14]

    if `bootstrap'>0 {
        if "`bstats'"=="" {
            di as error "internal DH-CTS table error: bootstrap result matrix not supplied"
            exit 198
        }
        local mdlci   = `bstats'[1,1]
        local mduci   = `bstats'[1,2]
        local mdp     = `bstats'[1,3]
        local netlci  = `bstats'[1,4]
        local netuci  = `bstats'[1,5]
        local netp    = `bstats'[1,6]
        local p2lci   = `bstats'[1,7]
        local p2uci   = `bstats'[1,8]
        local p1lci   = `bstats'[1,9]
        local p1uci   = `bstats'[1,10]
        local ptlci   = `bstats'[1,11]
        local ptuci   = `bstats'[1,12]
    }

    local nout : word count `outcomes'
    quietly count if `group' == `group1'
    local N1 = r(N)
    quietly count if `group' == `group2'
    local N2 = r(N)
    quietly count if !missing(`group')
    local NT = r(N)

    local vallab : value label `group'
    local g1lab "`group1'"
    local g2lab "`group2'"
    if "`vallab'" != "" {
        local z1 : label `vallab' `group1'
        local z2 : label `vallab' `group2'
        if `"`z1'"' != "" local g1lab `"`z1'"'
        if `"`z2'"' != "" local g2lab `"`z2'"'
    }

    quietly summarize `score' if `group' == `group1'
    local m1 = r(mean)
    local sd1 = r(sd)
    local se1 = r(sd)/sqrt(r(N))
    local c1 = invttail(r(N)-1,.025)*`se1'
    local m1l = `m1'-`c1'
    local m1u = `m1'+`c1'

    quietly summarize `score' if `group' == `group2'
    local m2 = r(mean)
    local sd2 = r(sd)
    local se2 = r(sd)/sqrt(r(N))
    local c2 = invttail(r(N)-1,.025)*`se2'
    local m2l = `m2'-`c2'
    local m2u = `m2'+`c2'
    local md = `m1'-`m2'

    local make_main = inlist("`tables'","main","all")
    local make_rec  = inlist("`tables'","recurrence","all")

    /* Recurrence burden uses weighted events after the first event. */
    local normcounts ""
    if "`counts'"!="" {
        tempvar recburden
        gen double `recburden'=0
        local kk=0
        foreach j of numlist `recurrent' {
            local ++kk
            local cv : word `kk' of `counts'
            local oj : word `j' of `outcomes'
            local wj=2^(`j'-1)
            tempvar rcnorm
            gen double `rcnorm'=`cv'
            replace `rcnorm'=0 if `oj'==0
            replace `rcnorm'=1 if `oj'==1 & missing(`rcnorm')
            local normcounts "`normcounts' `rcnorm'"
            replace `recburden'=`recburden'+`wj'*max(`rcnorm'-1,0)
        }

        quietly summarize `recburden' if `group'==`group1'
        local rbmean1=r(mean)
        quietly summarize `recburden' if `group'==`group2'
        local rbmean2=r(mean)
        local rbdiff=`rbmean1'-`rbmean2'

        preserve
        tempvar rid
        gen long `rid'=_n
        tempfile rbmaster rb1 rb2
        save `rbmaster', replace
        keep if `group'==`group1'
        keep `rid' `recburden' `state'
        rename `rid' rid1
        rename `recburden' rb1
        rename `state' rstate1
        save `rb1', replace
        use `rbmaster', clear
        keep if `group'==`group2'
        keep `rid' `recburden' `state'
        rename `rid' rid2
        rename `recburden' rb2
        rename `state' rstate2
        cross using `rb1'
        quietly count
        local rbpairs=r(N)
        quietly count if rb2<rb1
        local rb2lower=r(N)/`rbpairs'
        quietly count if rb1<rb2
        local rb1lower=r(N)/`rbpairs'
        local rbteq=1-`rb2lower'-`rb1lower'
        local rbnet=`rb2lower'-`rb1lower'
        quietly count if rstate2==rstate1
        local rbsamepairs=r(N)
        quietly count if rstate2==rstate1 & rb2<rb1
        local rbs2lower=r(N)/`rbsamepairs'
        quietly count if rstate2==rstate1 & rb1<rb2
        local rbs1lower=r(N)/`rbsamepairs'
        local rbsteq=1-`rbs2lower'-`rbs1lower'
        local rbsnet=`rbs2lower'-`rbs1lower'
        restore

        if `bootstrap'>0 {
            preserve
            tempfile rbboot rbdata
            tempname rbpost
            save `rbdata', replace
            postfile `rbpost' double rbdiff using `rbboot', replace
            quietly set seed `seed'
            forvalues bb=1/`bootstrap' {
                use `rbdata', clear
                quietly bsample, strata(`group')
                quietly summarize `recburden' if `group'==`group1'
                local bm1=r(mean)
                quietly summarize `recburden' if `group'==`group2'
                post `rbpost' (`bm1'-r(mean))
            }
            postclose `rbpost'
            use `rbboot', clear
            quietly _pctile rbdiff, p(2.5 97.5)
            local rblci=r(r1)
            local rbuci=r(r2)
            quietly count if rbdiff<=0
            local rbnle=r(N)
            quietly count if rbdiff>=0
            local rbnge=r(N)
            local rbp=2*min((`rbnle'+1)/(`bootstrap'+1),(`rbnge'+1)/(`bootstrap'+1))
            if `rbp'>1 local rbp=1
            restore
        }
    }

    if `make_main' {
        di _newline as result "TABLE 1. Clinical Outcomes by Treatment Group"
        di as text "{hline 98}"
        di as text %34s "Outcome" _col(38) %18s "`g1lab' (n=`N1')" ///
            _col(59) %18s "`g2lab' (n=`N2')" _col(80) %18s "Overall (N=`NT')"
        di as text "{hline 98}"
        forvalues j=1/`nout' {
            local oj : word `j' of `outcomes'
            local olab : variable label `oj'
            if `"`olab'"' == "" local olab "`oj'"
            quietly count if `group'==`group1' & `oj'==1
            local e1=r(N)
            quietly count if `group'==`group2' & `oj'==1
            local e2=r(N)
            quietly count if !missing(`group') & `oj'==1
            local et=r(N)
            local s1 = string(`e1',"%9.0fc") + " (" + string(100*`e1'/`N1',"%4.1f") + "%)"
            local s2 = string(`e2',"%9.0fc") + " (" + string(100*`e2'/`N2',"%4.1f") + "%)"
            local st = string(`et',"%9.0fc") + " (" + string(100*`et'/`NT',"%4.1f") + "%)"
            di as text %34s `"`olab'"' _col(38) %18s "`s1'" ///
                _col(59) %18s "`s2'" _col(80) %18s "`st'"
        }
        di as text "{hline 98}"

        di _newline as result "TABLE 2. DH-CTS Clinical Hierarchy and Observed Score Distribution"
        di as text "{hline 132}"
        di as text %30s "Highest clinical state" _col(33) %12s "DH-CTS tier" ///
            _col(48) %14s "n (%)" _col(65) %16s "Mean (SD)" ///
            _col(84) %22s "Median (IQR)" _col(109) %22s "Observed range"
        di as text "{hline 132}"
        forvalues j=0/`nout' {
            local slab "No adverse event"
            local tier "0"
            if `j'>0 {
                local oj : word `j' of `outcomes'
                local slab : variable label `oj'
                if `"`slab'"' == "" local slab "`oj'"
                local lo=2^(`j'-1)
                local hi=`lo'+1
                local tier=string(`lo',"%9.0g")+" to <"+string(`hi',"%9.0g")
            }
            quietly count if `state'==`j'
            local ns=r(N)
            quietly summarize `score' if `state'==`j', detail
            local nsd=r(sd)
            if `ns'<=1 local nsd=0
            local sn=string(`ns',"%9.0fc")+" ("+string(100*`ns'/`NT',"%4.1f")+"%)"
            local sms=string(r(mean),"%5.2f")+" ("+string(`nsd',"%5.2f")+")"
            local smq=string(r(p50),"%5.2f")+" ("+string(r(p25),"%5.2f")+"-"+string(r(p75),"%5.2f")+")"
            local srg=string(r(min),"%5.2f")+"-"+string(r(max),"%5.2f")
            di as text %30s `"`slab'"' _col(33) %12s "`tier'" ///
                _col(48) %14s "`sn'" _col(65) %16s "`sms'" ///
                _col(84) %22s "`smq'" _col(109) %22s "`srg'"
        }
        di as text "{hline 132}"

        di _newline as result "TABLE 3. DH-CTS Comparison Between `g2lab' and `g1lab'"
        di as text "{hline 104}"
        di as text %42s "DH-CTS measure" _col(46) %14s "Estimate" ///
            _col(63) %28s "95% CI" _col(94) %9s "P"
        di as text "{hline 104}"
        di as text %42s "Mean DH-CTS, `g1lab'" _col(46) as result %14.3f `m1' ///
            _col(63) %12.3f `m1l' as text " to " as result %8.3f `m1u'
        di as text %42s "Mean DH-CTS, `g2lab'" _col(46) as result %14.3f `m2' ///
            _col(63) %12.3f `m2l' as text " to " as result %8.3f `m2u'
        if `bootstrap'>0 {
            di as text %42s "Mean trajectory difference (`g1lab' - `g2lab')" ///
                _col(46) as result %14.3f `md' _col(63) %12.3f `mdlci' ///
                as text " to " as result %8.3f `mduci' _col(94) %9.4f `mdp'
            di as text %42s "`g2lab'-favorable comparisons" _col(46) ///
                as result %13.1f (100*`pg2') "%" _col(63) %11.1f (100*`p2lci') ///
                as text "% to " as result %6.1f (100*`p2uci') "%"
            di as text %42s "`g1lab'-favorable comparisons" _col(46) ///
                as result %13.1f (100*`pg1') "%" _col(63) %11.1f (100*`p1lci') ///
                as text "% to " as result %6.1f (100*`p1uci') "%"
            di as text %42s "Equivalent trajectories" _col(46) ///
                as result %13.1f (100*`ptie') "%" _col(63) %11.1f (100*`ptlci') ///
                as text "% to " as result %6.1f (100*`ptuci') "%"
            di as text %42s "Net trajectory benefit for `g2lab'" _col(46) ///
                as result %13.1f (100*`net') "%" _col(63) %11.1f (100*`netlci') ///
                as text "% to " as result %6.1f (100*`netuci') "%" ///
                _col(94) %9.4f `netp'
        }
        else {
            di as text %42s "Mean trajectory difference (`g1lab' - `g2lab')" ///
                _col(46) as result %14.3f `md'
            di as text %42s "`g2lab'-favorable comparisons" _col(46) as result %13.1f (100*`pg2') "%"
            di as text %42s "`g1lab'-favorable comparisons" _col(46) as result %13.1f (100*`pg1') "%"
            di as text %42s "Equivalent trajectories" _col(46) as result %13.1f (100*`ptie') "%"
            di as text %42s "Net trajectory benefit for `g2lab'" _col(46) as result %13.1f (100*`net') "%"
        }
        di as text %42s "`g2lab' x `g1lab' comparisons" _col(46) as result %14.0fc `npairs'
        di as text "{hline 104}"

        di _newline as result "TABLE 4. Decomposition of the DH-CTS Trajectory Advantage"
        di as text "{hline 104}"
        di as text %34s "Pairwise component" _col(38) %18s "`g2lab' favorable" ///
            _col(59) %18s "`g1lab' favorable" _col(80) %22s "Net `g2lab' advantage"
        di as text "{hline 104}"
        forvalues k=1/4 {
            if `k'==1 {
                local cname "Clinical severity"
                local a=`p2sev'
                local b=`p1sev'
            }
            if `k'==2 {
                local cname "Event timing"
                local a=`p2tim'
                local b=`p1tim'
            }
            if `k'==3 {
                local cname "Recurrence"
                local a=`p2rec'
                local b=`p1rec'
            }
            if `k'==4 {
                local cname "Overall DH-CTS trajectory"
                local a=`pg2'
                local b=`pg1'
            }
            local netval=100*(`a'-`b')
            local netprefix=""
            if `netval'>0 local netprefix "+"
            local nettext="`netprefix'"+string(`netval',"%5.2f")+" pp"
            di as text %34s "`cname'" _col(38) as result %17.2f (100*`a') "%" ///
                _col(59) %17.2f (100*`b') "%" _col(80) %22s "`nettext'"
        }
        di as text %34s "Equivalent trajectory" _col(38) as result %17.2f (100*`paequiv') "%"
        di as text "{hline 104}"
    }

    if `make_rec' & "`counts'" != "" {
        di _newline as result "SUPPLEMENTARY TABLE S1. Recurrence Distribution"
        local ncounts : word count `counts'
        forvalues k=1/`ncounts' {
            local cv : word `k' of `normcounts'
            local j : word `k' of `recurrent'
            local oj : word `j' of `outcomes'
            local clab : variable label `oj'
            if `"`clab'"'=="" local clab "`oj'"
            di _newline as text "`clab'"
            di as text "{hline 48}"
            di as text %18s "Number of events" _col(24) %22s "n (%)"
            di as text "{hline 48}"
            quietly summarize `cv', meanonly
            local mx=floor(r(max))
            forvalues z=0/`mx' {
                quietly count if `cv'==`z'
                local nz=r(N)
                local zs=string(`nz',"%9.0fc")+" ("+string(100*`nz'/`NT',"%4.1f")+"%)"
                di as text %18.0f `z' _col(24) %22s "`zs'"
            }
            di as text "{hline 48}"
        }

        di _newline as result "SUPPLEMENTARY TABLE S1B. Recurrence Burden Analysis"
        di as text "{hline 82}"
        di as text %52s "Measure" _col(57) %24s "Result"
        di as text "{hline 82}"
        di as text "Patient-level recurrence burden"
        di as text %52s "Mean recurrence burden, `g1lab'" _col(57) as result %10.3f `rbmean1'
        di as text %52s "Mean recurrence burden, `g2lab'" _col(57) as result %10.3f `rbmean2'
        if `bootstrap'>0 {
            local rbci=string(`rbdiff',"%5.3f")+" ("+string(`rblci',"%5.3f")+" to "+string(`rbuci',"%5.3f")+")"
            di as text %52s "Mean difference (`g1lab' - `g2lab'), 95% CI" _col(57) as result %24s "`rbci'"
            di as text %52s "P value" _col(57) as result %10.4f `rbp'
        }
        di as text _newline "All `g2lab' x `g1lab' comparisons"
        di as text %52s "`g2lab' lower recurrence burden" _col(57) as result %9.1f (100*`rb2lower') "%"
        di as text %52s "`g1lab' lower recurrence burden" _col(57) as result %9.1f (100*`rb1lower') "%"
        di as text %52s "Equivalent recurrence burden" _col(57) as result %9.1f (100*`rbteq') "%"
        di as text %52s "Net recurrence benefit favoring `g2lab'" _col(57) as result %9.1f (100*`rbnet') " pp"
        di as text _newline "Same-severity `g2lab' x `g1lab' comparisons"
        di as text %52s "`g2lab' lower recurrence burden" _col(57) as result %9.1f (100*`rbs2lower') "%"
        di as text %52s "`g1lab' lower recurrence burden" _col(57) as result %9.1f (100*`rbs1lower') "%"
        di as text %52s "Equivalent recurrence burden" _col(57) as result %9.1f (100*`rbsteq') "%"
        di as text %52s "Net recurrence benefit favoring `g2lab'" _col(57) as result %9.1f (100*`rbsnet') " pp"
        di as text "{hline 82}"
    }

    if `"`export'"' != "" {
        capture putdocx clear
        putdocx begin, pagesize(letter) margin(all,0.65)
        putdocx paragraph, style(Title)
        putdocx text ("DH-CTS Manuscript Tables")

        if `make_main' {
            putdocx paragraph, style(Heading1)
            putdocx text ("Table 1. Clinical Outcomes by Treatment Group")
            putdocx table T1 = (`=`nout'+1',4), border(all,single,black) layout(autofitcontents)
            putdocx table T1(1,1) = ("Outcome")
            putdocx table T1(1,2) = ("`g1lab' (n=`N1')")
            putdocx table T1(1,3) = ("`g2lab' (n=`N2')")
            putdocx table T1(1,4) = ("Overall (N=`NT')")
            forvalues j=1/`nout' {
                local oj : word `j' of `outcomes'
                local olab : variable label `oj'
                if `"`olab'"'=="" local olab "`oj'"
                quietly count if `group'==`group1' & `oj'==1
                local e1=r(N)
                quietly count if `group'==`group2' & `oj'==1
                local e2=r(N)
                local et=`e1'+`e2'
                local s1=string(`e1',"%9.0fc")+" ("+string(100*`e1'/`N1',"%4.1f")+"%)"
                local s2=string(`e2',"%9.0fc")+" ("+string(100*`e2'/`N2',"%4.1f")+"%)"
                local st=string(`et',"%9.0fc")+" ("+string(100*`et'/`NT',"%4.1f")+"%)"
                local rr=`j'+1
                putdocx table T1(`rr',1)=("`olab'")
                putdocx table T1(`rr',2)=("`s1'")
                putdocx table T1(`rr',3)=("`s2'")
                putdocx table T1(`rr',4)=("`st'")
            }

            putdocx paragraph, style(Heading1)
            putdocx text ("Table 2. DH-CTS Clinical Hierarchy and Observed Score Distribution")
            putdocx table T2 = (`=`nout'+2',6), border(all,single,black) layout(autofitcontents)
            putdocx table T2(1,1)=("Highest clinical state")
            putdocx table T2(1,2)=("DH-CTS tier")
            putdocx table T2(1,3)=("n (%)")
            putdocx table T2(1,4)=("Mean (SD)")
            putdocx table T2(1,5)=("Median (IQR)")
            putdocx table T2(1,6)=("Observed range")
            forvalues j=0/`nout' {
                local slab "No adverse event"
                local tier "0"
                if `j'>0 {
                    local oj : word `j' of `outcomes'
                    local slab : variable label `oj'
                    if `"`slab'"'=="" local slab "`oj'"
                    local lo=2^(`j'-1)
                    local hi=`lo'+1
                    local tier=string(`lo',"%9.0g")+" to <"+string(`hi',"%9.0g")
                }
                quietly count if `state'==`j'
                local ns=r(N)
                quietly summarize `score' if `state'==`j', detail
                local nsd=r(sd)
                if `ns'<=1 local nsd=0
                local sn=string(`ns',"%9.0fc")+" ("+string(100*`ns'/`NT',"%4.1f")+"%)"
                local sms=string(r(mean),"%5.2f")+" ("+string(`nsd',"%5.2f")+")"
                local smq=string(r(p50),"%5.2f")+" ("+string(r(p25),"%5.2f")+"-"+string(r(p75),"%5.2f")+")"
                local srg=string(r(min),"%5.2f")+"-"+string(r(max),"%5.2f")
                local rr=`j'+2
                putdocx table T2(`rr',1)=("`slab'")
                putdocx table T2(`rr',2)=("`tier'")
                putdocx table T2(`rr',3)=("`sn'")
                putdocx table T2(`rr',4)=("`sms'")
                putdocx table T2(`rr',5)=("`smq'")
                putdocx table T2(`rr',6)=("`srg'")
            }

            putdocx paragraph, style(Heading1)
            putdocx text ("Table 3. DH-CTS Comparison Between `g2lab' and `g1lab'")
            putdocx table T3 = (9,4), border(all,single,black) layout(autofitcontents)
            putdocx table T3(1,1)=("DH-CTS measure")
            putdocx table T3(1,2)=("Estimate")
            putdocx table T3(1,3)=("95% CI")
            putdocx table T3(1,4)=("P")
            putdocx table T3(2,1)=("Mean DH-CTS, `g1lab'")
            putdocx table T3(2,2)=(`m1'), nformat(%6.3f)
            local ci1=string(`m1l',"%6.3f")+" to "+string(`m1u',"%6.3f")
            putdocx table T3(2,3)=("`ci1'")
            putdocx table T3(3,1)=("Mean DH-CTS, `g2lab'")
            putdocx table T3(3,2)=(`m2'), nformat(%6.3f)
            local ci2=string(`m2l',"%6.3f")+" to "+string(`m2u',"%6.3f")
            putdocx table T3(3,3)=("`ci2'")
            putdocx table T3(4,1)=("Mean trajectory difference (`g1lab' - `g2lab')")
            putdocx table T3(4,2)=(`md'), nformat(%6.3f)
            if `bootstrap'>0 {
                local cmd=string(`mdlci',"%6.3f")+" to "+string(`mduci',"%6.3f")
                putdocx table T3(4,3)=("`cmd'")
                putdocx table T3(4,4)=(`mdp'), nformat(%6.4f)
            }
            local row=5
            foreach nm in "`g2lab'-favorable comparisons" "`g1lab'-favorable comparisons" "Equivalent trajectories" "Net trajectory benefit for `g2lab'" {
                putdocx table T3(`row',1)=("`nm'")
                local ++row
            }
            putdocx table T3(5,2)=(100*`pg2'), nformat(%6.1f)
            putdocx table T3(6,2)=(100*`pg1'), nformat(%6.1f)
            putdocx table T3(7,2)=(100*`ptie'), nformat(%6.1f)
            putdocx table T3(8,2)=(100*`net'), nformat(%6.1f)
            if `bootstrap'>0 {
                local cip2=string(100*`p2lci',"%5.1f")+"% to "+string(100*`p2uci',"%5.1f")+"%"
                local cip1=string(100*`p1lci',"%5.1f")+"% to "+string(100*`p1uci',"%5.1f")+"%"
                local cipt=string(100*`ptlci',"%5.1f")+"% to "+string(100*`ptuci',"%5.1f")+"%"
                local cinet=string(100*`netlci',"%5.1f")+"% to "+string(100*`netuci',"%5.1f")+"%"
                putdocx table T3(5,3)=("`cip2'")
                putdocx table T3(6,3)=("`cip1'")
                putdocx table T3(7,3)=("`cipt'")
                putdocx table T3(8,3)=("`cinet'")
                putdocx table T3(8,4)=(`netp'), nformat(%6.4f)
            }
            putdocx table T3(9,1)=("`g2lab' x `g1lab' comparisons")
            putdocx table T3(9,2)=(`npairs'), nformat(%12.0fc)

            putdocx paragraph, style(Heading1)
            putdocx text ("Table 4. Decomposition of the DH-CTS Trajectory Advantage")
            putdocx table T4=(6,4), border(all,single,black) layout(autofitcontents)
            putdocx table T4(1,1)=("Pairwise trajectory component")
            putdocx table T4(1,2)=("`g2lab' favorable")
            putdocx table T4(1,3)=("`g1lab' favorable")
            putdocx table T4(1,4)=("Net `g2lab' advantage")
            local rr=2
            forvalues k=1/4 {
                if `k'==1 {
                    local cname "Clinical severity"
                    local a=`p2sev'
                    local b=`p1sev'
                }
                if `k'==2 {
                    local cname "Event timing"
                    local a=`p2tim'
                    local b=`p1tim'
                }
                if `k'==3 {
                    local cname "Recurrence"
                    local a=`p2rec'
                    local b=`p1rec'
                }
                if `k'==4 {
                    local cname "Overall DH-CTS trajectory"
                    local a=`pg2'
                    local b=`pg1'
                }
                local sa=string(100*`a',"%5.2f")+"%"
                local sb=string(100*`b',"%5.2f")+"%"
                local netval=100*(`a'-`b')
                local netprefix=""
                if `netval'>0 local netprefix "+"
                local snet="`netprefix'"+string(`netval',"%6.2f")+" percentage points"
                putdocx table T4(`rr',1)=("`cname'")
                putdocx table T4(`rr',2)=("`sa'")
                putdocx table T4(`rr',3)=("`sb'")
                putdocx table T4(`rr',4)=("`snet'")
                local ++rr
            }
            putdocx table T4(6,1)=("Equivalent trajectory")
            local seq=string(100*`paequiv',"%5.2f")+"%"
            putdocx table T4(6,2)=("`seq'")
        }

        if `make_rec' & "`counts'"!="" {
            putdocx paragraph, style(Heading1)
            putdocx text ("Supplementary Table S1. Recurrence Distribution")
            local ncounts : word count `counts'
            forvalues k=1/`ncounts' {
                local cv : word `k' of `normcounts'
                local j : word `k' of `recurrent'
                local oj : word `j' of `outcomes'
                local clab : variable label `oj'
                if `"`clab'"'=="" local clab "`oj'"
                quietly summarize `cv', meanonly
                local mx=floor(r(max))
                local nr=`mx'+2
                putdocx paragraph
                putdocx text ("`clab'"), bold
                putdocx table R`k'=(`nr',2), border(all,single,black) layout(autofitcontents)
                putdocx table R`k'(1,1)=("Number of events")
                putdocx table R`k'(1,2)=("n (%)")
                forvalues z=0/`mx' {
                    quietly count if `cv'==`z'
                    local nz=r(N)
                    local zs=string(`nz',"%9.0fc")+" ("+string(100*`nz'/`NT',"%4.1f")+"%)"
                    local rr=`z'+2
                    putdocx table R`k'(`rr',1)=(`z')
                    putdocx table R`k'(`rr',2)=("`zs'")
                }
            }

            putdocx paragraph, style(Heading1)
            putdocx text ("Supplementary Table S1B. Recurrence Burden Analysis")
            putdocx table RB=(15,2), border(all,single,black) layout(autofitcontents)
            putdocx table RB(1,1)=("Measure")
            putdocx table RB(1,2)=("Result")
            putdocx table RB(2,1)=("Patient-level recurrence burden")
            putdocx table RB(3,1)=("Mean recurrence burden, `g1lab'")
            putdocx table RB(3,2)=(`rbmean1'), nformat(%6.3f)
            putdocx table RB(4,1)=("Mean recurrence burden, `g2lab'")
            putdocx table RB(4,2)=(`rbmean2'), nformat(%6.3f)
            putdocx table RB(5,1)=("Mean difference (`g1lab' - `g2lab'), 95% CI")
            if `bootstrap'>0 {
                local rbci=string(`rbdiff',"%5.3f")+" ("+string(`rblci',"%5.3f")+" to "+string(`rbuci',"%5.3f")+")"
                putdocx table RB(5,2)=("`rbci'")
                putdocx table RB(6,1)=("P value")
                putdocx table RB(6,2)=(`rbp'), nformat(%6.4f)
            }
            putdocx table RB(7,1)=("All `g2lab' x `g1lab' comparisons")
            putdocx table RB(8,1)=("`g2lab' lower recurrence burden")
            putdocx table RB(8,2)=(100*`rb2lower'), nformat(%5.1f)
            putdocx table RB(9,1)=("`g1lab' lower recurrence burden")
            putdocx table RB(9,2)=(100*`rb1lower'), nformat(%5.1f)
            putdocx table RB(10,1)=("Equivalent recurrence burden")
            putdocx table RB(10,2)=(100*`rbteq'), nformat(%5.1f)
            putdocx table RB(11,1)=("Net recurrence benefit favoring `g2lab'")
            putdocx table RB(11,2)=(100*`rbnet'), nformat(%5.1f)
            putdocx table RB(12,1)=("Same-severity `g2lab' x `g1lab' comparisons")
            putdocx table RB(13,1)=("`g2lab' lower recurrence burden")
            putdocx table RB(13,2)=(100*`rbs2lower'), nformat(%5.1f)
            putdocx table RB(14,1)=("`g1lab' lower recurrence burden")
            putdocx table RB(14,2)=(100*`rbs1lower'), nformat(%5.1f)
            putdocx table RB(15,1)=("Equivalent recurrence burden; net benefit")
            local rbslast=string(100*`rbsteq',"%5.1f")+"%; "+string(100*`rbsnet',"%5.1f")+" pp"
            putdocx table RB(15,2)=("`rbslast'")
        }

        putdocx save `"`export'"', replace
        di _newline as text "DH-CTS manuscript tables saved to: " as result `"`export'"'
    }
end
