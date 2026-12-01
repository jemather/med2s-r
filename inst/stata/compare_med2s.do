*! compare_med2s.do -- cross-implementation check, R med2s vs Stata med2s 4.1.1
*
*  STEP 1, in R, from the package root:
*
*      devtools::load_all()
*      d <- med2s_simdgp(n_units = 300, n_periods = 16, cohorts = c(8, 11, Inf),
*                        n_clusters = 60, seed = 1)
*      med2s_export(d, yname = "Y", mname = "M", treatment = "treat",
*                   idname = "unit", tname = "time", cluster_var = "cluster",
*                   dir = "med2s_compare", B = 200, engine = "fixest")
*
*  STEP 2, in Stata, from the directory that holds med2s_compare/:
*
*      do compare_med2s.do
*
*  ORDER MATTERS. Row sets are compared BEFORE estimates and the script stops
*  if they differ: a sample difference otherwise shows up as an estimate
*  difference and costs a day chasing the wrong thing.
*
*  Use engine = "fixest" on the R side for any panel past a few hundred units.
*  The R reference engine's own orthogonality defect grows ~1.6e-15 per design
*  column, so above that it is the noisier of the two and would be the source
*  of any disagreement.
*------------------------------------------------------------------------------
version 17
clear all
set more off

*---- settings ---------------------------------------------------------------
local DIR   "med2s_compare"
local TOL    = 1e-7     // relative agreement for estimates
local BTIME  = 50       // bootstrap reps used for the timing block only

capture confirm file "`DIR'/panel.csv"
if (_rc) {
    display as error "run med2s_export() in R first (see the header)"
    exit 601
}
capture which med2s
if (_rc) {
    display as error "med2s is not installed: net install med2s, from(...) replace"
    exit 111
}

*---- load the panel R actually used -----------------------------------------
import delimited "`DIR'/panel.csv", clear varnames(1) case(preserve)
quietly count
local N = r(N)
gen long _rowid = _n
tempfile panel
quietly save `panel'

display as txt _n "{hline 72}"
display as txt "cross-implementation check: `N' rows"
display as txt "  Stata flavour: `c(flavor)' `c(stata_version)'   processors: `c(processors)'"
display as txt "{hline 72}"

*=============================================================================
* 1. ROW SETS FIRST
*    genest() writes med2s's own estimation-sample flag; compare it to R's.
*=============================================================================
use `panel', clear
quietly med2s, outcome(Y) mediator(M) absorb(unit time) treatment(treat) ///
    cluster(cluster) genest(est_stata) quietly
tempfile withest
quietly save `withest'

import delimited "`DIR'/r_rows.csv", clear varnames(1) case(preserve)
rename row _rowid
quietly merge 1:1 _rowid using `withest', keep(match) nogenerate
quietly count
if (r(N) != `N') {
    display as error "merge lost rows: `N' expected, " r(N) " matched."
    display as error "  panel.csv and r_rows.csv must be the same length and order."
    exit 9
}

quietly count if in_est != est_stata
local nbad_est = r(N)
display as txt _n "1. ROW SETS"
display as txt "   estimation-sample mismatches: " as res `nbad_est' as txt " of `N'"
if (`nbad_est' > 0) {
    display as error "   STOP. The two implementations are not using the same rows."
    display as error "   Read keep_fit / identified in r_rows.csv against SPEC 3.3 before"
    display as error "   looking at any estimate. r_scalars.csv carries R's exclusion"
    display as error "   breakdown (dropped_singleton / _unit_absent / _time_absent /"
    display as error "   _disconnected), which says which rule disagreed."
    list _rowid unit time treat keep_fit identified in_est est_stata ///
        if in_est != est_stata in 1/20, noobs abbreviate(12)
    exit 9
}
display as txt "   identical."

*=============================================================================
* 2. ESTIMATES
*=============================================================================
use `panel', clear
timer clear 1
timer on 1
quietly med2s, outcome(Y) mediator(M) absorb(unit time) treatment(treat) ///
    cluster(cluster)
timer off 1

*  capture the returns immediately: anything else overwrites r()
tempname S
local snames total a a_raw composition b_dev b_dev_unadj b_lev ///
    dev_nie dev_nde sshare b_pl mom_c1 mom_v1 mom_c0 mom_v0 ///
    sig_d sig_se sig_t sig_F sig_G pl_n ntreat lowsignal N
foreach s of local snames {
    scalar `S'_`s' = r(`s')
}
quietly timer list 1
local stata_pt = r(t1)

*  R's scalars, into locals R_<name>
preserve
import delimited "`DIR'/r_scalars.csv", clear varnames(1) case(preserve)
quietly levelsof name, local(rnames) clean
foreach nm of local rnames {
    quietly summarize value if name == "`nm'", meanonly
    local R_`nm' = r(mean)
}
restore

*  R name and Stata name, position by position (R's nie/nde are Stata's
*  dev_nie/dev_nde; everything else shares a name)
local rside total a a_raw composition b_dev b_dev_unadj sshare b_pl ///
    mom_c1 mom_v1 mom_c0 mom_v0 sig_d sig_se sig_t sig_F sig_G ///
    pl_n ntreat lowsignal nie nde
local sside total a a_raw composition b_dev b_dev_unadj sshare b_pl ///
    mom_c1 mom_v1 mom_c0 mom_v0 sig_d sig_se sig_t sig_F sig_G ///
    pl_n ntreat lowsignal dev_nie dev_nde

display as txt _n "2. ESTIMATES"
display as txt %-16s "quantity" %15s "R" %15s "Stata" %12s "rel.diff"
local nbad = 0
local nq : word count `rside'
forvalues i = 1/`nq' {
    local rn : word `i' of `rside'
    local sn : word `i' of `sside'
    local rv = `R_`rn''
    local sv = scalar(`S'_`sn')
    if (`rv' >= . & `sv' >= .) {
        display as txt %-16s "`rn'" %15s "." %15s "." %12s "both missing"
        continue
    }
    if (`rv' >= . | `sv' >= .) {
        display as txt %-16s "`rn'" as res %15.8g `rv' %15.8g `sv' ///
            as error %12s "ONE MISSING"
        local ++nbad
        continue
    }
    local den = max(abs(`rv'), abs(`sv'), 1e-12)
    local rel = abs(`rv' - `sv')/`den'
    if (`rel' > `TOL') {
        display as txt %-16s "`rn'" as res %15.8g `rv' %15.8g `sv' ///
            as error %12.2e `rel'
        local ++nbad
    }
    else {
        display as txt %-16s "`rn'" as res %15.8g `rv' %15.8g `sv' %12.2e `rel'
    }
}
display as txt _n "   mismatches at tol `TOL': " as res `nbad'
if (`nbad' == 0) display as txt "   the two implementations agree."

*=============================================================================
* 3. TIMING, same panel
*    Per-rep seconds is the number that matters: med2s_ci re-runs the whole
*    pipeline per replication, so total time is roughly B x that.
*=============================================================================
use `panel', clear
timer clear 2
timer on 2
quietly med2s_ci, outcome(Y) mediator(M) absorb(unit time) treatment(treat) ///
    cluster(cluster) reps(`BTIME') seed(1)
timer off 2
quietly timer list 2
local stata_bs = r(t2)

display as txt _n "3. TIMING  (`N' rows, `c(flavor)', `c(processors)' processor(s))"
display as txt "   point fit            " as res %9.3f `stata_pt' as txt " s"
display as txt "   per bootstrap rep    " as res %9.3f `=`stata_bs'/`BTIME'' as txt " s"
display as txt "   projected B = 1000   " as res %9.1f `=`stata_bs'/`BTIME'*1000/60' as txt " min"
display as txt ""
display as txt "   The projection is arithmetic, not a measurement."
display as txt "   Compare against R's inst/diagnostics/benchmark.R on THIS panel size,"
display as txt "   and match thread counts: fixest uses OpenMP, Stata/MP uses"
display as txt "   `c(processors)' processor(s). Quote both, or set both to 1."
display as txt "{hline 72}"
