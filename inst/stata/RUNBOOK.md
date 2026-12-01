# Cross-implementation run and timing — runbook

Two questions, answered in this order:

1. **Do the two implementations agree?** Row sets first, then estimates.
2. **How do they compare on speed?** Same panel, matched thread counts.

Don't reverse them. A sample difference shows up as an estimate difference,
and a timing comparison on disagreeing code measures nothing.

---

## Step 1 — export from R

From the package root:

```r
devtools::load_all()

d <- med2s_simdgp(n_units = 300, n_periods = 16, cohorts = c(8, 11, Inf),
                  n_clusters = 60, seed = 1)

med2s_export(d, yname = "Y", mname = "M", treatment = "treat",
             idname = "unit", tname = "time", cluster_var = "cluster",
             dir = "med2s_compare", B = 200, engine = "fixest")
```

`engine = "fixest"` matters past a few hundred units: the R reference
engine's own orthogonality defect grows ~1.6e-15 per design column, so above
that it is the noisier of the two and would be the source of any
disagreement.

Writes `med2s_compare/` with `panel.csv`, `r_rows.csv`, `r_scalars.csv`,
`boot_idx.csv`.

## Step 2 — compare in Stata

From the directory holding `med2s_compare/`:

```stata
do compare_med2s.do
```

It stops at section 1 if the estimation samples differ, and prints the first
20 offending rows with `keep_fit`, `identified` and both `in_est` flags.

**If section 1 fails**, the disagreement is in row selection, not arithmetic.
`r_scalars.csv` carries R's exclusion breakdown — `dropped_singleton`,
`dropped_unit_absent`, `dropped_time_absent`, `dropped_disconnected` — which
says which rule fired. The likeliest causes, in order:

- **Singleton handling.** R peels singleton units and periods to a *fixed
  point* by default (reghdfe convention), and a peeled unit loses its treated
  rows too. Check `dropped_singleton`.
- **The cross-component case** (SPEC §3.3.1): unit and period both present in
  the untreated-row graph but in different connected components. Every level
  exists, so a naive screen passes the row. Check `dropped_disconnected`.
- **Complete-casing order.** R drops incomplete rows on Y, M, treatment and
  all first-stage covariates *jointly*, before the fit sample is built.

**If section 2 shows mismatches**, check `sig_*` separately from the rest.
The decomposition and the signal test can fail independently, and `sig_se`
disagreeing while `sig_d` agrees points at the influence-SE centring
(plain mean of r², not v1/v0).

## Step 3 — timing

Run both sides on the same panel size.

```r
Rscript inst/diagnostics/benchmark.R 300
```

```stata
display c(processors)     // note this number
do compare_med2s.do       // section 3 reports Stata's timings
```

**Match the thread counts or the number is meaningless.** `fixest` uses
OpenMP, Stata/MP uses processors. `benchmark.R` reports a `threads` column
and runs `fixest` at both 1 thread and the machine default; compare the
1-thread R row against a Stata run with `set processors 1` for the
like-for-like figure, and the defaults against each other for what a user
actually experiences. Quote both.

**Per-rep seconds is the number that matters.** `med2s_ci` re-runs the entire
pipeline per replication, so total time is roughly `B ×` that. Both sides
report a `B = 1000` projection; both are arithmetic, not measurements.

## What a clean result looks like

```
1. ROW SETS
   estimation-sample mismatches: 0 of 4800
   identical.

2. ESTIMATES
   ... rel.diff column all < 1e-7 ...
   mismatches at tol 1e-7: 0
   the two implementations agree.
```

## Known limits of this harness

- The `.do` file is written against 4.1.1's documented syntax but has never
  been executed. Expect to fix something on first run.
- Section 3 times `med2s_ci` with **Stata drawing its own bootstrap samples**.
  `boot_idx.csv` exists so the two sides *could* consume identical draws and
  have exactly comparable SEs, but wiring it into `med2s_bs` is a separate
  change. Until then, bootstrap SEs are comparable distributionally only —
  the point estimates in section 2 are the exact check.
- Covariates, `anticipation()` and `version()` are supported by the export but
  the `.do` file runs the bare default spec. Add the matching options to both
  sides together if you want to compare a non-default spec.
