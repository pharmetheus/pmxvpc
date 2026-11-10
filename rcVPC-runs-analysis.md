# Analysis of rcVPC Simulation Runs 2a and 3a in `pmxvpc`

**Date:** November 2026  
**Context:** Vignette `vignettes/Part3-deep-dive-rcVPC.Rmd`, script `data-raw/rc-example-data.R`, and reference-correction functions `refcorrect()` / `refcorrectCFB()`.

---

## Executive Summary

**Are runs 2a and 3a superfluous?**  
**Yes.** Mathematically, statistically, and practically, runs 2a and 3a are superfluous.

1. **Zero New Information:** In the vignette case study, `vpctab2a.csv` and `vpctab3a.csv` (runs 2a and 3a) contain deterministic population predictions evaluated at $\eta = 0$. The predicted change from baseline `CDV` in runs 2a and 3a is identical to:
   $$\text{CDV}_{\text{pop}}(t) = \frac{\text{PRED}(t) - \text{PRED}(0)}{\text{PRED}(0)}$$
   calculated directly from the `PRED` column of runs 2 and 3. In our empirical testing across all rows, this algebraic calculation matches `vpctab2a.csv` and `vpctab3a.csv` to within $5 \times 10^{-9}$ (floating-point precision in NONMEM table output).
2. **Replicate Redundancy:** Across all 50 simulation replicates in `vpctab2a.csv` and `vpctab3a.csv`, the population predictions are 100% identical. Simulating 50 replicates of deterministic population predictions produces 6.5 MB of redundant CSV data in `inst/extdata/rcVPC/` (over 65% of that directory).
3. **The Root Cause:** In NONMEM, when simulating with inter-individual variability (`$SIMULATION` with ETAs), user-defined variables in `$ERROR` (such as `CDV = (WTE - BASE)/BASE`) are evaluated using the *individual's* simulated $\eta_i$. NONMEM's built-in `PRED` in `$TABLE` only gives the population prediction of the primary observation $Y$ (body weight `WTE`), not of derived variables. Historically, NONMEM users obtained the population prediction of `CDV` by executing a separate prediction run with `NOETAS` (hence runs 2a and 3a).
4. **API Asymmetry in `pmxvpc`:** `refcorrect()` (for concentrations) was designed cleanly: it takes `ypred = PRED` directly from `simdata` and `refdata` (requiring only 2 simulation files). In contrast, `refcorrectCFB()` was built around the legacy 4-file NONMEM convention, requiring separate `PRED_simdata` and `PRED_refdata` arguments and looking for the column `!!yref` inside them.
5. **Synthetic Data Artifact:** In `data-raw/rc-example-data.R`, `rc_sim_pred` and `rc_ref_pred` were created solely to satisfy this API requirement. Their concentration predictions (`DV`) are already 100% identical to `rc_sim$PRED` and `rc_ref$PRED`.

---

## 1. Technical Background: Why Did Runs 2a and 3a Exist?

### 1.1 The NONMEM Simulation Dilemma for Derived Variables
In NONMEM, consider a turnover model for body weight ($WTE$) where the measured change from baseline ($CDV$) is defined in `$ERROR`:
```text
BASE = WTE_0
CDV  = (WTE - BASE) / BASE
Y    = WTE * (1 + EPS(1))
```

When NONMEM executes a simulation step (`$SIMULATION (seed) SUBPROBLEMS=50`):
- For each replicate, NONMEM samples $\eta_i \sim \mathcal{N}(0, \Omega)$.
- The state variable $WTE_i(t)$ and the derived variable $CDV_i(t)$ are computed using subject $i$'s simulated individual parameters.
- `$TABLE` outputs:
  - `DV`: simulated individual observation with residual error.
  - `PRED`: population prediction ($\eta = 0$) of $Y$ (which is $WTE_{\text{pop}}$, body weight).
  - `CDV`: user-defined variable, which NONMEM computes using individual $\eta_i$.

**Crucially, NONMEM has no built-in `PRED_CDV`.** It only outputs `PRED` for $Y$.

To obtain the population prediction of `CDV` using NONMEM alone, pharmacometricians historically had two choices:
1. **Option A (Separate Run with `NOETAS`):** Re-run the model setting $\eta = 0$ (a prediction run, typically labelled with an "a" suffix, such as 2a for the study design and 3a for the reference design). In run 2a, because $\eta = 0$, $WTE = WTE_{\text{pop}}$ and the calculated `CDV` becomes $CDV_{\text{pop}}$.
2. **Option B (Parallel equations in `$DES`):** Duplicate all differential equations in the control stream to calculate both individual and population states simultaneously. For turnover models or non-linear ODE systems, this is tedious and error-prone.

Because Option A was used in the original case study by Ibrahim et al., four table files were generated:
- `vpctab2.csv`: Simulation under study design (50 replicates).
- `vpctab2a.csv`: Prediction under study design (50 replicates of $\eta = 0$).
- `vpctab3.csv`: Simulation under reference design (50 replicates).
- `vpctab3a.csv`: Prediction under reference design (50 replicates of $\eta = 0$).

### 1.2 Mathematical Proof of Redundancy
Because `PRED` in `vpctab2.csv` already contains the population prediction of body weight ($WTE_{\text{pop}}$), the population prediction of relative change from baseline is simply:
$$\text{CDV}_{\text{pop}}(t) = \frac{\text{PRED}(t) - \text{PRED}(0)}{\text{PRED}(0)}$$

Empirical verification between `vpctab2` and `vpctab2a`:
```r
pd2 <- vpctab2 %>% filter(TYPE == 2)
pd2a <- vpctab2a %>% filter(TYPE == 2)

calc_CDV2 <- pd2 %>%
  group_by(REP, ID) %>%
  mutate(CDV_pop = (PRED - PRED[TIME == 0][1]) / PRED[TIME == 0][1]) %>%
  pull(CDV_pop)

max(abs(calc_CDV2 - pd2a$CDV))
#> [1] 5.018888e-09  (maximum absolute difference across all 33,750 rows)
```
The exact same result holds for `vpctab3` and `vpctab3a` (maximum difference: $4.07 \times 10^{-9}$).

Furthermore, in `vpctab2a.csv`, comparing replicate 1 with replicate 50:
```r
max(abs(pd2a$CDV[pd2a$REP == 1] - pd2a$CDV[pd2a$REP == 50]))
#> [1] 0
```
All 50 replicates in 2a and 3a are exact duplicates of replicate 1.

---

## 2. Is There Any Technical Reason Why 2a and 3a Are Needed?

### 2.1 The rcVPC Mathematical Formula
In Ibrahim, Jonsson & Bergstrand (2025), the reference-corrected change from baseline with lower bound $lb$ consists of:
1. **Prediction correction:**
   $$c_{pc} = lb + (c - lb) \cdot \frac{p_{\text{ref}} - lb}{p - lb}$$
   where $c$ is the simulated or observed change from baseline, $p$ is its population prediction under the simulation design, and $p_{\text{ref}}$ is its population prediction under the reference design.
2. **Variability correction:**
   $$\log(c_{rc} - lb) = \log(p_{\text{ref}} - lb) + \left(\log(c_{pc} - lb) - \log(p_{\text{ref}} - lb)\right) \cdot \frac{\text{SD}(\log(c_{\text{ref}} - lb))}{\text{SD}(\log(c_{pc} - lb))}$$

Notice what inputs are required:
- $c_{\text{obs}}$: observed CFB (from `o$obs$y`)
- $c_{\text{sim}}$: simulated CFB (from `o$sim$y`)
- $c_{\text{ref}}$: simulated CFB under reference design (from `refdata[[yref]]`)
- $p$: population prediction of CFB under study design
- $p_{\text{ref}}$: population prediction of CFB under reference design

Both $p$ and $p_{\text{ref}}$ are scalar functions of time and covariates evaluated at the population parameters $\theta$ with $\eta = 0$. They are deterministic and identical across all simulation replicates.

### 2.2 Why `refcorrect()` Does Not Need Extra Files
In `refcorrect()` (for plasma concentration), the API is:
```r
refcorrect(refdata = PK_refdata, yref = DV, ypred = PRED)
```
Here, `simdata` has `DV` and `PRED`; `refdata` has `DV` and `PRED`. There are only **two** simulation data frames. There are no separate "2a" or "3a" files.

### 2.3 Why `refcorrectCFB()` Currently Requires Extra Files
In `R/refcorrectCFB.R`:
```r
refcorrectCFB.tidyvpcobj <- function(o,
                                     yref,
                                     xref,
                                     refdata,
                                     obsdata = NULL,
                                     simdata = o$simdata,
                                     PRED_simdata = NULL,
                                     PRED_refdata = NULL,
                                     lb = -1,
                                     IDV_refcorr = FALSE,
                                     log = o$lnDV,
                                     ...)
```
`refcorrectCFB()` was implemented to look up `sim_PRED` as `PRED_simdata[[CFB]]` and `ref_PRED` as `PRED_refdata[[CFB]]`:
```r
sim2 <- PRED_simdata %>%
  dplyr::mutate(NREF = REP * 1E8 + REF, sim_PRED = !!CFB) %>%
  dplyr::select(NREF, sim_PRED)

sim4 <- PRED_refdata %>%
  dplyr::mutate(NREF = REP * 1E8 + REF, ref_PRED = !!CFB) %>%
  dplyr::select(NREF, ref_PRED)
```
And it mandates them via:
```r
.rc_check_input(..., require_pred = TRUE)
```
If `PRED_simdata` is missing or NULL, it throws an error:
`refcorrectCFB(): PRED_simdata must be a data.frame (it is NULL).`

**Conclusion:** The only reason runs 2a and 3a are needed today is because the current R function signature of `refcorrectCFB()` mandates `PRED_simdata` and `PRED_refdata` as separate data frames and reads `!!CFB` from them. There is **no mathematical, statistical, or pharmacometric reason**.

---

## 3. What Would Need to Change in `data-raw/rc-example-data.R`?

In `data-raw/rc-example-data.R`, the synthetic data generation currently does:
```r
# Current:
sim <- ref <- vector("list", nrep)
for (r in seq_len(nrep)) {
  state <- .Random.seed
  s <- simulate_study(design)
  sim[[r]] <- cols(
    cbind(REP = r, design[c("REF", "ID", "TIME", "DOSE")]),
    DV = round_sig(s$DV), PRED = round_sig(pred$PRED),
    CFB = round_sig(s$CFB)
  )
  .Random.seed <- state
  s <- simulate_study(ref_design)
  ref[[r]] <- cols(
    cbind(REP = r, ref_design[c("REF", "ID", "TIME", "DOSE")]),
    DV = round_sig(s$DV), PRED = round_sig(pred_ref$PRED),
    CFB = round_sig(s$CFB)
  )
}
rc_sim <- do.call(rbind, sim)
rc_ref <- do.call(rbind, ref)

# Separate prediction data sets:
rc_sim_pred <- cols(rc_sim[c("REP", "REF", "ID", "TIME")],
  DV = round_sig(rep(pred$PRED, nrep)),
  CFB = round_sig(rep(pred$CFB, nrep))
)
rc_ref_pred <- cols(rc_ref[c("REP", "REF", "ID", "TIME")],
  DV = round_sig(rep(pred_ref$PRED, nrep)),
  CFB = round_sig(rep(pred_ref$CFB, nrep))
)
```

Notice that `rc_sim_pred$DV` is already identical to `rc_sim$PRED`. The only thing `rc_sim_pred` adds that `rc_sim` did not have is the population prediction of `CFB`.

### Required Changes in `data-raw/rc-example-data.R`:
1. Include the population prediction of CFB directly into `rc_sim` and `rc_ref`, for example in a column named `PRED_CFB`:
   ```r
   sim[[r]] <- cols(
     cbind(REP = r, design[c("REF", "ID", "TIME", "DOSE")]),
     DV = round_sig(s$DV),
     PRED = round_sig(pred$PRED),
     CFB = round_sig(s$CFB),
     PRED_CFB = round_sig(pred$CFB)
   )
   ref[[r]] <- cols(
     cbind(REP = r, ref_design[c("REF", "ID", "TIME", "DOSE")]),
     DV = round_sig(s$DV),
     PRED = round_sig(pred_ref$PRED),
     CFB = round_sig(s$CFB),
     PRED_CFB = round_sig(pred_ref$CFB)
   )
   ```
2. Once `refcorrectCFB()` supports `ypred = PRED_CFB`, `rc_sim_pred` and `rc_ref_pred` become completely unnecessary.
   - If backward compatibility is required, `rc_sim_pred` and `rc_ref_pred` can still be saved in `data/` or documented as legacy objects.
   - If clean deprecation is preferred, `save(rc_sim_pred, ...)` and `save(rc_ref_pred, ...)` can be removed from `data-raw/rc-example-data.R`.

---

## 4. What Would Need to Change Elsewhere in the Package?

To make `refcorrectCFB()` as intuitive and clean as `refcorrect()`, changes would be needed across six areas:

### 4.1 `R/refcorrectCFB.R` (API & Implementation)
1. **Add `ypred` Argument:**
   Update the method signature:
   ```r
   refcorrectCFB.tidyvpcobj <- function(o,
                                        yref,
                                        xref,
                                        ypred = NULL,
                                        refdata,
                                        obsdata = NULL,
                                        simdata = o$simdata,
                                        PRED_simdata = NULL,
                                        PRED_refdata = NULL,
                                        lb = -1,
                                        IDV_refcorr = FALSE,
                                        log = o$lnDV,
                                        ...)
   ```
2. **Make `PRED_simdata` and `PRED_refdata` Optional:**
   Update `.rc_check_input()`:
   - When `!is.null(ypred)` (or when `ypred` is supplied), `PRED_simdata` and `PRED_refdata` are optional (`require_pred = FALSE`).
   - If `PRED_simdata` is NULL, predictions are extracted directly from `simdata[[ypred]]` and `refdata[[ypred]]`.
   - If `ypred` is not supplied, retain the legacy behavior where `PRED_simdata` and `PRED_refdata` are required, ensuring 100% backward compatibility with existing scripts.
3. **Handle `IDV_refcorr = TRUE`:**
   When `IDV_refcorr = TRUE`, the independent variable also needs a population prediction:
   - Allow an `xpred` argument (e.g. `xpred = PRED`), reading from `simdata` and `refdata`.
   - Fall back to `PRED_simdata[[xref]]` if `PRED_simdata` is provided.

### 4.2 `R/refcorrect.R` (Exposure-Response Consistency)
- In `refcorrect()`, when `IDV_refcorr = TRUE`, currently `PRED_simdata` and `PRED_refdata` are required to supply `IDV_PRED`.
- Allow an `xpred` argument (defaulting to `PRED` if `xref` is `DV`) so that `refcorrect(..., IDV_refcorr = TRUE)` can also run with only two datasets (`simdata` and `refdata`).

### 4.3 `inst/extdata/rcVPC/` and `data-raw/thin-extdata.R`
- **Delete Files:** Remove `vpctab2a.csv` (3.28 MB) and `vpctab3a.csv` (3.29 MB).
- **Package Size Reduction:** Saves ~6.5 MB of uncompressed CSV text from the package bundle.
- **Update `thin-extdata.R`:** Update the loop from:
  ```r
  for (f in c("vpctab2", "vpctab2a", "vpctab3", "vpctab3a"))
  ```
  to:
  ```r
  for (f in c("vpctab2", "vpctab3"))
  ```

### 4.4 `vignettes/Part3-deep-dive-rcVPC.Rmd`
- In the case study setup:
  ```r
  sdata <- read_sim(2)
  refdata <- read_sim(3)
  # Runs 2a and 3a are no longer read!
  ```
- In the PD / Change from Baseline section:
  Calculate the population prediction directly from `PRED` in R:
  ```r
  PD_sdata <- PD_sdata %>%
    group_by(REP, ID) %>%
    mutate(PRED_CDV = (PRED - PRED[TIME == 0][1]) / PRED[TIME == 0][1]) %>%
    ungroup()

  PD_refdata <- PD_refdata %>%
    group_by(REP, ID) %>%
    mutate(PRED_CDV = (PRED - PRED[TIME == 0][1]) / PRED[TIME == 0][1]) %>%
    ungroup()
  ```
  Then call:
  ```r
  rcVPC_cfb <- observed(PD_odata, x = TIME / 168, yobs = CODV) %>%
    simulated(PD_sdata, ysim = CDV) %>%
    refcorrectCFB(
      lb = -1,
      yref = CDV,
      ypred = PRED_CDV,
      refdata = PD_refdata
    ) %>%
    binning(bin = TIME) %>%
    vpcstats(qpred = c(0.1, 0.5, 0.9))
  ```
  *Result:* The user only loads 3 tables (observed, simulated, reference) instead of 5, making the workflow intuitive, standard, and easy to replicate.

### 4.5 `R/data.R`, `man/`, and `tests/`
- Update roxygen documentation in `R/data.R`, `R/refcorrectCFB.R`, and `R/refcorrect.R`.
- Regenerate `.Rd` documentation (`man/rc_pred.Rd`, `man/refcorrectCFB.Rd`, etc.).
- Update tests in `tests/testthat/test-rcVPC.R`, `test-rcvpc-checks.R`, and `test-regress-rcvpc.R` to test both the new single-table `ypred` syntax and the legacy `PRED_simdata` syntax.

---

## 5. Comparison of Workflow Complexity

| Workflow Aspect | Current State (with 2a & 3a) | Proposed State (without 2a & 3a) |
| :--- | :--- | :--- |
| **NONMEM Runs** | 4 simulation runs (2, 2a, 3, 3a) | 2 simulation runs (2, 3) |
| **Vignette Files Read** | 5 files (`xptab1`, `vpctab2`, `2a`, `3`, `3a`) | 3 files (`xptab1`, `vpctab2`, `vpctab3`) |
| **Extdata Storage** | ~9.9 MB | ~3.4 MB (65% reduction) |
| **Bundled R Data Sets** | 5 datasets (`rc_obs`, `rc_sim`, `rc_ref`, `rc_sim_pred`, `rc_ref_pred`) | 3 datasets (`rc_obs`, `rc_sim`, `rc_ref`) |
| **`refcorrectCFB()` Call** | Requires 4 data frames (`simdata`, `refdata`, `PRED_simdata`, `PRED_refdata`) | Requires 2 data frames (`simdata`, `refdata`) + `ypred = ...` |
| **Conceptual Consistency** | Asymmetric: `refcorrect()` uses `ypred`; `refcorrectCFB()` uses extra datasets | Symmetric: both use `ypred` column from `simdata` & `refdata` |

---

## 6. Strategic Recommendation

1. **Adopt `ypred` in `refcorrectCFB()`:** Add `ypred` to `refcorrectCFB()` so that predictions can be read directly from a column in `simdata` and `refdata`. Retain `PRED_simdata` / `PRED_refdata` as optional fallback arguments for backward compatibility.
2. **Remove `vpctab2a.csv` and `vpctab3a.csv`:** Eliminate these files from `inst/extdata/rcVPC/`. This significantly reduces package weight and removes confusing artifacts.
3. **Simplify `vignettes/Part3-deep-dive-rcVPC.Rmd`:** Demonstrate computing the population prediction of change from baseline directly in R or via `ypred`. Clearly explain to users that separate `NOETAS` NONMEM runs are not required when population predictions are available in the simulation tables or easily computed in R.
4. **Update `data-raw/rc-example-data.R`:** Add `PRED_CFB` to `rc_sim` and `rc_ref`, deprecating the separate prediction datasets `rc_sim_pred` and `rc_ref_pred`.
