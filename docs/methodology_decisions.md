# Methodological decisions log (ADR)

> **Note (2026-10-30).** This is a dated log: each entry keeps the figure numbers of its date, and
> those numbers changed several times. Current numbers and the mapping are in `docs/figure_plan.md`.

> **Goal:** same scientific approach as the original MATLAB code, but improving the
> methodology where justified. Each divergence from MATLAB is recorded
> here with its before/after and its reason, to feed the *Methods* section of the paper
> and the replies to reviewers.
>
> **Status of each decision:** `propuesta` → `aprobada` → `implementada`.
> This is **deliverable (A): core audit** of the 10 functions in
> `MCA_sst_pcp_SAHEL_JAS/MCA_sst_pcp/MCA_functions/`.
>
> **2026-06-03 — D-1 … D-9 APPROVED** by the author. **D-10 DECIDED** (criterion):
> replace Cochran with **Monte Carlo field significance** (option A + effective DOF C);
> FDR (B) on the maps; sensitivity analysis (D) → **location pending** (body vs
> supplementary; decide on seeing results). License: MIT (confirmed). GitHub handle:
> pending (TODO in CITATION.cff/README). The core is now ready to be implemented.
>
> **2026-06-04 — D-1 … D-8 IMPLEMENTED** in `src/sahelsst/core/` (`mca.py`, `regression.py`,
> `filtering.py`, `masking.py`, `stats.py`, `surrogates.py`). Pending: numerical baselines
> against MATLAB in `tests/reference/` (when data are available), recalculation of SCF (D-1) on real
> data, and D-9 (xarray/NetCDF I/O), which materialises in the preprocessing phase.
>
> **2026-06-04 — D-10 IMPLEMENTED** in `src/sahelsst/analysis/sst_skill.py`: Monte Carlo field
> significance (coupled Ebisuzaki, `core/surrogates.py`) + effective DOF (Bretherton 1999)
> + FDR (Wilks 2016) as **primary ACC gate**, and **MSSS/Murphy (1988)** as second
> metric. Agreed design: MSSS as **diagnostic (option C)** with switch `msss_gate=True`
> to raise it to **hard gate (option B)** without touching more code. 46 tests green (incl. the
> key property: the field test controls false positives where the count+Cochran
> over-rejects). **Pending:** run on real data and verify whether the 5 systems at lead 1
> hold; location of the sensitivity analysis (body vs supplementary).
>
> **2026-06-15 — D-12 and D-13 APPROVED** (methodological discussion of part 2: teleconnection
> analysis after the SST screening). **D-12:** objective comparison metrics + **unified option A**
> (the whole teleconnection block with the **own** expansion coefficient of each
> case, `U_sist`; the `U_obs` imposed on model fields in the draft is corrected). **D-13:**
> **per-basin** screening (not AND of the three) + **broad set** for the fidelity↔skill scatter
> + **lead axis** (cube systems × basins × leads). Synthesis figure "predictability
> map" remains **open** (decide on seeing results).
>
> **2026-06-16 — D-16 APPROVED + leads revised.** Cube to **leads 1–3** (full JAS; C3S only gives
> leadtime 1–6, verified against CDS) — D-13 updated. **D-16** (D-9 preprocessing + conventions):
> neutral `processed` (physical anomalies with drift corrected); **linear detrend** of everything as
> an analysis switch (primary on, **supplement = full study off**); precip standardised per point;
> regression on field-as-it-enters; baseline 1993–2016. Primary observations (OISST/GPCC) already on disk.
>
> **2026-06-17 — D-10 EXECUTED on real data.** Wired in `src/sahelsst/analysis/screening.py`
> (`processed`→science bridge) + `scripts/04_screen_sst.py`. Cube **18 systems × 3 basins × 3 leads
> = 162** combinations; gate **per basin** (not AND, D-13), 1000 surrogates. **Primary (detrend ON):
> 143/162 pass** — PAC 18/18/18 (index ACC .90→.76), ATL 18/18/12 (.51→.24, spring
> barrier), MED 17/13/11 (.33→.05, marginal/persistence); only failure at lead 1 = `cmcc_s4` MED.
> **Supplement (detrend OFF): 156/162** — the extra passes concentrate in ATL-L3 and MED-L2/3 (skill
> aliased by **shared low frequency model↔obs** —trend + decadal/AMV, not separable in
> 1993–2016—; PAC immune) → **validates detrend ON as primary**
> (isolates the interannual teleconnection skill, focus of the paper). Continuous scalar skill `acc_index`/`msss_index`
> (cos-lat area index) emitted for the D-13 scatter. Outputs: `data/interim/screening/sst_screening{,_nodetrend}.csv`
> + `sst_masks{,_nodetrend}.nc` (FDR→F4). Diagnostics in `figures/diagnostic/`. **Open loose end:** location
> of the sensitivity analysis (no change).
>
> **2026-06-17 — D-16 REVISED: filtering and primary (after reviewing Suárez-Moreno et al. 2018, JClim).**
> The MO2DAP MATLAB and the 2018 paper isolate the interannual band with a **Butterworth high-pass (8-yr MO2DAP /
> 7-yr paper, `filtfilt`)**. **That filtering is DISCARDED for this study** (not as supplement, out) for
> three reasons, dominated by the question of **operational predictability of dynamical systems**: (1) `filtfilt`
> is **acausal** (uses the future) → no operational forecast can realise it, so measuring skill on the
> filtered series measures something unrealisable; (2) it erases the **real predictability** tied to the
> decadal/trend component that a model can indeed get right; (3) over **24 years** an 8-yr high-pass leaves ~3 cycles
> and sinks the DOF. The high-pass made sense in the paper (1921–2010, 90 yr) because the question was
> to diagnose the interannual mechanism/(non-)stationarity against the multidecadal background — **a different question**.
> **Consequence (changes the D-16 primary):** the linear detrend is equally *in-sample*/acausal and
> also removes predictability from the trend → **PRIMARY = full signal (unfiltered, no detrend)** in
> EVERYTHING (ACC D-10 and MCA), single coherent reading for the central scatter. **Linear detrend ON becomes
> an attribution SUPPLEMENT** (how much of the skill/teleconnection is interannual vs trend; D-10 already gave it:
> 156 full signal vs 143 detrended). **Safeguard in the MCA:** trend-contamination diagnostic
> — `U`/`V` of the leading mode are correlated with a linear ramp; if mode 1 on the full signal is essentially
> the trend in some basin, it is reported and for that basin the detrend supplement is used. The physical
> validation of the MCA wiring (2026-06-17) reproduces the (non-)stationarity of the paper: tPAC and eMED in SC phase
> (significant) in 1993–2016 → strong and with correct sign (El Niño→dry Sahel; warm Med→wet Sahel;
> `rUV` tPAC 0.54 = identical to the paper); tATL in **NSC** phase (broken after ~1990, Fig 2b) → weak leading mode
> (SCF 0.54), non-significant footprint and ambiguous sign = the broken teleconnection, not an error.
>
> **2026-06-17 — D-12 REFINED: TWO-FACET M1 + regression domains + system-specific footprint.**
> On wiring M1 on real data it was found that **over the Sahel box the footprint is almost uniform**
> (the whole Sahel dries/wets at once) → the (uncentred) **congruence** captures sign+amplitude of the
> mean RESPONSE, but the **centred pattern-corr ≈ 0** (there is no intra-box spatial structure to match;
> verified: pcorr@Sahel 0.03/0.07/−0.09 vs pcorr@WAfr 0.42/0.19/0.16). Therefore **M1 reports two complementary
> facets** (validated by the author): `m1_response` = **congruence @ SAHEL** (response fidelity,
> PRIMARY, pre-registered, operationally relevant) and `m1_structure` = **pattern-corr @ West Africa**
> (fidelity of the spatial structure, e.g. the Guinea–Sahel dipole). Weights `w = cos(lat)·|Rg_obs|` (SOFT
> mask, no adjustable box edge); sensitivity = weight by obs significance. This **does not alter the
> pre-registration** (the Sahel remains the response domain). **Regression convention** (config
> `regression_domains`): U/V are calculated in the MCA box but the maps are regressed over a **larger
> domain** (dotted MCA box): SST by basin (ENSO/Atlantic/Med, colour scale PER BASIN so that MED is not
> a speck), precip West Africa. **Interpretation of the central scatter (M3):** X = ACC (SST
> skill), Y = `m1_response` (fidelity). If skill≡fidelity they would fall on a diagonal; **they do NOT** → SST
> skill is **necessary but not sufficient** ("right SST, wrong teleconnection" quadrant: e.g. eccc_s3/s5,
> meteo_france_s9, ncep_s2 in PAC). **Caveat:** where the obs footprint is not significant (tATL/NSC) the
> congruence is **ill-conditioned** → the scatter there is noise; M4 will quantify it.
> **System-specific** view = footprint matrix (systems × basin·lead, colour=fidelity, hatching=does not pass gate; embryo of F7).
> Implemented in `analysis/metrics.py` + `scripts/06_metrics.py`. **Pending: M4** (bootstrap → error
> bars + flag fidelity as non-evaluable where obs not significant).
>
> **2026-06-17 — M4 IMPLEMENTED (year bootstrap) + reordering of facets.** Year bootstrap
> **uniform obs↔system** (paired resampling of the 24 years, 1000 replicates; `bootstrap_fidelity` in
> `analysis/mca_teleconnection.py`, `scripts/07_bootstrap.py`). It is the **consistent** uncertainty (all
> cells and both sides share 1993–2016). **Finding that reorders D-12:** (1) the OBSERVED footprint
> @Sahel is barely significant (FDR: PAC 0/240, ATL 0/240, MED 4/240) → the TARGET is noisy at n=24;
> (2) hence `m1_response` (congruence @Sahel) has **huge CIs** (width ~1.4 even in ENSO), whereas
> `m1_structure` (pattern-corr @WAfr, ~1400 points) is **robust** (CI ~0.5–0.7, bounded away from 0).
> **Decision (A, validated):** the **central scatter uses `m1_structure` as primary Y** (robust, with CI) and
> `m1_response` as **honest complement** (with its wide CI in view); "skill ≠ fidelity" is kept
> but the robust fidelity is the **structural** one. **Non-evaluable flag** anchored to the **robustness of the
> observed mode** = obs SCF < 0.70 (flags ATL: SCF_obs 0.56; PAC/MED ~0.88) — more defensible than the FDR
> of the footprint (which, over the large domain, was too strict and flagged everything). In the structure
> scatter a **positive relationship** skill↔fidelity emerges (PAC upper right), with real spread.
> **MEMBERS = documented limitation:** D-16 only persisted per-member the key INDICES (not the maps),
> so the member bootstrap of the *footprint* would require re-reading raw data, N varies (10–60) and obs has no
> members → the year bootstrap (dominant, uniform) is primary; the member-spread complement
> at index level (option 3) remains available but not implemented.

> **2026-06-18 — STEP B: MECHANISTIC facet of M1 implemented.** Closes the physical verdict on the
> teleconnection on the CIRCULATION side (`analysis/mechanism.py`, `scripts/08_mechanism.py`).
> Per cell (system, basin, lead) the fields of the pre-registered sector
> (`config.teleconnection_metrics.mechanism_sectors`) are regressed on **U of mode 1** (option A: each source with its
> own U; circulation obs = **ERA5**, systems = their field at the lead) and obs↔system are compared with
> **weighted congruence** (sign+amplitude, primary) and **pattern corr** (structure), with weight
> w=cos(lat)·|obs_pattern|. Fields derived with **`windspharm`** (χ/ψ/divergent wind, spherical harmonics)
> on the **global** field and cropped to the sector (windspharm returns lat N→S → `sortby('lat')`); moisture
> flux = product u·q, v·q. Vectors → congruence on the two concatenated components. **Robustness:**
> some systems mask 850 hPa below the surface (e.g. BoM ~11% NaN over high terrain) → comparison is
> only at common finite points obs∩system; `ncep_s2` lacks `q_850` → ATL/MED not evaluable (PAC
> yes) → **156/162 cells**. Diagnostic beacon: `scripts/diag_mechanism.py` (`--layout {grid,stacked}`).
> Output: `data/interim/metrics/mechanism{,_detrend}.csv`.
>
> *(2026-06-18, refinement)* PAC sector symmetrised to **30S–30N** (`[-180,180,-30,30]`, formerly −20..30):
> χ₂₀₀ is planetary and the Walker overturning is symmetric about the equator → its SH branch is
> included. **Mechanism beacon convention: display == metric sector** for the 3 basins (unlike
> SST/precip, where display ⊇ MCA box with dashed box, because there the MCA box is the *predictor*
> region; here the sector IS the diagnostic region, there is nothing to expand → no dashed box).
> Null numerical effect: PAC +0.93 → +0.938 (the models also reproduce the SH branch).
>
> *(2026-06-18, PRINCIPLED decision — mechanism variables)* Weakness detected: the mechanism
> variables came from the draft without an explicit criterion (a reviewer would ask "why these and not others?").
> **Decision:** the METRIC uses **ONE primary variable per basin**, anchored to the established physical mechanism:
> **PAC = χ₂₀₀** (upper-level divergent circulation = **Walker** cell, remote teleconnection);
> **ATL = uvq₈₅₀** and **MED = uvq₈₅₀** (**low-level moisture transport** towards the Sahel — same
> diagnostic for the two moisture basins). **Dropped from the headline**: `divwind200` (=∇χ, redundant
> with χ₂₀₀, no new information), `mslp` and `q850` (secondary), `ψ₂₀₀` (rotational part, different facet).
> The secondary ones remain available for **figures** (background scalar + vector quiver, D-14), not for
> the metric. Defence sentence: *"ENSO acts through the upper-level divergent circulation (Walker); Atlantic and
> Mediterranean through low-level moisture transport at 850 hPa."*
> **Recomputed numbers (more honest and discriminating):** mech_congruence median **PAC +0.97**
> [+0.72,+0.99] (near-perfect Walker) ≫ **ATL +0.22** [−0.12,+0.56] (monsoon flow barely reproduced;
> the earlier +0.51 was inflated by mslp) > **MED −0.06** [−0.56,+0.53] (Mediterranean transport **not even
> reproduced**: negative median). The Walker≫monsoon>Med gradient sharpens. **Pooled causal chain** (scatter
> `scripts/09_scatter_mechanism.py`): r(mechanism,footprint)=+0.48, r(skill,footprint)=+0.44, r(skill,
> mechanism)=+0.63; the argument does NOT live in the pooled r (it mixes basins) but in the **per-basin contrast**:
> MED has decent SST skill but mechanism ~0 → it is the sharp counterexample of "skill ≠ fidelity".
>
> *(2026-06-18, mechanism UNCERTAINTY)* M4 (`07_bootstrap.py`) covered footprint/skill/rUV but NOT the
> mechanism. Added `mechanism.bootstrap_mechanism` + `scripts/11_bootstrap_mechanism.py`: year bootstrap
> uniform obs↔system (300 replicates; windspharm/derived fields are calculated ONCE, the loop only
> re-regresses on the resampled U) → IC95 of mech_congruence per cell + flag `crosses_zero`. **Result
> that shields the thesis:** fraction of cells with **significant** mechanism (IC95 does not cross 0) —
> **PAC 51/54** (full signal) / 52/54 (detrend); **ATL 0/51 and MED 0/51** (full signal), MED 2/51
> (detrend). That is: the moisture teleconnection (Atlantic, Mediterranean) **is not significantly
> reproduced by ANY system** at n=24, while the Walker (PAC) is robust in almost all.
> Output: `data/interim/metrics/mechanism_boot{,_detrend}.csv`. **Performance note:** the SVD/regression
> loop runs with **single-threaded BLAS** (`OMP_NUM_THREADS=1`); multithreaded (and worse, two processes in
> parallel) the cores are oversubscribed and it crawls (from minutes to hours). PENDING: show the CI in
> the figures (mark in the F6 fingerprint the cells with CI crossing 0).
>
> *(2026-06-18, style of synthesis figures)* Mechanism colour in F6/F7 = **`Spectral_r`** (diverging
> WITHOUT white: blue=−, green-yellow≈0, red=+ → everything coloured, prevents ATL/MED ≈0 from "fading" as
> with RdBu_r); fingerprint numbers in black. **Isolated F7** = panel (b) (causal link mechanism→footprint),
> `scripts/09_scatter_mechanism.py --layout causal` → `scatter_F7_causal.png`. Global size convention:
> larger marker = shorter lag.
>
> **2026-06-22/24 — D-18, D-20 … D-23 documented (implementation batch + supporting figure).**
> **D-18:** fixed the **nonlinear moisture flux bug** (`u'·q'`, only the 2nd-order eddy,
> underestimated ATL/MED) → `q·u`/`q·v` on the full field and then anomaly (`scripts/03b_moisture_flux.py`);
> the qualitative conclusion (ATL/MED do not reproduce the moisture) does not change, but the honest numbers of
> uvq₈₅₀/mfc₈₅₀ come from here and feed D-17/D-21/D-23. **D-20:** **combination of the
> ECCC/CanSIPS components** (s4+s5=v3, s2+s3=v2) into one operational system (linear=mean; nonlinear flux=combined full
> field from raw; per-member idx=concatenation; `scripts/03c_eccc_combine.py`) → **main cube =
> 16 systems**, loose components to the supplementary. **D-21:** **moisture budget decomposition** of the
> local signature `−∇·(qV)′` into thermodynamic + dynamic + transient (Held&Soden06/Seager10), with the mean
> state in `scripts/03d_mean_state.py` and the figure `22_moisture_budget.py` (supplementary). **D-22:**
> consolidated the **common visual language** of the synthesis figures (F4/F6/F7/F8): marker=basin,
> size=lead, fill+grey edge=robust/hollow=not, IC95 bars, mechanism `Spectral_r`. **D-23:** **supporting
> F8** — added-variable plot showing that the **mean state bias (mfc_clim=−∇·(q̄V̄)) degrades the
> teleconnection BEYOND SST skill** (partial r|ACC: PAC −0.60, ATL −0.69, MED −0.70; n=42/basin, leads
> 1–3); explains the "skill ≠ fidelity" (MED) and anchors D-19. **Pending** (not blocking): sensitivity test
> of the σ-ratio/MSSS gate (D-19, supplementary).

Impact legend:
- 🟥 **high** — may change results/figures or claims of the paper.
- 🟧 **medium** — improves rigour/robustness; minor numerical changes.
- 🟩 **low** — cleanup/reproducibility; no scientific effect.

---

## D-1 · Ill-defined squared covariance fraction (SCF) — `MCA.m`  🟥

**Current MATLAB**
```matlab
diagD = diag(D);            % valores singulares σ_i
Dns   = diagD / sum(diagD); % σ_k / Σσ_i
Dn    = Dns(n);
```
The comment calls it *squared covariance fraction (scf)*, but it calculates the
**singular value fraction**, not the SCF.

**Problem.** The canonical SCF (Bretherton et al. 1992; Wallace et al. 1992) is
`SCF_k = σ_k² / Σ_i σ_i²`. The reported quantity (`σ_k / Σσ_i`) is numerically different
and mislabelled. Moreover `C = Y*Z'` is not divided by `nt` (it is a scatter matrix, not a
covariance matrix); this does not affect patterns or ratios, but it is worth fixing for clarity.

**Proposal.** Calculate `scf = s**2 / np.sum(s**2)` and, optionally, also the total squared
covariance (SC) and the NC ratio for tables. Keep `C = Y@Z.T / (nt-1)` so that the
singular values are interpretable covariances.

**Impact.** 🟥 **APPROVED — and confirmed against the draft.** The manuscript
(§ *Maximum covariance analysis*) **defines the SCF correctly**: "*proportion of the total
squared covariance*", with `SCF_k = λ_k / Σλ_i` where `λ` is the **eigenvalue** of the mode. Since
in the SVD `λ = σ²`, the paper's definition is `σ²/Σσ²` (the canonical one). **`MCA.m` calculated
`σ/Σσ`, which does NOT match the paper's own equation.** Therefore this is not a relabelling: the
port implements the paper's definition (`s**2/sum(s**2)`) and **the SCF values
must be recalculated**; the numbers appearing in the draft / Fig. 1 caption (if they came from `MCA.m`)
must be updated. Action on implementing: locate the SCF values quoted in the text and
the figures and regenerate them.

---

## D-2 · Regression significance test is a paired t-test — `RGttest.m`  🟥

**Current MATLAB**
```matlab
Rg    = (U * var_seasonal) / nt;
sig_i = ttest(U, var_seasonal_i, 'Tail','both', 'alpha',alpha);  % t-test PAREADO
```

**Problem.** `ttest(a,b)` with two vectors of equal length tests
`H0: media(U − x_i) = 0`. That does **not** assess whether the regression/correlation at point `i`
is significant: it compares the means of two series, not the slope. Since `U` is
standardised and `x_i` is an anomaly (mean ≈ 0), the test ends up depending mainly on
whether `media(U) ≈ 0`, not on the strength of the spatial relationship. It is statistically incorrect
for a regression map.

**Proposal.** Significance of the coefficient via a test on the correlation:
`t = r * sqrt((n−2)/(1−r²))`, `df = n−2`; **or** a permutation test (consistent with
`RgMontecarlo2.m`, already used in another branch of the code). I recommend **unifying everything on
permutation** (see D-4) to have a single defensible criterion throughout the paper.

**Impact.** Changes which points appear as significant (shading/dots) in the
regression figures. 🟥

---

## D-3 · Significance of *differences* via `ttest2` on products — `difRGttest1.m`, `difRGttest2.m`  🟥

**Current MATLAB**
```matlab
var1_i = U1 .* var_seasonal_i;
var2_i = U2 .* var_seasonal_i;
sig_i  = ttest2(var1_i, var2_i, 'Tail','both', 'alpha',alpha);
```

**Problem.** `ttest2` (two samples, independent variances) tests whether
`media(U1·x) = media(U2·x)`. But (a) both samples share `x` and `U1,U2` are
correlated → independence is violated, variance is badly estimated; (b) the mean of the
product is not the regression coefficient whose difference is to be tested. It is a fragile
proxy for "is `Rg1 − Rg2` significant?".

**Proposal.** Replace with the difference permutation test already present
(`difRgMontecarlo.m` → `RgMontecarlo.m`), which is the correct approach. That is:
**deprecate `difRGttest1/2` in favour of Monte Carlo** and keep a single
difference method.

**Impact.** Affects the regression *difference* maps (obs − model, lead1 − lead4…). 🟥

---

## D-4 · Monte Carlo: few permutations, no seed, not reproducible — `RgMontecarlo.m`, `RgMontecarlo2.m`  🟧

**Current MATLAB**
```matlab
np = 300;
... Nu = randperm(nt); ...        % RNG sin semilla
if abs(m(j)) < abs(sigM(j)); sig(j)=sig(j)+1; end
sig = sig/p*100;                  % percentil empírico (mayor = más significativo)
```

**Problem.**
1. **`np = 300`** gives unstable p-values near 95 % (resolution ~0.33 %). Modern
   standard: ≥ 1000 (better 5000–10000) — cheap in vectorised NumPy.
2. **Unseeded RNG** ⇒ results not reproducible between runs (critical for a
   paper). Fix `numpy.random.default_rng(seed)` from `config.yaml`.
3. **`u` and `c` are permuted independently**; permuting one suffices to break the
   pairing (doing both is redundant, not incorrect).

**Proposal.** Vectorised implementation with fixed seed, configurable `n_permutations`
(default 1000), explicit two-tailed test. Keep exactly the logic of the
statistic (difference of regressions, |perm| < |obs|).

**Impact.** Stabilises the significance contours and makes them reproducible. Small numerical
changes relative to a given MATLAB run. 🟧

---

## D-5 · Hand-made MCA mode sign convention — `MCA.m` (+ scripts `set_U_signs`, `A1_2/A1_3`)  🟧

**Current MATLAB.** The sign of the SVD singular vectors is arbitrary; in the
original code it is corrected **manually** per model/region with dedicated scripts.

**Problem.** Manual sign adjustment is error-prone, not reproducible and hard for a
reviewer to audit.

**Proposal.** **Deterministic** sign convention: fix the sign so that the
expansion `U` (or the spatial pattern over a reference box, e.g. Mediterranean
SST or Sahel precipitation) has positive correlation with a reference
index. Document the rule. Removes the manual step entirely.

**Impact.** Same patterns, consistent and automatic signs. 🟧 (Decision: which
reference to use to fix the sign? — to be agreed.)

---

## D-6 · Two significance criteria coexist (t-test vs Monte Carlo)  🟧

**Observation.** The code has two parallel routes: `RGttest`/`difRGttest*` (t-test) and
`RGvarsig`/`RgMontecarlo*`/`difRgMontecarlo` (permutation). Different figures may
have been generated with different criteria.

**Proposal.** Unify on **a single significance method** for the whole study
(recommended: permutation, D-2+D-3+D-4), and optionally add **false discovery
rate control / field significance** (Wilks 2016, FDR) given that a map
performs thousands of simultaneous tests. The latter is a modern improvement well regarded by
reviewers.

**Impact.** Methodological coherence throughout the paper; FDR usually *reduces* the shaded
area (more conservative, more defensible). 🟧

---

## D-7 · Interannual Butterworth filter — `lowButter.m`  🟩

**Current MATLAB**
```matlab
[c12,d12] = butter(4, 2/cutoffper, 'low');   % cutoff = cutoffper años
% padding por reflexión (Mann 2004, "minimum slope") + filtfilt (zero-phase)
```

**Assessment.** It is **well designed**: 4th order, `filtfilt` (zero phase) and reflection
padding at the edges. It carries over almost 1:1 to `scipy.signal.butter` + `filtfilt`.

**Proposal.** Faithful port; expose `order`, `cutoff_years` and `boundary` through `config.yaml`;
document that "interannual" is `total − low-pass`. Verify that the reflection padding
reproduces MATLAB's (unit test). 🟩

---

## D-8 · NaN masking with a loop — `removeNaN2.m`  🟩

**Current MATLAB.** Loop over `ns` to detect columns (grid points) without NaN.

**Proposal.** Vectorise: `valid = ~np.isnan(field).any(axis=0)`. Identical result,
trivial. Return boolean mask + template to reinsert into the full grid. 🟩

---

## D-9 · I/O, data structure and reproducibility (cross-cutting)  🟧

**Current MATLAB.** ~300 `.mat` files (24.6 GB), one per model/variable/lead; metadata
(lat/lon/time/units) implicit in the file name and the order of the arrays.

**Proposal.**
- Migrate to **`xarray` + NetCDF** with explicit coordinates and units (CF-conventions).
  Fields in `(time, lat, lon)` with names and attributes, instead of mute `(nt, ns)` matrices.
- The `(nt, ns)` array consumed by the core functions is obtained as a **view** (stack
  `lat,lon → space`) just before the SVD; remapping to the grid uses the D-8 mask.
- Data **regenerable from source** (download scripts) → the repo does not version data;
  snapshot archived on Zenodo at publication.

**Impact.** Does not change the science; greatly improves readability, robustness and
reproducibility. 🟧

---

## D-10 · Robustness of the model selection method by SST skill  🟥  *(pending direction)*

**Current method (draft, § "SST prediction skill", paras. 234-236).**
1. Working hypothesis: the skill of SST-forced teleconnections depends on the skill of
   the predicted SST itself.
2. By ocean region (trop. Pacific, trop. Atlantic, Mediterranean): point-to-point ACC
   between hindcast SST (ensemble mean) and observed SST.
3. The no. of points with **significant positive ACC** is counted.
4. **Cochran (1977) sample size formula** → minimum no. of significant points to
   consider the sample "representative" (spatial extent threshold).
5. A system is **selected** if it exceeds the threshold in **all three regions** at a given lead.
   → This yields **CMCC, DWD, ECMWF, UKMO, NorCPM** at lead 1.
6. Taylor diagrams (Fig. 2) for the selected systems.

**Robustness problems.**
- **(P1) Use of Cochran outside its domain.** Cochran's formula sizes the *sample*
  for estimating a proportion in random sampling. Grid points are **not
  independent** (strong spatial autocorrelation): the effective "sample size" is much
  smaller than the no. of points, so the Cochran-derived threshold is **biased** and is
  hard to justify to a reviewer.
- **(P2) Spatial multiplicity / field significance.** Counting significant points without
  correcting for multiple testing or spatial correlation **inflates** the apparently
  significant area (classic problem; Livezey & Chen 1983; Wilks 2016). Connects with D-6.
- **(P3) Low temporal degrees of freedom.** n = 24 years (1993-2016); moreover the 8-year
  Butterworth filtering alters the spectrum → the effective DOF for the point-to-point ACC test
  are even lower. The ACC significance test must account for this.
- **(P4) Fragile binary threshold.** Pass/fail on a hard threshold: small changes can
  change which systems get in. Sensitivity analysis is missing.

**Improvement options (to choose/combine).**
- **A — Monte Carlo field significance (recommended).** Replace Cochran with a
  **field significance** test (Livezey & Chen 1983): with **phase-randomised surrogates
  (Ebisuzaki 1997)** — a method you already use for series — the null distribution of the
  *area fraction of significant points* expected by chance under spatial autocorrelation is built;
  a region "passes" if the observed significant area exceeds the 95th percentile of that null.
  Addresses P1, P2 and P3 at once and is consistent with the rest of the methodology.
- **B — FDR control (Wilks 2016).** Apply *false discovery rate* control to the
  point-to-point ACC p-values before counting. Simple, standard, conservative; complements
  or replaces A for the Fig. 1 maps.
- **C — Effective DOF.** Calculate the effective sample size (lag-1 autocorrelation) or use
  the Ebisuzaki test **point-to-point as well** for ACC significance. Addresses P3.
- **D — Sensitivity analysis / continuous selection.** Show that the selected set
  is **stable** against: significance level (0.01/0.05/0.10), area threshold, raw
  vs filtered data, and metric (ACC vs MSSS). Optional: **continuous ranking** by a combined
  skill index across regions confirming the selected cluster. Addresses P4 and strengthens the paper.

**Recommendation.** **A + C** as methodological core (they replace Cochran with a
defensible basis), **B** for the maps, and **D** as supplementary robustness table/figure. It
must be verified that the result (the 5 systems at lead 1) holds; if it changes, that is a
finding in itself.

**Decisions (2026-06-03 / 2026-06-04):**
1. ✅ **Replace Cochran with Monte Carlo field significance (A)** + effective DOF (C);
   FDR (B) on the Fig. 1 maps. → **IMPLEMENTED** (`analysis/sst_skill.py`,
   `core/surrogates.py`).
2. ✅ **Second metric = MSSS with Murphy (1988) decomposition** (2026-06-04). Reason: the
   ACC only sees phase/timing; the Taylor diagrams already show amplitude underestimation in the
   Mediterranean. On standardised anomalies the RMSE is redundant with the ACC (`MSE≈2(1−r)`);
   the MSSS separates phase (`r²`), conditional bias (amplitude) and mean bias. **C-with-option-B design:**
   MSSS as a diagnostic alongside the ACC gate; `msss_gate=True` turns it into a hard gate.
   → **IMPLEMENTED**.
3. ⏳ Location of the sensitivity analysis (D): **decide later** (body vs
   supplementary), on seeing the results.
4. ⏳ *(implementation task, not a decision)* **locate the MATLAB script** that does the
   count + Cochran (likely: `processing_regression_data_MCA/proc_sst_data/` or a skill
   script) to reproduce the exact starting point. **Verify** whether the 5 systems at lead 1
   hold with the new criterion; if they change, it is a finding. (Cochran baselines already in
   `config.yaml`: PAC=304, ATL=281, MED=145, SAHEL=162.)

---

## D-11 · Inclusion protocol for seasonal systems  🟩  *(CLOSED: pool, period and 2 decisions resolved)*

**Problem.** The draft presents the analysed systems as given ("we use CMCC, DWD, …"),
which exposes the paper to the reviewer question *"why these systems and not others?"* and to the
risk of *cherry-picking*. Moreover, several centres offer **multiple system versions** in
CDS, and a different system number **does not imply merely "more recent"**: often the
underlying ocean-atmosphere model, the resolution, the DA or the ensemble size changes.

**Decision (2026-06-04).** Make the inclusion **explicit, pre-specified and reproducible**,
separating two layers that were previously mixed:

1. **Eligibility (candidate pool) — objective criteria, blind to results.** A system
   enters if and only if: (a) it offers the **core** variables (`requires_variables_core`: SST,
   precip, mslp, u, v) at monthly resolution — **specific humidity is optional**: if missing,
   the system enters and only its moisture diagnostics are omitted; (b) its reforecast **covers
   1993–2016**; (c) it has an **ensemble**; (d) it is in C3S/CDS (+ **NorCPM1**, an external research
   system). The **whole** CDS catalogue is screened, not a preselected list.
2. **Skill screening (output) — the D-10 gate.** The only results-based filter,
   legitimate because it derives from an **a priori physical hypothesis** (teleconnection fidelity
   requires SST fidelity), applied uniformly with field significance + MSSS.

**Version policy.** **Two versions per centre: one primary operational + one for
sensitivity** (dated CDS snapshot; attributes in Tables 1–2). The **centre is the unit of
independence**: the count and any aggregation are **per centre, not per version** (versions
of the same centre share code/biases → they are not independent members; treating them
with equal weight would be pseudo-replication, Knutti et al. 2017). The 2nd version feeds the
**per-version sensitivity analysis** (does the centre's conclusion change between its versions?).

**Anti-cherry-picking.** (i) Eligibility criteria fixed **before** looking at teleconnections;
(ii) the SST skill step is applied to the **whole pool** (Figs 1–2 with all of them); (iii) the
**teleconnection skill of the full pool is reported** (including those not passing the gate), so that the
effect of the screening is visible and checkable, not assumed.

**Reproducibility artefacts.** **PRISMA**-type flow diagram (N in CDS → −no variables
→ −no coverage → pool → gate → analysed, each exclusion with its reason) in the supplement; dated CDS
snapshot; Tables 1–2 with attributes of each system. In `config.yaml`: `forecast.pool`,
`forecast.excluded` (with reason), `forecast.snapshot_date`, `forecast.selected` (output of D-10).

**Resolution (CDS snapshot 2026-06-04).** Pool in `config.yaml` (`forecast.pool`): **9 centres**,
primary + sensitivity per centre (16 C3S systems) + external **NorCPM1**. Changes relative to the
draft, both by objective criterion:
- **NCEP (CFSv2) enters with an annotated gap:** it does not offer `specific_humidity` on pressure levels
  → it takes part in SST skill, MCA and circulation; its moisture diagnostics are omitted (moisture
  transport, q regressions). No 2nd version (system 2 only).
- **BOM (ACCESS-S2) enters:** a **new** centre not present in the draft, eligible. No 2nd version.
- Primaries: ecmwf 51, **ukmo 605**, meteo_france 9, dwd 22, cmcc 4, jma 4, **eccc (4+5)**, ncep 2, bom 2.
- Sensitivity: ecmwf 5, ukmo 604, meteo_france 8, dwd 21, cmcc 35, jma 3.

**Corrections after verifying the system descriptions (C3S reforecast doc, 2026-06-04):**
- **UKMO:** the operational one in force at the snapshot is **605 (GloSea6-GC5.1**, operational since Mar-2026),
  not 604 (GC3.2, until Feb-2026) → primary 605, sensitivity 604 ("operational at the snapshot" rule).
- **ECCC — CLOSED (2026-06-05):** each CanSIPS is **two combined components**, not two versions.
  **Primary = CanSIPSv3** (CanESM5.1 + GEM5.2-NEMO = `system` 4+5); **sensitivity = CanSIPSv2**
  (CanCM4i + GEM-NEMO = `system` 2+3). CanSIPSv2 **enters by eligibility, not by judgement**: the browser
  verified in the CDS snapshot (2026-06-05) that `system` 2 and 3 are **active** (no retired mark),
  cover **1993–2016**, and expose **all core variables** (SST/precip/mslp on single; u/v/q at
  200 and 850 hPa on pressure). Consistent with treating 4+5 as a single version. Thus ECCC has its sensitivity
  twin like the rest of the centres, without applying any post-hoc criterion.
- **NCEP:** the *dedicated* CFSv2 reforecast is **1993–2010**; **2011–2016 are reused real-time
  forecasts** as pseudo-hindcast → caveat annotated (in addition to the moisture gap).
- Hindcast labels/ensembles corrected (CMCC 4 = SPS4/CMCC-CM3, JMA 4 = CPS4, Météo 9 = 31
  members, etc.). UKMO without January-1993 in CDS (issue G4).

**Study period — CONFIRMED 1993–2016 (reforecast, not forecast).** The common reforecast is
**capped at 2016** by ecmwf, ukmo, cmcc35 and ncep (the others reach 2020–2024, but the common one does not
go past 2016 without sacrificing ECMWF/UKMO). Common start 1993 (only ECMWF reaches 1981). Real-time
forecast years (post-2016) are **not included**: a different product, different ensemble/config →
regime change. The low no. of years (24) is mitigated with the **effective DOF** (D-10), not by forcing
heterogeneous years.

**Download.** `product_type: monthly_mean` (**all members**, dim `number`). Corrected on
2026-06-05: although the CDS form offers `ensemble_mean`, that product (MARS `type=em`)
returns `MarsNoDataError` for the seasonal-monthly datasets; only `monthly_mean` brings data
(verified with a matrix of minimal requests on system 5/51, variables tp/sst/t2m). The
**ensemble mean** used by the paper/MCA is calculated by averaging over `number` in preprocessing
(D-9); the spread also becomes available. Cost: the raw volume grows ~25× (e.g. SEAS5.1 = 25
members), absorbed by the external disk. Served grid = 1°×1° (matches the analysis grid).
`data_format: netcdf` with a **validation gate** (netcdf4 is Experimental in CDS → validate that a
file decodes all dimensions properly before the bulk download; fallback to grib+cfgrib).

**NCEP — CLOSED (2026-06-05): 1993–2016 is kept with a caveat.** Restricting NCEP to 1993–2010 would
give it a different sample from the rest and would confound *skill* with *period*; the common range is
kept with the pseudo-hindcast caveat (2011–2016) documented in `config.yaml` and here.

**ECCC — CLOSED (2026-06-05): CanSIPSv2 enters as sensitivity** (verified eligible in the
snapshot; see ECCC note above). With this, **the two D-11 decisions are resolved** and the
pool is closed: 9 centres, all with primary + sensitivity except NCEP and BOM (a single system).

**Non-blocking loose end.** Location of the per-version sensitivity analysis (together with that of D-10; body
vs supplementary material).

---

## D-12 · Objective comparison of teleconnections + projection convention (option A)  🟥  *(APPROVED 2026-06-15)*

**Current method (draft).** The model-vs-obs comparison of the teleconnection is done through
**difference maps** (obs − model) with significance (MC / t-test, see D-2/D-3), without a rankable
**pattern fidelity scalar** (there is no pattern-correlation, congruence or
Taylor on the MCA patterns). The scalars it does calculate are **SCF** and **rUV** (= `corr(U,V)`,
coupling strength) of the own MCA, and in another branch rainfall skill **ACC/RMSE**. The
projection convention is **mixed**: the **SST/precip** footprint is calculated by imposing the observed
EC `U_obs` on the model fields (`A2_proc_regression_dif_MCA.m`, l. 96/132), whereas
the **circulation mechanisms** use the **own** EC `U_sist` (tree
`Us_sst_pcp_heter_regression/`, l. ~102). The metrics are calculated only on the **ensemble mean**
and **without CIs** on SCF/rUV/pattern.

**Problems.**
- **(P1) Mixed convention = two different questions mixed up.** Imposing `U_obs` measures the *forced
  response synchronised with the observation* (includes timing skill); using `U_sist` measures the
  *intrinsic mechanism* of the model's own mode. The draft applies the former to SST/precip and the
  latter to circulation → the same thing is not measured in each field. The `U_obs` imposed on model
  SST/precip is, in fact, a "forced-response axis" choice **slipped** into an analysis that in
  circulation is "process axis". The author confirms that **it was an unintended error**; the intention
  was always the process route (`U_sist`), as in the mechanisms.
- **(P2) No pattern fidelity scalar** → the comparison of patterns remains **visual**, neither
  rankable nor with uncertainty.
- **(P3) The fidelity↔predictability bridge promised by the title does not exist**: MCA and skill live in
  separate branches, with no figure/number joining them.
- **(P4) No uncertainty on the scalars** and ensemble mean only (inflated pattern
  correlations; no distribution across members).

**Decision (2026-06-15).**
1. **Unified option A.** The **whole** teleconnection block (SST footprint, precip footprint,
   and circulation mechanisms) is calculated with the **own** expansion coefficient of each case:
   `U_obs` on observational/ERA5 variables, `U_sist` on the system's own variables.
   The `U_obs` imposed on model fields is **removed** (divergence corrected relative to the
   draft). Reason: it cleanly separates **process** (teleconnection fidelity) from **timing**
   (skill), which are the two axes of the paper. Valid even for hindcasts; moreover, since the SST
   screening (D-10) already selects systems with `U_sist ≈ U_obs`, in SST both conventions almost coincide
   (the difference shows in precip and circulation). The sign ambiguity of `U_sist` is resolved
   with the deterministic convention of **D-5**.
2. **Four objective metrics** (calculated per cell `(cuenca, lead)`; see cube in D-13):
   - **(M1) Pattern fidelity** — **congruence coefficient** (robust to sign) as primary
     + **centred pattern correlation** as secondary, between `Rg_obs(U_obs)` and `Rg_modelo(U_sist)`
     for each field, over **domains fixed a priori** (results-blind). **Beacon** for the
     scatter/map = **precip footprint** (the rainfall teleconnection); the circulation fields
     (u/v/q/mslp) are a **mechanism diagnostic**, they do not enter the single scalar.
   - **(M2) Coupling strength** — `rUV = corr(U_sist, V_sist)` (own MCA) + **SCF**, against
     the obs values.
   - **(M3) Fidelity↔skill bridge** — **scatter** of M1 (precip fidelity) vs JAS rainfall
     **ACC** (D-10), **central result** of the paper; feeds the predictability figure (D-13).
   - **(M4) Uncertainty** — **bootstrap over years and over members** → CIs on each scalar;
     report **ensemble mean vs distribution across members**; in the statistics, **centre**
     (D-11) and **lead** (D-13) are **non-independent** (no naive pooling).

**Domains and weighting of the metrics (2026-06-15).** Over which region each metric is calculated:
- **SST footprint** → box of the **predictor basin** (PAC/ATL/MED, those of the MCA) + global SST
  as a diagnostic of spurious remote loadings.
- **Precip footprint (M1 beacon)** → **SAHEL** box (land only, GPCC), hard box.
- **Mechanism / circulation** → the dynamical "bridge" **does not live in an obvious box and differs by
  basin** (as do the variables): **pre-registered sectors** along the physical source→Sahel pathway
  (PAC = pan-tropical for χ200/Walker; ATL = trop. Atlantic+W. Africa; MED = Med–Sahara–Sahel; in
  `config.yaml: teleconnection_metrics.mechanism_sectors`). The pattern metric is **congruence/
  pattern-corr weighted by `|Rg_obs|`** (measured where the **observed** dynamics acts → results-
  blind and with no adjustable box edge, avoids far-field dilution), with **area weight
  `cos(lat)`** and land/sea mask. **Sensitivity:** **observed field significance** mask
  (option ii). This avoids edge cherry-picking and is consistent with M1 (fidelity is assessed
  where the teleconnection exists, not where a box was placed).

**Impact.** 🟥 Defines the figures and quantitative numbers of part 2; corrects a
draft convention (P1).

---

## D-13 · Design of the teleconnection analysis: per-basin + lead cube + synthesis figure  🟥  *(APPROVED 2026-06-15)*

**Current method (draft).** The SST screening requires a system to pass **all three basins**
(PAC, ATL, MED) at a given lead (global AND) → ~5 systems result; the teleconnection analysis is
restricted to that subset and focuses on **lead 1** (although skill is calculated at leads 1–4).

**Problems.**
- **(P1) The global AND conditions the sample on the result itself.** The central thesis is
  "fidelity → skill" (M3); filtering first by "passes the 3 basins" **restricts the range of the
  predictor** (range restriction) → it **attenuates/biases** precisely that relationship, and turns a
  **testable hypothesis** into an **imposed filter** (begging the question).
- **(P2) It conflates three physically distinct teleconnections** (ENSO-Sahel, Atl-Sahel, Med-Sahel): a
  system good in MED and bad in PAC is discarded entirely.
- **(P3) It kills the sample size** precisely for the objective statistics of part 2 (CIs, ranking).
- **(P4) Focusing on lead 1** wastes the predictability axis.

**Decision (2026-06-15).**
1. **Per-basin screening, not global AND.** To analyse the teleconnection of basin *b* at a lead
   it is only required that the system pass the gate of *b* at that lead (minimal gate: that the SST mode
   to respond to exists). Three parallel analyses per basin.
2. **Broad set for the scatter.** The central result M3 is reported on the broadest
   defensible set (all, or all passing the per-basin gate), for an honest test without
   range restriction. **Centre = unit of independence** (D-11) in the statistics.
3. **Lead axis = 1, 2, 3 with FULL JAS** (revised 2026-06-16; formerly "1–4"). The analysis is a
   **cube `sistemas × cuencas × leads`**; each cell carries an **own MCA** (→ fidelity M1/M2) and a
   JAS rainfall **ACC** (→ skill). The **screening gate is per `(cuenca, lead)`**. The **lead is
   non-independent** (autocorrelated within a system) → treat it as such (scatter by lead, or
   modelled lead; never pooling `sistema×lead` as independent points). Physical interpretation:
   **short lead = initialised SST memory** (persistence); **long lead = teleconnection generated
   by the model dynamics** (more demanding test) → the **co-decay of fidelity/skill with
   lead, per basin**, is the mechanistic argument of the paper.
   - **Why 1–3 and not 1–4 (verified against CDS, 2026-06-16):** C3S only offers `leadtime_month`
     1–6 (=lag 0–5; 7 returns **400 Bad Request**, not `MarsNoDataError`). With `fM1 = mes de init`
     (valid month = `start + fM − 1`), **full JAS (Jul-Aug-Sep) only forms for Apr/May/Jun
     starts** (leads 3/2/1); the **March start (lead 4) does not reach September** (it would need
     fM7). Re-downloading does not solve it (fM7 does not exist in C3S). **Full-JAS leads 1–3** are chosen (fair
     and consistent across all systems) over an incomplete/biased lead-4. The March start
     (already downloaded) remains as a possible "JA at lead 4" sensitivity.
   - **NorCPM1** has 7 steps (lag 0–6); it is **aligned to C3S by keeping lag 0–5**, with JAS
     extraction by **verified valid month** (its calendar is `months since 1900`). Its lag 6 is discarded.
4. **Synthesis figure "predictability map" (`cuenca × sistema × lead`) — OPEN.** To be decided on
   seeing results. Candidates (avoid **literal 3D**, frowned upon in review): **(a) trajectories in
   the fidelity–skill plane** (each system a polyline over the leads; narrative beacon);
   **(b) heatmap with bivariate colormap** (2D colour = skill × fidelity; exhaustive summary);
   **(c) radial footprints** per system. Guardrails: common colour scale across basins, row order
   by centre, significance stippling (bootstrap, M4).

**Impact.** 🟥 Changes which systems enter and on which sample the central claims are made;
multiplies the analysis by the lead axis.

---

## D-15 · Reference observational datasets (SST and precip)  🟧  *(APPROVED 2026-06-15)*

**Context.** Choice of the observational "truth" for the MCA, the SST screening (ACC) and the
rainfall verification. **Convergence with MATLAB is not required**; the choice is by merit for this
study (period 1993–2016, trop. Pacific/Atlantic/Mediterranean basins, Sahel rainfall).

**Decision.**
- **SST → OISST v2.1 (primary).** 0.25°, satellite: better resolution for the **Mediterranean**
  (small basin/complex coast, where 1° HadISST or 2° ERSST lose detail); 1993–2016 is fully
  satellite era. **Optional/deferred SST twin** (HadISST or ERSSTv5) for observational uncertainty.
- **Precip → GPCC Full Data Reconstruction (primary).** **Pure gauge** → an **independent**
  arbiter of skill (CHIRPS mixes IR satellite + stations, it is blended) and standard in the
  Sahel literature; at 1°/monthly/interannual the high resolution of CHIRPS (0.05°) is lost on
  regridding.
- **Robustness twins — OPTIONAL and at the same level for both variables** (observational
  uncertainty; decided on seeing results, they do not enter the default pipeline):
  **ERSSTv5/HadISST** for SST and **CHIRPS** for precip. CHIRPS tackles the real caveat of **decreasing
  rain-gauge density** in the Sahel (covers 1981–present, 50°S–50°N → all of 1993–2016): if
  the result holds with a product of a different nature, that is powerful robustness. In
  `config.yaml: observations.*.robustness_optional`.

**Impact.** 🟧 Improves robustness/independence of the arbiter; does not change the method.

---

## D-16 · Preprocessing (D-9) and analysis conventions  🟥  *(APPROVED 2026-06-16)*

**Context.** How to go from raw data (C3S, ERA5, NorCPM1, OISST, GPCC) to analysable fields,
and which anomaly/detrend/standardisation conventions the analysis uses. Decided in
discussion 2026-06-16 (independent of what was done in MATLAB where appropriate).

**Architecture: source adapters → common model → uniform pipeline → NEUTRAL `processed`.**
All heterogeneity (names, lon 0–360→−180..180, calendar, units, orientation, GPCC decade
concat, NorCPM GRIB) lives in **per-source adapters**; from there on, **a single
pipeline** is applied equally to all. The `processed` files are **neutral**: ensemble mean, JAS,
drift-corrected anomalies, physical units, masking, 1° (+ spread). The **detrend and the
precip standardisation are ANALYSIS LAYER transformations**, they are not baked to disk.

**Pipeline per field:** ensemble mean (over `number` C3S / `ensemble0` NorCPM, +spread) →
**JAS extraction by valid month**, leads 1–3 (D-13) → (derive χ/ψ/flux if applicable) → **anomaly
vs OWN climatology `(start, lead, punto)`** (corrects hindcast drift) → regrid to **1°**
(conservative precip, bilinear rest, masked) → *(analysis layer: detrend, standardisation)*.

**Decisions.**
1. **Anomalies (1a/1b).** Each model vs its own climatology `(start, lead)` (drift); obs vs
   theirs. **Common baseline 1993–2016** (C3S availability; ERA5/OISST/GPCC matched by *match*).
   **Full period** in MCA and ACC (no leave-one-year-out, for simplicity).
2. **Detrend (6b).** **Linear, per point, 1993–2016**, applied to **obs and to ALL systems,
   each by its own trend**, and to **ALL variables** (SST, precip, circulation,
   derived) → the whole study lives in the **interannual band** (consistent with the title;
   prevents the leading MCA mode from being the coincident trend over 24 years). **NO** Butterworth (the
   8-year high-pass is fragile over 24 years; D-7 remains implemented but is not used in the study).
   It is a **global analysis switch** (`detrend on/off`): **primary = on**; **supplementary =
   FULL study with detrend off** (MCA, homogeneous/heterogeneous, mechanism, fidelity, scatter,
   ACC and figures) → quantifies the contribution of the trend and tests robustness.
3. **Standardisation (6a/6c).** Only **precip** is standardised (**z-score per point**), as the
   MCA predictand (→ hybrid matrix: SST in covariance, precip in correlation; uniform weight over
   the Sahel). The rest are **not**. The **expansion coefficients** are standardised (unit variance).
   **Regression maps = regress the EC on the field AS it entered**: precip → standardised
   (std/std), SST/circulation → physical (**unit/std**). The **per-point precip std is kept**
   to reconstruct the physical footprint (mm·month⁻¹/std) as an **amplitude diagnostic** (supplement).
4. **Regrid.** Common **1°** grid (360×180, lon −180..180). Conservative for precip; bilinear for
   SST/winds/mslp/q; **masked** regrid on SST/precip (do not contaminate coasts).
5. **Derived fields (windspharm).** χ/ψ/divergent wind on the **global** 1° grid (spherical harmonics);
   being **linear they commute** with the detrend. **Moisture flux `q·u` is nonlinear** → it is calculated
   on seasonal means and then goes through anomaly→detrend like any other field.
6. **Units.** SST→°C, precip→mm/month (C3S `tprate` [m/s] requires conversion), wind m/s, q kg/kg.
   (Anomalies make units almost irrelevant for the MCA; they are fixed for the maps.)
7. **Persistence.** `interim` (SSD): JAS seasonal ensemble means + spread. `processed`
   (SSD): drift-corrected physical anomalies + spread. **Per-member only for the key
   indices** (basin SST, Sahel precip) for reliability (M4). NorCPM1 aligned to lag 0–5 (D-13).
8. **Orchestration.** Start with a config-driven, resumable **`scripts/03_preprocess.py`**
   (skip-existing), in the style of the download ones; Snakemake optional if the DAG grows.

**Impact.** 🟥 Defines all numerical inputs of the analysis (modes, maps, skill) and a
full supplement without detrend.

---

## D-17 — TWO-SIGNATURE mechanism (large scale + local) and attribution to moisture (2026-06-19)

Extends Step B of D-12. Each teleconnection is diagnosed with **two circulation signatures that
the seasonal SST-Sahel literature supports** — **with no hierarchy** between them. The language of
"independent secondary variable" is NOT used: the signatures are what they are **out of fidelity to the
documented physics of each teleconnection**, not out of a statistical orthogonality argument.

1. **The two signatures.** *Large scale* (`mechanism_sectors`) = the **conduit** communicating the SST
   towards the Sahel. *Local* (`mechanism_sectors_local`) = the **response over the Sahel/West
   Africa**. Names: **"large scale" / "local"** (in MED both are almost local — its trans-Saharan
   corridor reaches the Sahel —; a note is made in the text, but the conduit↔response distinction
   is kept).

2. **Variables = the mechanism TYPE** (principle resolving the ATL↔MED symmetry):
   - **PAC = dynamic** (Walker → subsidence): χ₂₀₀ (large scale) / **conv850 = −∇·v₈₅₀** (local,
     mass convergence). **No q**, and rightly so (the ENSO→Sahel pathway is subsidence, not moisture).
   - **ATL = moist** (transport): uvq₈₅₀ / **mfc850 = −∇·(q·v)₈₅₀** (moisture convergence).
   - **MED = moist** (Rowell 2003): uvq₈₅₀ / **mfc850**. Same pair as ATL → **q in the two
     moist basins, never in PAC**.
   - conv850/mfc850 are calculated by **finite differences** (spherical divergence), NOT with
     `windspharm`: at 850 hPa the level falls **below ground** over the Saharan massifs (Aïr, Tibesti,
     Ahaggar) within the sector → global inversion by harmonics is not viable; the local operator
     is also robust to NaN. (χ₂₀₀ does use windspharm: 200 hPa is never below ground.)
   - **MSLP discarded for ATL local**: it saturated (~0.9 in all systems, smooth large-amplitude
     field = Saharan low) → "easy" fidelity, uninformative.

   > **⚠️ CORRECTION (2026-06-22).** The **local** signature was **unified to `mfc850 = −∇·(qv)₈₅₀`**
   > (own moisture flux, D-18) **in the THREE basins**, PAC included (not `conv850 = −∇·v₈₅₀`
   > as the bullet above says). Reason: endpoint **comparable** across basins and **relevant for
   > rainfall** (P−E ~ moisture convergence). **PAC PASSES it** (local median ≈ +0.33; the mean state
   > bias does not knock it down) → the teleconnection is also reproduced at the local moist endpoint; the
   > **dynamic** character of PAC lives in its **large scale** (χ₂₀₀ Walker, no q). `conv850 = −∇·v₈₅₀`
   > (mass, no q) remains as **supplementary robustness**. Implemented in
   > `config.yaml: mechanism_sectors_local` (all three = `mfc850`); feeds the numbers of D-18/D-23.

3. **Domains (box `[lon_min,lon_max,lat_min,lat_max]`).**
   - Large scale: PAC `[-180,180,-30,30]`; **ATL `[-40,30,-10,30]`** (west 60W→40W: the Atlantic
     equatorial mode belongs to the EASTERN Atl; 60W brought in the Caribbean = noise); **MED `[-10,35,12,40]`**
     (Rowell 2003 / Gaetani et al. 2011 corridor; **no Gulf of Guinea**, which is ATL territory).
   - **IN RESERVE**: old MED box `[-20,45,5,47]` (contaminated by the Gulf of Guinea). Reported
     as **sensitivity** if a reviewer asks — the MED null is **robust to the domain**.
   - Local: PAC/ATL `[-20,30,0,30]` (WAM monsoon domain); MED `[-10,25,12,25]` (north-central
     Sahel + Saharan margin, where the moisture exported from the Med converges). The |Rg_obs|
     weighting self-localises each basin where it has signal.

4. **Combined metric = MEAN** (headline), minimum/large/local to the supplementary. *The
   mean-vs-minimum debate was decided with the bootstrap, not a priori.* The minimum (conjunction "both signatures")
   seemed more honest on paper, but the **combined bootstrap** (point 5) rules it out: the
   minimum is knocked down by whichever signature drops in each replicate, and the **local signature (convergence) is a
   small-scale residual intrinsically noisy at n=24** → the minimum penalises **estimation noise**,
   not model failure (PAC only **5/54** robust under minimum). The **mean** is anchored by the
   robust large scale and gives the defensible result (PAC **51/54**). Nuance for the text: the robustness
   of the mean in PAC is sustained by the large scale; local convergence is weak/noisy (own panel
   + toggle). Point estimate (median): mean PAC +0.68 ≫ ATL +0.18 > MED −0.06.

5. **Year bootstrap with SHARED resampling** (`bootstrap_mechanism_combined` + `scripts/14_`,
   n=300): per replicate it resamples the years ONCE and calculates both signatures on the same U → mean and
   minimum with their **own** CI (not a proxy "some signature crosses 0"). Robust cells (CI does not cross 0):

   | | large scale | local | **mean** | minimum |
   |---|---|---|---|---|
   | PAC | 51/54 | 9/54 | **51/54** | 5/54 |
   | ATL | 0/51 | 0/51 | **0/51** | 0/51 |
   | MED | 0/51 | 0/51 | **0/51** | 0/51 |

   The ATL/MED domain changes **do not rescue** the null (robust). In F6, the robust cells of
   the headline metric are **highlighted with a border** (`--ic-mark border`).

   > **⚠️ CORRECTION (2026-06-24).** This table and the medians line of point 4 (PAC +0.68 ≫
   > ATL +0.18 > MED −0.06) are **PRE-fix of the moisture flux** (D-18 bug, fixed 06-22; this
   > ADR is from 06-19). The mean-vs-minimum reasoning **remains valid**, but the **ATL/MED** numbers
   > **change**: with the corrected flux, **MED is NO longer null** — median **+0.27** and **11/45 robust**
   > (full signal), concentrated in 4 European centres (DWD/ECMWF/CMCC/UKMO); and it **strengthens in
   > detrend** (median **+0.43, 13/45**, n-boot=300, regenerated 06-24) → it is **interannual signal**, not
   > trend. ATL rises in median (+0.38 full / +0.49 detrend) but **0/45 robust** in both (the
   > genuine failure). PAC intact (45/45). Current table and narrative in **D-18** (impact correction)
   > and **D-23**; the central contrast becomes **ATL (real failure) vs PAC/MED (reproduced, MED in the
   > skilful systems)**.

6. **Dynamics vs moisture attribution toggle** (`scripts/13_toggle_moisture.py`, supplementary):
   for ATL and MED, over the large-scale box, congruence of **uvq₈₅₀ (flux, with q)** vs
   **uv₈₅₀ (wind, no q)**. Clear-cut result — **the wind is reproduced and moisture breaks the
   teleconnection**: ATL wind +0.66 → flux+q +0.28 (Δq +0.38); MED wind +0.48 → flux+q −0.20
   (Δq +0.68, q inverts the sign). Confirms the MSLP/balance skill: **dynamics has skill;
   thermodynamics (moisture) is the failing link** in the two moist basins.

   > **⚠️ CORRECTION (2026-06-26).** These toggle numbers are **PRE-fix of the flux (D-18)** and the
   > verdict **is INVERTED** with the full-field flux. Current toggle (`toggle_moisture.csv`,
   > post-fix 06-22): **ATL wind +0.58 → flux+q +0.60 (Δq −0.01); MED wind +0.48 → flux+q +0.32
   > (Δq +0.16, does NOT invert the sign).** Adding moisture NO longer **breaks** the teleconnection — the "q
   > inverts the sign" was an **artefact of the `u'q'` bug** (it underestimated the moist flux); with the full
   > field the congruence of the moist flux recovers to ≈ that of the wind. The failure is **DYNAMIC, not
   > thermodynamic**: the decomposition of the mean state bias (D-23) shows that the **mean wind term
   > δV̄ dominates** (ATL −0.72 vs thermo +0.05; MED −0.66 vs −0.26). **Pending: regenerate
   > `toggle_moisture_detrend.csv` (06-19) and the toggle figure S4, both pre-fix.**

7. **Figures.** New **coherence scatter** (large scale vs local, `scripts/12_`): PAC closes
   both signatures; ATL/MED weak/fail with the same pair of diagnostics. F6/F7 (`scripts/10_,09_`)
   move to the **combined metric** (flag `--metric {combined,min,large,local}`; headline = `min`).
   Toggle (`scripts/13_`) = attribution supplementary.

**Table of regions (for the manuscript):**

| Basin | MCA (SST) | Large scale (var · domain) | Local (var · domain) | Type |
|---|---|---|---|---|
| **PAC** | `[-170,-80,-10,5]` | χ₂₀₀ · `[-180,180,-30,30]` | −∇·(qv)₈₅₀ · `[-20,30,0,30]` † | dynamic |
| **ATL** | `[-30,10,-20,5]` | uvq₈₅₀ · `[-40,30,-10,30]` | −∇·(qv)₈₅₀ · `[-20,30,0,30]` | moist |
| **MED** | `[-5,37,30,46]` | uvq₈₅₀ · `[-10,35,12,40]` | −∇·(qv)₈₅₀ · `[-10,25,12,25]` | moist |

(† local unified to `mfc850 = −∇·(qv)₈₅₀` on 2026-06-22; mass `−∇·v₈₅₀` = supplementary robustness.
+ SAHEL precip beacon `[-15,15,10,18]`, common.) Defence refs: **Suárez-Moreno et al. 2018**
(umbrella, three teleconnections + non-stationarity); **Rowell 2003 / Gaetani et al. 2011** (MED);
**Mohino et al. 2011** (PAC); **Losada et al. 2010 / Rodríguez-Fonseca et al. 2011** (ATL).

**Impact.** 🟥 Closes the dynamical side of M1 with a principled scheme and a direct physical
attribution of the predictability failure to moisture.

---

## D-18 — Nonlinear moisture flux bug (correction 2026-06-22)  🟥

**Before (bug).** The moisture flux was built by `mechanism.build_field` as a **product of
anomalies** `u'·q'`. But the flux is **nonlinear**: `(uq)' ≈ ū·q' + q̄·u' + u'q'`. The product of
anomalies retains **only the 2nd-order eddy term** `u'q'` and discards the two mean
state terms (`ū·q'`, `q̄·u'`), which are the dominant ones → it **systematically underestimates the
moisture teleconnection** of the moist basins (ATL/MED), precisely where the argument is at stake.

**After (corrected).** `scripts/03b_moisture_flux.py` calculates `q·u` and `q·v` on the **FULL
field** (JAS mean, ensemble mean in forecasts) and **then** takes the drift-corrected
anomaly + regrid. It persists `processed/<ds>/<tag>_{qu,qv}_850_lead{L}.nc` (and ERA5), which
`mechanism` loads for `uvq850` and `mfc850`. It is the correct endpoint for the moisture budget
(P−E ~ moisture convergence).

**Impact.** 🟥 Recalculates all moisture signatures (large-scale uvq₈₅₀ and local mfc₈₅₀) of ATL/MED
and PAC-local, and hence the attribution toggle (D-17 pt6) and the mean state bias (D-23).
**The effect was GREATER than estimated when fixing it: it changes the MED verdict** (the previous note "the
qualitative conclusion does not change" was incorrect). With the full flux (full signal, post-fix
06-22) the combined congruence of MED goes from median **−0.06 → +0.27** and from **0 → 11/45 robustly
positive cells**, concentrated in **4 European centres** (DWD, ECMWF, CMCC, UKMO) at leads 1–3;
ATL rises in median (**+0.18 → +0.38**) but **remains 0/45 robust** (wide CIs, non-stationary observed
AEM, D-16); PAC stable (+0.68→+0.60, 45/45). **Confirmed in the detrend branch** (regenerated
2026-06-24, n-boot=300): MED **improves** detrended (median **+0.43, 13/45** robust, core
CMCC/DWD/ECMWF) → **genuine interannual** reproduction, not aliased by trend; PAC identical; ATL
null. **Corrected verdict:** PAC robust in all; **MED reproduced by the skilful systems
(interannual signal)**; **ATL = the genuine failure**. Detected while doing the D-19 gate test (2026-06-24).

---

## D-20 — Combination of the ECCC/CanSIPS components (D-11, 2026-06-22)  🟧

**Context.** CanSIPS is by design the **combination of 2 models**; the CDS exposes them as separate
systems (`eccc_s4`+`eccc_s5` = CanSIPSv3; `eccc_s2`+`eccc_s3` = CanSIPSv2). The **operational
product is their blend**, not each component separately → analysing them singly would be unrealistic and
would also pseudo-replicate ECCC (two "systems" from the same centre).

**Decision (implemented, `scripts/03c_eccc_combine.py`).** Build the combined system:
- **Linear fields** (processed anomalies: sst, tp, msl, u/v 200/850, q850) = **mean of the 2
  components** (the anomaly of the mean = mean of anomalies).
- **Moisture flux qu/qv** (nonlinear, D-18) = flux of the **COMBINED full field**
  (`q̄_comb·ū_comb`), recomputed from raw (mean of the ensemble means of the 2
  components) and then anomaly+regrid — **not** the mean of the per-component fluxes.
- **Per-member indices (M4)** = concatenation of the members of the 2 components.

The loose components remain **excluded from the main cube** (`analysis_exclude`) → reserved for the
supplementary. **Main cube = 16 systems** with ECCC represented by CanSIPSv3 (primary) /
CanSIPSv2 (sensitivity), consistent with the D-11 version policy.

**Impact.** 🟧 Brings ECCC into the cube as a real operational product; no effect on the rest
of the centres.

---

## D-21 — Moisture budget decomposition of local fidelity (3 terms)  🟧

**Motivation.** The **local** signature of the moist basins is `mfc850 = −∇·(qV)′`. Knowing *which term*
sustains or breaks that fidelity (moisture, wind, transients?) strengthens the attribution of the
failure. Decomposition of **Held & Soden 2006 / Seager 2010**:

> `−∇·(qV)′ = −∇·(V̄·δq)` [**thermodynamic**] `− ∇·(q̄·δV)` [**dynamic**] `− ∇·(δV·δq)` [**transient/eddy**]

**Implementation.** It requires the **climatological mean state** `V̄=(ū,v̄)` and `q̄`, which the preprocessing
**did not persist** (anomalies only) → `scripts/03d_mean_state.py` calculates them (full JAS field → ensemble
mean in forecasts → baseline climatology → regrid 1°; combined ECCC = mean of components;
only systems with q850, NCEP out of the budget). The figure `scripts/22_moisture_budget.py` regresses each
term on `U(modo 1)` and measures obs↔system congruence by basin/system → **4 panels** (total + 3
terms). PAC is included (its local signature is also mfc₈₅₀).

**Impact.** 🟧 Attribution diagnostic (complements the uvq↔uv toggle of D-17 pt6); **supplementary**.

---

## D-22 — Common visual language of the synthesis figures (F4/F6/F7/F8)  🟩

**Decision (style, consolidated 2026-06-18 → 2026-06-24).** A **single visual grammar** across all
the scalar synthesis figures, so that they read across without rereading the legend:

- **Marker = basin:** PAC `o`, ATL `s`, MED `^` (`BMK`).
- **Size = lead** (global convention **larger = shorter lag**): `LSZ = {1:130, 2:80, 3:45}` in
  F7/F8; `{1:85, 2:45, 3:22}` in the Taylor F4.
- **Filled vs hollow = robustness:** **filled with grey edge** (`edgecolor "0.25"`, lw 0.8) = robust
  (mechanism IC95 ∌ 0 / passes the ACC gate); **hollow** (`facecolor none`, edge = basin colour,
  lw ~2) = not robust / does not pass.
- **95% CI bars** = thin segments (`alpha ~0.22`, colour = basin); in F8 propagated to residual
  space.
- **Mechanism colour = `Spectral_r`** (diverging WITHOUT white: ATL/MED ≈0 do not "fade");
  fingerprint numbers in black. Gate by **border/hatching** (`hatch.linewidth 0.35`).

**Impact.** 🟩 Coherence/readability; no scientific effect.

---

## D-23 — F8 (supporting): mean state bias degrades the teleconnection beyond SST skill  🟥

**Thesis.** The obvious chain is `ACC_SST → fidelidad`. The supporting question: does the **mean state
bias** provide **additional** explanatory power after controlling for SST skill? It is the piece that
**explains the "skill ≠ fidelity"** (especially MED: passes the ACC gate but fails the mechanism) and the
counterpart of D-19 (why the gate is not tightened on amplitude).

**Method (`scripts/24_meanstate_bias.py` → `25_meanstate_bias_map.py`).** Per system×basin×lead
(1–3): area-weighted bias (RMSE vs ERA5) of `q̄₈₅₀`, `|V̄₈₅₀|` and **`mfc_clim = −∇·(q̄V̄)`** over the
**local** box of the basin; it is crossed with ACC_SST, mechanism fidelity (combined) and footprint fidelity
(`m1_structure`), with their bootstrap CIs and the robustness flag. **Added-variable plot** (partial
regression) per basin: `x` = residual of the bias after regressing ACC, `y` = residual of the fidelity after
regressing ACC → the slope/partial `r` = contribution of the bias **controlling** for SST skill.

**Result.** The **climatological convergence of the moisture flux (mfc)** is the star variable;
`q̄` and `|V̄|` are weaker → supplementary. **Partial r | ACC (mfc · mechanism):** PAC **−0.60**,
ATL **−0.69**, MED **−0.70**; pooled −0.47 (n=42/basin, leads 1–3). Consistent negative sign:
**the greater the mean state bias in moisture convergence, the worse the teleconnection fidelity,
beyond SST skill.**

**Bias decomposition (supplementary, `scripts/26_meanstate_budget.py`).** The mfc_clim bias is
split EXACTLY (bilinearity of q̄V̄; Held&Soden06/Seager10, **mean state analogue** of the D-21 anomaly
budget) into `−∇·(V̄_obs·δq̄)` [thermo] + `−∇·(q̄_obs·δV̄)` [dynamic] + `−∇·(δV̄·δq̄)`
[transient] (`scripts/24_` emits `b_mfc_thermo/dyn/trans` + closure check: residual 3·10⁻⁷;
median transient 16% of δmfc). **Basin × term** matrix of added-variable plots. **Finding: the
DYNAMIC term (mean wind bias δV̄) dominates**, the thermodynamic one (δq̄) is flat — partial r|ACC
(mech): ATL **dyn −0.72** vs thermo +0.05; MED **dyn −0.66** vs thermo −0.26; PAC both strong
(−0.59/−0.55). Reading: **the mean circulation bias spoils the convergence environment** and
breaks the teleconnection (ATL/MED). **Consistent with the corrected D-17 toggle** (2026-06-26): post-fix
D-18 moisture **no longer breaks** the anomaly (ATL Δq −0.01, MED +0.16), so **both analyses
point to the dynamics (wind)** — there is no longer a tension to reconcile (the caption needs no
"response vs climatology" disclaimer; if anything, they reinforce each other).

**Scope.** F8 of the **main manuscript = `mfc · mecanismo`** (one row, sharp headline); the budget
decomposition matrix and the variants (`q`/`wind` × `mech`/`fp` + rainfall endpoint) are
**supplementary** (the latter deliberately deleted from `figures/diagnostic/`, regenerable; note in
the docstring of `25_`).

**Impact.** 🟥 Provides the physical mechanism of "skill without fidelity" and anchors the defence of D-19
(amplitude/mean state is the link, not the gate criterion); the decomposition points to the
**mean wind bias** as the dominant term.

---

## D-24 — Amplitude, calibration and signal-to-noise paradox (RPC): amplitude is not a gate criterion  🟥

**Context.** The gate debate (D-19) and the low σ-ratio of MED in the Taylor (F4) left open the
question: should **amplitude** (σ-ratio / MSSS) enter the gate? It is answered with two new
analyses (2026-06-24): **(27)** gate sensitivity and **(28)** amplitude↔calibration decomposition.

**Analysis.**
- **`scripts/27_gate_sensitivity.py`** — re-applies three gates: `G_ACC` (current), `G_σ` (ACC ∧ σ-ratio
  ∈ [0.5,1.5]), `G_MSSS` (ACC ∧ MSSS>0). Tightening on amplitude **shrinks N** (ATL loses half with
  MSSS; MED 36% with σ) **but the per-basin verdict is invariant** (robust mechanism: PAC ~100%,
  ATL 0%, MED ~21–30% in the three gates) → the result **is not sustained** by the ACC-only gate.
- **`scripts/28_rpc_amplitude.py`** — Ratio of Predictable Components (Eade et al. 2014; Scaife &
  Smith 2018) from the PER-MEMBER basin SST indices: `RPC = ACC / (σ_em/σ_mem)` (>1
  underconfident, <1 overconfident), with year bootstrap CI. And the **amplitude penalty in
  MSSS** = `(R−a)²` (a=σ-ratio, R=ACC; MSSS=2aR−a², optimum at a=R → R²).

**Findings (full signal, IC95 of the basin median with shared year resampling).**

| basin | σ-ratio | RPC [IC95] | MSSS penalty (R−a)² | reading |
|---|---|---|---|---|
| **PAC** | 1.17 | 0.93 [0.74,0.99] | 0.087 | calibrated, full amplitude |
| **ATL** | 0.95 | **0.60 [0.23,0.86]** | **0.268** | **robustly overconfident**: amplitude OK, signal that does not verify |
| **MED** | **0.53** | 1.01 [0.55,1.34] | **0.011** | RPC≈1, **low amplitude but MSSS at the ceiling** |

- **MED: the "amplitude problem" is cosmetic.** Its MSSS (0.352) is already at the R² ceiling (0.353);
  since a≈R, the penalty is **0.011** (≈0). The σ-ratio of 0.53 looks alarming in the Taylor but **costs no
  skill**, and RPC≈1 says it is calibrated → putting σ-ratio in the gate would expel MED **without
  grounds**. The teleconnection is real (mechanism reproduced post-fix, D-18), just damped.
- **ATL: the largest penalty (0.268) but it is OVERCONFIDENCE** (a≫R; RPC robustly <1) and even when calibrated
  the ceiling is very low (R²=0.20, barely beats climatology) → its failure is one of **fidelity**, not of
  amplitude, and **cannot be recovered by calibration** (which is why the MOS exercise is discarded).
- **PAC: calibrated and with full amplitude.**

**Conclusion (closes D-19).** Amplitude and skill are **orthogonal** where it matters: MED proves it
(low σ-ratio, intact skill, calibratable); where amplitude does penalise (ATL) it is through overconfidence
without fidelity, not recoverable. → **The gate = ACC-alone is fully justified and is NOT circular.**
**MOS is discarded** (MED has no margin to recover; ATL cannot be rescued).

**Figures.** **Body: new F5** (after the Taylor F4) = `fig_rpc_amplitude.png` (σ-ratio ↔ RPC, three
regimes; script 28). The current F5–F8 **become F6–F9**. **Supplementary = TABLE** (not a figure;
decision 2026-06-24; S7→S16→**Table S1** on 06-30 when tables moved to their own sequence):
gate sensitivity (`scripts/27_` → `docs/table_S1_gate_sensitivity.md`). Caveats: n=24 → noisy RPC (wide CIs, MED is not
"robustly underconfident", only calibrated); finite-ensemble bias makes the RPC **conservative**.

**Impact.** 🟥 Reframes the contrast between basins (**ATL = fidelity failure; MED = calibratable
amplitude; PAC = everything in place**), closes D-19 with evidence and connects the paper with the
signal-to-noise paradox. Implemented 2026-06-24.

**Note — robust mechanism under marginal gate (gate ⊥ mechanism).** In F6/F7 (full signal) there are
**2 MED cells with corner (robust mechanism) and hatching (do not pass gate): dwd_s21 L1 and L3**. This is not a
contradiction: the two marks are **orthogonal tests**. The gate is **field significance** of the
SST→rainfall footprint (`field_pvalue ≤ 0.05`, significant area fraction via Monte Carlo) — it is **not**
the index ACC (hence dwd_s21 L3, ACC 0.499, *fails* while dwd_s22 L3, ACC 0.486, *passes*:
the field p-value decides, not the ACC magnitude). The corner is the bootstrap of the **congruence of the
bridge** (large scale + moisture). A cell can have a reproducible and robust bridge while the
field significance of the full footprint falls **marginally** short. The two cases are
**failures by thousandths**: dwd_s21 **L1 field-p = 0.052** (+0.49 [+0.14,…]) and **L3 = 0.056** (+0.50
[+0.06,…]); the **same system passes comfortably at L2** (field-p = 0.008). Reading: **it strengthens MED** —
even in cells just below the gate the mechanism is robustly present; the limit is the
field significance, not the mechanism. (The gate defines the **population of the "reproduces
the mechanism" counts** and anchors the ATL contrast "skill *with* footprint but *without* mechanism", but it **does not
condition the calculation of the mechanism bootstrap**, which is computed for all cells — hence the
corner is visible on the hatched cell.)

---

## D-25 — Closure of the predictor–mechanism–response loop: fidelity governs rainfall skill  🟥

**Context.** The paper measured skill of the **predictor** (SST index ACC, D-10), fidelity of the
**mechanism** (D-12/D-17) and of the **spatial response** (footprint), but **never the temporal skill of
Sahel PRECIPITATION** as such. The title promises "prediction skill of seasonal rainfall" and the
fidelity→rainfall skill link was **argued, not measured**. D-25 closes the loop with a calculation
connecting the existing fidelity (D-17) with intrinsic rainfall prediction — the **consequence**
of the fidelity failure (D-23 gives the **cause**: mean wind bias).

**Definition (PRIMARY = a2, strict Option-A projection).** Per cell `(sistema, cuenca, lead)`:
the system's standardised precip is projected on the **OBSERVED footprint** (`Rg_obs` = obs-precip
regressed on `U_obs`), restricted to the Sahel box `[-15,15,10,18]` and `cos(lat)` weighted, → response
series `S`; `acc_a2 = corr_t(S, V_obs)` over the 24 years, with `V_obs` = mode-1 precip expansion
coef. (GPCC). It conditions skill on the **observed pattern**, not on each system's own
mode (pre-empts the objection "each system predicts ITS own variability"). The reference is
irrelevant: `corr(acc_a2[vs V_obs], acc_a2[vs O_obs]) = 1.000` (MAE 0.000), with `O_obs` = obs precip
projected on its own footprint. Same machinery as the MCA/fidelity (`_cell_fields`,
`_uv_mode1`, *common mask* obs∩system, `in_sahel`). **ROBUSTNESS "(a) own-mode"** = `corr_t(V_sys,
V_obs)` from each system's own MCA → same direction. **Neither SST-ACC nor fidelity are
redefined.**

**Bridge (analogous to D-23).** **Partial correlation fidelity ↔ `acc_a2` controlling for SST-ACC**
(fidelity = large+local mean, `acc_index` = control), per basin and pooled; **pooled-within**
(demeaned by basin) rules out Simpson. **Uncertainty — justified axis:** the estimand is a
correlation **between cells** and the 3 leads of a system are not independent → IC95 by
**cluster-bootstrap over SYSTEMS** (resampling the 15/14 systems, cells together; n=1000, seed 0). The
year bootstrap (M4, D-12) gives the CI of **one** cell — wrong axis for a cross-cell correlation.

**Findings (full signal = primary, D-16). Partial r fidelity↔acc_a2 | SST-ACC:**

| basin | n | partial r | IC95 | p |
|---|---|---|---|---|
| **PAC** | 45 | **+0.78** | [+0.47, +0.92] | <1e-4 |
| **ATL** | 45 | **+0.35** | [+0.07, +0.59] | 0.019 |
| **MED** | 45 | **+0.42** | [+0.11, +0.60] | 0.005 |
| **POOLED** | 135 | **+0.44** | [+0.27, +0.57] | <1e-4 |
| pooled-within | 135 | +0.37 | [+0.14, +0.54] | <1e-4 |

- **Strong result — the predictor alone is not enough.** Unique contributions (added-variable): under a2
  the unique share of the predictor **collapses** — pooled **`sst|fid` = +0.00 [−0.14, +0.18]** (CI crosses 0) —
  while **`fid|sst` = +0.44 [+0.27, +0.57]** is robustly positive in the three basins. *A
  skilful SST predictor buys practically no rainfall skill if the mechanism is not
  reproduced.* (Under own-mode the predictor DOES leak — pooled `sst|fid` +0.49 [+0.35, +0.61] — precisely the
  leakage that a2 removes by projecting on the observed pattern; no sign inversion.)
- **Denominators (they square with D-11/D-20):** `acc_a2` exists for **48/basin** (the 16 systems; precip
  only → CFSv2 and NorCPM1 in); the fidelity↔skill correlation over **45/basin** (CFSv2/`ncep_s2`
  out — no q → no fidelity; NorCPM1 in); **42/basin** removing NorCPM1 (= D-23 sample). The
  CFSv2 own-mode ATL is **negative** (−0.27/−0.35/−0.07).
- **Detrend (datum, NOT interpreted — interpretation goes to the Discussion):** in full signal (primary)
  the loop is strong in the three basins (IC95 ∌ 0). Under **detrend** it is **sustained by PAC** (+0.72 [+0.42,
  +0.88]); **MED collapses** (+0.09, p=0.57, CI crosses 0) and **ATL is marginal** (+0.29, p=0.075); the
  pooled cluster-CI crosses 0 — part of the signal of the moist basins is low-frequency.
- **Narrative anchor:** rest on **PAC (faithful→skill, +0.78)** and on the **collapse of `sst|fid`**, NOT on the
  ATL-vs-MED ranking of means (the ATL mean fidelity +0.41 is the same **0/45 robust** set of
  D-17 → noise). Clean contrast: PAC's faithful mechanism converts the predictor into rainfall; ATL's
  broken one does not, even with a decent SST predictor.

**Implementation.** `scripts/29_rain_skill_a2.py` (deterministic, seed 0) → `data/interim/metrics/
{acc_a2,acc_a2_detrend,a2_skill_link}.csv`. Reuses the `mca_teleconnection` machinery; does not reinvent
prep. **CLOSURE result → Results 3.7.** **Own figure F9** (Route C, decided 2026-06-29;
`scripts/30_rain_skill_closure.py`, no embedded number, 600 DPI): 2 panels — (a) scatter
fidelity→rainfall skill ACC(Z) with partial r+IC95; (b) bars `fid|sst` vs `sst|fid` with IC95
(predictor collapse). It is the consequence-mirror of F7 (mean-state = cause). Cascade C applied to
the figures: `fig5→F4, fig6→F5, fig7→F6, fig8→F7, fig4→F8`, new F9; body = **9 figs + Table 1 =
10** display items. Axis notation = **Z** (response expansion coef.; V in the literature, Z
here so as not to clash with wind V).

---

## Summary for approval

| ID  | Topic | Impact | Recommendation | Status |
|-----|------|---------|---------------|--------|
| D-1 | Ill-defined SCF | 🟥 | Correct to σ²/Σσ² (= paper's def.) | ✅ implemented (`mca.py`) |
| D-2 | Regression sig. = paired t-test | 🟥 | Replace with permutation / test of r | ✅ implemented (`regression.py`) |
| D-3 | Differences sig. = ttest2 on products | 🟥 | Deprecate → difference Monte Carlo | ✅ implemented (`regression_diff`) |
| D-4 | Monte Carlo: 300 perms, no seed | 🟧 | ≥1000 perms, fixed seed, vectorised | ✅ implemented (`montecarlo_significance`) |
| D-5 | Hand-set mode sign | 🟧 | Deterministic convention | ✅ implemented (`mca.py`, `sign_reference`) |
| D-6 | Two sig. criteria coexist | 🟧 | Unify (+ field FDR option) | ✅ implemented (`stats.benjamini_hochberg`, flag `fdr`) |
| D-7 | Butterworth | 🟩 | Faithful port, parametrised | ✅ implemented (`filtering.py`) |
| D-8 | NaN with loop | 🟩 | Vectorise | ✅ implemented (`masking.py`) |
| D-9 | I/O `.mat` → xarray/NetCDF | 🟧 | Migrate with CF metadata | ⏳ approved (materialises in preprocessing) |
| D-10 | Model selection by SST skill (Cochran) | 🟥 | Monte Carlo field sig. (A) + effective DOF (C) + FDR (B) as **ACC gate**; **MSSS/Murphy** as 2nd metric (option C, with switch to hard gate B); sensitivity (D) | ✅ **EXECUTED** (2026-06-17) on real data (`analysis/screening.py` + `scripts/04_screen_sst.py`): cube 18×3×3. **PRIMARY = full signal: 156/162** pass (D-16 rev. 2026-06-17); detrend ON = attribution supplement (143/162). ⏳ sensitivity location |
| D-11 | Inclusion of seasonal systems (why these?) | 🟩 | Pool by results-blind **eligibility**; **2 versions/centre** (primary+sensitivity, count per centre; ECCC=2 components/version); NCEP enters without moisture, new BOM enters; period = common reforecast **1993–2016** (not forecast); do not hide failures; PRISMA flow + dated snapshot | ✅ **CLOSED** (snapshot 2026-06-04/05): pool + period + NCEP (1993–2016+caveat) + ECCC (CanSIPSv2 sensitivity, eligible) |
| D-12 | Objective comparison of teleconnections + projection convention | 🟥 | **Unified option A** (own `U_sist` in the whole block; the `U_obs` imposed on models is corrected); 4 metrics: pattern congruence/pattern-corr (beacon = precip), rUV+SCF, fidelity↔ACC scatter (central), years+members bootstrap with non-independent centre/lead. **REFINED 2026-06-17:** **two-facet** M1 (`m1_response`=primary congruence@Sahel; `m1_structure`=pattern-corr@WAfr); regression over larger domain (config `regression_domains`); system-specific footprint. **M4 (2026-06-17):** uniform year bootstrap; `m1_structure`@WAfr = robust primary fidelity (`m1_response`@Sahel complementary, wide CIs at n=24); non-evaluable flag by SCF_obs<0.70 (ATL); members = documented limitation. **STEP B (2026-06-18):** **mechanistic** facet of M1 (circulation regressed on U, obs=ERA5, congruence+pcorr in pre-registered sectors, χ/moisture flux via `windspharm`). **Single PRIMARY variable per basin** (principled 2026-06-18): PAC χ₂₀₀ (Walker), ATL/MED uvq₈₅₀ (moisture transport); gradient PAC +0.97 ≫ ATL +0.22 > MED −0.06 (skill≠fidelity, MED the counterexample) | ✅ **APPROVED** (2026-06-15) · **M1–M4 + M1-mechanism IMPLEMENTED** (2026-06-17/18, `metrics.py`+`mca_teleconnection.py`+`mechanism.py`+`scripts/06_,07_,08_`) |
| D-13 | Teleconnection analysis design: per-basin + lead cube + figure | 🟥 | **Per-basin** screening (not AND); **broad set** for the scatter; **cube systems × basins × leads (1–3, full JAS)** — C3S only gives leadtime 1–6 → lead-4/March does not reach Sep (verified 2026-06-16); gate per `(cuenca,lead)`, non-independent lead; NorCPM1 aligned to lag 0–5; "predictability map" figure **open** | ✅ **APPROVED** (2026-06-15; leads revised 2026-06-16) · ⏳ implement |
| D-14 | Figure plan (manuscript + supplementary) | 🟧 | **Distilled** manuscript (7 figs: regions, obs benchmark, obs mechanism per basin a–c, screening, precip footprint, **beacon trajectories F6**, **bivariate heatmap F7**) + supplementary = **full cube** + robustness. Systems' mechanism = scalar in manuscript, maps in supp. See `docs/figure_plan.md` | ✅ **APPROVED** (2026-06-15) · F6/F7 open |
| D-15 | Reference observational datasets | 🟧 | Primaries: SST = **OISST v2.1** (better for the Med), precip = **GPCC** (pure gauge, independent arbiter). Robustness twins **optional and at the same level**: ERSSTv5/HadISST (SST) and CHIRPS (precip). No convergence with MATLAB | ✅ **APPROVED** (2026-06-15) · ✅ primaries downloaded |
| D-16 | Preprocessing (D-9) and analysis conventions | 🟥 | Adapters→uniform pipeline→**neutral** `processed` (physical anomalies with drift corrected `(start,lead)`+spread, 1°). **REVISED 2026-06-17 (operational predictability):** Butterworth high-pass **DISCARDED** (acausal `filtfilt` → operationally unrealisable; erases predictability from trend; aggressive at 24 yr). **PRIMARY = full signal (unfiltered, no detrend)** in ACC and MCA; **linear detrend ON = attribution supplement**; trend-contamination safeguard in the MCA. Standardised precip (z-score/point); unit-variance EC; regression on field-as-it-enters. Baseline 1993–2016. Regrid conservative precip/bilinear rest | ✅ **APPROVED** (2026-06-16) · **REVISED** (2026-06-17) · ⏳ implement |
| D-19 | SST gate criterion: ACC only, or also amplitude (σ-ratio/MSSS)? | 🟧 | **Gate = ACC (phase of the forcing)**, kept. Reasons: (i) ACC measures the **predictability of the forcing** (the non-correctable part); **amplitude (σ-ratio) is calibratable** (MOS/scaling); (ii) **teleconnection fidelity is measured with normalised expansion coefficients U,V → insensitive to amplitude by construction**, so putting σ-ratio in the gate would be inconsistent with the downstream metric; (iii) tightening the gate on amplitude **would expel MED and erase the central contrast** (MED passes ACC but fails the mechanism → "skill without mechanism", explained by the mean state bias, F8): it would be **circular**. The **low σ-ratio of MED is a diagnostic, not a criterion** → reported in text; rainfall *predictive skill* (real amplitude) penalises and is a **result to report**, not a filter. Sensitivity: re-run with alternative gate (σ-ratio∈[0.5,1.5] or MSSS>threshold) and show that fidelity **does not change** → **supplementary** | ✅ **DECIDED** (2026-06-24) · ✅ **sensitivity test DONE** (`scripts/27_`, Table S1): per-basin verdict **invariant to gate** (PAC ~100%/ATL 0%/MED ~21–30% robust in ACC, ACC+σ, ACC+MSSS). Reinforced by D-24 (amplitude orthogonal to skill) |
| D-20 | Combination of the ECCC/CanSIPS components | 🟧 | CanSIPS = blend of 2 models that the CDS exposes separately (s4+s5=v3, s2+s3=v2); the operational product is the combination. **Linear** = mean of components; **moisture flux** (nonlinear) = **combined** full field recomputed from raw; **per-member idx** = concatenation. Loose components → `analysis_exclude` (supplementary). Main cube = **16 systems** (`scripts/03c_eccc_combine.py`) | ✅ **IMPLEMENTED** (2026-06-22) |
| D-21 | Moisture budget decomposition of local fidelity (3 terms) | 🟧 | `−∇·(qV)′ = −∇·(V̄·δq)` [thermo] `− ∇·(q̄·δV)` [dynamic] `− ∇·(δV·δq)` [transient] (Held&Soden06/Seager10). Needs the mean state `V̄,q̄` (not persisted) → `scripts/03d_mean_state.py`; figure `22_moisture_budget.py` (4 panels, obs↔system congruence per term). Attribution of which term sustains/breaks local convergence → **supplementary** | ✅ **IMPLEMENTED** (2026-06-22) |
| D-22 | Common visual language of the synthesis figures (F4/F6/F7/F8) | 🟩 | Single grammar: **marker=basin** (o/s/^); **size=lead** (larger = shorter lag, `LSZ`); **fill+grey edge=robust / hollow=not** (IC95 ∌ 0 / passes gate); thin **95% CI bars** (basin colour); **mechanism=`Spectral_r`** (no white), numbers in black; gate by border/hatching | ✅ **CONSOLIDATED** (2026-06-18 → 06-24) |
| D-23 | F8 (supporting): mean state bias degrades the teleconnection beyond SST skill | 🟥 | Added-variable plot per basin: mean state bias (`q̄`, `|V̄|`, **`mfc_clim=−∇·(q̄V̄)`**) residualised vs ACC against fidelity residualised vs ACC. **mfc** = star variable (q̄/wind → supp). **Partial r \| ACC (mfc·mechanism): PAC −0.60, ATL −0.69, MED −0.70**, pooled −0.47 (n=42/basin, leads 1–3). Explains the "skill ≠ fidelity" (MED) and anchors D-19. **Bias decomposition** (Held&Soden06, mean state analogue of D-21; basin×term matrix, `scripts/26_`): the **DYNAMIC term (δV̄) dominates** (ATL −0.72 vs thermo +0.05; MED −0.66 vs −0.26), exact closure, transient ~16%; does not contradict the D-17 toggle (anomaly vs mean state). Main F8 = `mfc·mecanismo` (1 row); decomposition+variants = supp (`scripts/24_,25_,26_`) | ✅ **IMPLEMENTED** (2026-06-24) |
| D-24 | Amplitude, calibration and signal-to-noise paradox (RPC): amplitude is not a gate criterion | 🟥 | Gate sensitivity (`scripts/27_`): per-basin verdict **invariant** to ACC/ACC+σ/ACC+MSSS. RPC (Eade14/Scaife&Smith18, `scripts/28_`, per-member indices): **ATL robustly overconfident** (RPC 0.60 [0.23,0.86], σ-ratio OK → fidelity failure, not amplitude); **MED RPC≈1, σ-ratio 0.53 but MSSS at the ceiling** (penalty (R−a)²=0.011 → cosmetic/calibratable amplitude); **PAC calibrated**. Closes D-19 (amplitude orthogonal to skill, ACC-only gate justified, NOT circular). **MOS discarded** (MED no margin, ATL not recoverable). **Body: new F5** (after Taylor; F5–F8→F6–F9); gate-sensitivity → Table S1 (table, renum. 06-30) | ✅ **IMPLEMENTED** (2026-06-24) |
| D-25 | Predictor–mechanism–response closure: fidelity governs rainfall skill | 🟥 | Skill of the predictor (SST ACC) and fidelity of the mechanism and spatial response were measured, but **never the temporal skill of Sahel rainfall**. **Primary definition a2** (strict Option-A projection): system precip projected on the **OBSERVED footprint** (Sahel `[-15,15,10,18]`, cos-lat), `acc_a2=corr_t(S,V_obs)`; irrelevant reference (`corr(vs V_obs, vs O_obs)=1.000`). Robustness (a) own-mode `corr_t(V_sys,V_obs)`, same direction. **Bridge** = partial r fidelity↔acc_a2 \| SST-ACC (analogous to D-23); IC95 by **cluster-bootstrap over systems** (n=1000, seed 0). **Partial r (full signal): PAC +0.78 [0.47,0.92], ATL +0.35 [0.07,0.59], MED +0.42 [0.11,0.60], pooled +0.44 [0.27,0.57]** (IC95 ∌ 0 all three). **Strong result:** the predictor's unique share collapses (`sst\|fid` pooled +0.00 [−0.14,0.18]) vs `fid\|sst` +0.44 [0.27,0.57] → *skilful predictor buys no rainfall without faithful mechanism*. Denominators 48/45/42 (CFSv2 out with no q; NorCPM1 in). Detrend: sustained by PAC; MED collapses, ATL marginal, pooled CI crosses 0 (datum, not interpreted). **Results 3.7**; **own figure F9** (Route C, 2026-06-29; cascade `fig5→F4…fig4→F8`, new F9; body 9 figs + Table 1 = 10) | ✅ **IMPLEMENTED** (2026-06-29; analysis `scripts/29_rain_skill_a2.py`, figure `scripts/30_rain_skill_closure.py`) |
| D-17 | TWO-signature mechanism (large scale + local) and attribution to moisture | 🟥 | Two literature-backed signatures per basin, **no hierarchy**; the variable matches the TYPE: **dynamic PAC** (χ₂₀₀ large scale no q; local −∇·(qv)₈₅₀, unif. 2026-06-22); **moist ATL/MED** (uvq₈₅₀ / −∇·(qv)₈₅₀, q in both). conv850/mfc850 by finite differences (850 falls below ground → no windspharm). Domains: ATL large scale −40W (eastern AEM), MED `[-10,35,12,40]` (Rowell/Gaetani; old `[-20,45,5,47]` in reserve=sensitivity). **Combined metric = MEAN headline** (decided by combined bootstrap: the minimum is knocked down by the noisy local signature, PAC 5/54 vs mean 51/54 robust); min/large/local to the supplementary, border=robust. **Toggle uvq850↔uv850** (corrected post-D-18, 2026-06-26): adding q does **NOT break** (ATL Δq −0.01, MED +0.16); the failure is **DYNAMIC** (mean wind bias δV̄, D-23), not thermodynamic. Coherence scatter (large scale vs local) | ✅ **APPROVED** (2026-06-19) · **IMPLEMENTED** (`config`, `mechanism.py`, `scripts/08_–14_`) |
| D-18 | Nonlinear moisture flux bug | 🟥 | The flux `(uq)'` was calculated as product of anomalies `u'·q'` (only the 2nd-order eddy) → **underestimated** the ATL/MED moisture teleconnection. **Corrected:** `q·u`/`q·v` on the **full field** and then anomaly+drift+regrid (`scripts/03b_moisture_flux.py`). Qualitative conclusion intact; honest uvq₈₅₀/mfc₈₅₀ numbers come from here | ✅ **CORRECTED** (2026-06-22) · feeds D-17/D-21/D-23 |

**How to proceed.** D-1 … D-10 with criterion **decided** (2026-06-03). Implementation ready to
start: the core (`src/sahelsst/core/`) with tests against MATLAB references —documenting the
deliberate divergences (D-1, D-2, D-3, D-4, D-6)— and then the model selection module
according to D-10 (Monte Carlo field significance). Only open loose end: where to place the sensitivity
analysis (not blocking).
