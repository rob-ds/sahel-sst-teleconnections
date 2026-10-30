# Figure plan (D-14)

> **Approved 2026-06-15.** Accompanies D-12 (objective metrics + option A) and D-13 (per-basin
> design + cube of leads). Guiding principle given the size of the cube (3 basins × 3 leads ×
> 18 systems / 9 centres):
>
> **Manuscript = distillate** (observation + multi-model composite + the two synthesis figures).
> **Supplement = full cube** (all systems × basins × leads) + robustness.
>
> The synthesis figures **F6/F7 remain open** to refinement once results are in.

> **Renumbering of 2026-10-30 (current; supersedes every number below where they differ).** The
> regions figure moves to the main text following the co-author review: `figS1 -> fig1`,
> `fig1..fig9 -> fig2..fig10`, `figS2..figS20 -> figS1..figS19`. In this document only the list
> "Emitted" of the supplement and the trend caution use the new numbers. The dated banners,
> the table of the main text and the dated decision sections keep the numbering of their date; map
> them by content. The planned "S19+" entries are unrelated to the emitted figS18/figS19 (sliding
> windows). CSV dumps kept their names (`fig7_stats.csv` belongs to `fig8_...png`).
> ⚠️ This gives 10 figures + Table 1 = 11 display items, above the AAS limit of 10 noted below,
> the reason the regions figure had been moved to the supplement on 2026-06-25.

## Analysis cube

`systems (9 centres × 2 versions) × basins (PAC, ATL, MED) × leads (1–3, full JAS)`. Each cell:
**own MCA** (option A, `U_sist`) → fidelity (M1 congruence/pattern-corr; M2 rUV+SCF) and
JAS rainfall **ACC** (D-10) → skill. Screening gate **per `(basin, lead)`** (D-13).

## The 4 metrics (D-12)

- **M1** pattern fidelity — congruence (robust to sign) primary + centred pattern-corr;
  **beacon = precip footprint** (SAHEL box); circulation = mechanism diagnostic (scalar).
- **M2** coupling — `rUV = corr(U_sist, V_sist)` + SCF, vs obs.
- **M3** bridge — **fidelity(precip)↔ACC scatter**, central result.
- **M4** uncertainty — years+members bootstrap (CIs); ensemble mean vs members; centre and
  lead **non-independent**.

### Metric domains
SST → basin box (+ global diagnostic). Precip (beacon) → SAHEL box (land). **Mechanism →
pre-registered sectors per basin, metric weighted by `|Rg_obs|` + cos(lat) + mask**
(`config.yaml: teleconnection_metrics`). **Two signatures per basin, according to the mechanism TYPE** (D-17):
LARGE SCALE — PAC χ₂₀₀ (dynamic), ATL/MED uvq₈₅₀ (moist); LOCAL — −∇·(qv)₈₅₀ uniform across the three
(2026-06-22; mass `−∇·v₈₅₀` = supplementary robustness).

## Manuscript (8 figures + Table 1 = 9 display items; AAS ≤10)

> **Renumbering (2026-06-24).** **F5 = amplitude/RPC** is inserted after the Taylor (F4) and
> **F9 = mean-state bias** is added. The former F5–F7 (footprint, trajectories, synthesis) become
> **F6–F8**. ADR entries D-17/D-23 were written before inserting F5 and call the mean-state bias "F8"
> (now **F9**) — map by content when assembling the manuscript.
> **(2026-06-25)** Output names and titles of the emitting scripts aligned to F1–F9
> (`09`→`fig8`, `10`→`fig7`, `17`→`fig6`, `25`→`fig9`) and CLI token `09 --layout f7`→`f8` renamed
> (auxiliary output `scatter_F7_causal`→`scatter_F8_causal`). **The DATED decision sections further
> below keep the PRE-renumbering numbering** (read with the mapping above; the F1–F9 table is the source).

> **F1 → SUPPLEMENT + cascade to manuscript numbering (2026-06-25, for AAS format).** AAS limits
> to **≤10 display items**; F1–F9 + Table 1 = 10, at the limit. **F1 (regions and design) moves down to the supplement**
> (→ **S0**; panel **B** = mechanism domains is kept), leaving the main text at **8 figures + Table 1
> = 9**. **Disk and emitting scripts CASCADED** to the manuscript numbering (file ID = figure
> number). Mapping applied: `fig2→fig1 (obs) · fig3→fig2 (mech) · fig4→fig3 (taylor) · fig5→fig4 (rpc) ·
> fig6→fig5 (systems) · fig7→fig6 (trajectories) · fig8→fig7 (synthesis) · fig9→fig8 (meanstate)`;
> `fig1_regions→figS0_regions` (later **→figS1_regions** in the 06-29 reconciliation). Internal tokens made **content-based** so as not to renumber again
> (`09 --layout synthesis`; auxiliary output `scatter_causal`). This **repeals** the "two name
> spaces / do not re-cascade" plan of the previous note. ⚠️ The number **labelled inside** each PNG remains the
> old one until the **regeneration at ≥300 DPI** before submission (the scripts already emit the correct number).

> **CASCADE C — a2 = own figure F9 (2026-06-29, EXECUTED).** Route C chosen; **the order of Results does NOT
> change**. Final mapping applied to files in `figures/diagnostic/` and to emitters (`out=`):
> `fig5 footprint→F4 · fig6 trajectories→F5 · fig7 synthesis→F6 · fig8 mean-state→F7 · fig4 amplitude/RPC→F8 ·
> NEW a2→F9`. F1/F2/F3 unchanged; **S0 unchanged**. **Main text = 9 figures + Table 1 = 10 display items**;
> citation order 1→9 **monotonic**. **Embedded numbers** (suptitle "Figure N") **REMOVED** from ALL main-text
> figures — the number lives only in the caption. **DPI:** maps (F1/F2/F4) 300; scatter/diagrams
> (F3/F5/F6/F7/F8/F9) 600. The footprint file was renamed `fig5_systems_teleconnections →
> fig4_system_teleconnections` (its content is the **systems mirror of F1** — SST composite | footprint |
> U,V — not just footprint). **F9** = `fig9_rain_skill_closure.png` (`scripts/30_fig9_rain_skill.py`): (a)
> fidelity→ACC(Z) rainfall skill scatter with partial r|ACC-SST + CI95; (b) `fid|sst` vs `sst|fid` bars with
> CI95 (predictor collapse). Notation **Z** = response expansion coefficient (V in the literature; Z to avoid
> clashing with wind V). **The table below keeps the PRE-C labels** (F4=amplitude, F5=footprint, …);
> read with this mapping. **Source of truth of the current mapping = this banner + `docs/manuscript_brief.md` §6.**

| Fig (= file) | Content | Embodies | Notes |
|----|-----------|---------|-------|
| **F1** | **Observed** teleconnections (benchmark) (`scripts/18_fig1_obs_teleconnections.py`, draft 2026-06-19), rows PAC/ATL/MED: homogeneous SST (on U) \| Sahel precip footprint \| `U`,`V` series with `rUV`/SCF annotated. Obs only (OISST/GPCC). | M2 | implemented |
| **F2** | **Observed mechanism (ERA5), two signatures per basin** (`scripts/15_fig2_mechanism_obs.py`, draft 2026-06-19): row1 = [PAC χ₂₀₀ pan-tropical (wide) \| PAC −∇·(qv)₈₅₀ in its own PuOr range]; row2 = [ATL \| MED] large, uvq₈₅₀ flux quiver + −∇·(qv)₈₅₀ shading + dashed local box. Uniform stippling (perm+FDR). NOT homogeneous. | physical pathway | implemented · D-14 (annotate % sig per panel) |
| **F3** | SST screening (D-10) (`scripts/20_fig4b_taylor_msss.py`, draft 2026-06-19): **Taylor of the SST index with integrated MSSS** — angle=correlation, radius=σ-ratio, **contours=MSSS** (= 1−(RMSE/σ)², iso-MSSS=iso-RMSE; distance to ★=RMSE), point=system×lead (size=lead), fill=passes gate. One figure brings together R+amplitude+RMSE+MSSS+lead+gate. **Supplement** (`scripts/19_fig4_screening.py`): system×lead matrices of ACC and MSSS with exact values + grey gate. | D-10/D-13 | implemented |
| **F4** | **Amplitude and calibration (RPC / signal-to-noise)** (`scripts/28_rpc_amplitude.py`, 2026-06-24): **σ-ratio ↔ RPC** scatter per system×lead (size=lead, marker=basin) + basin median with CI95. Three regimes: **MED** low σ-ratio but **RPC≈1 and MSSS at the ceiling** ((R−a)²≈0.01 → cosmetic/**calibratable** amplitude); **ATL robustly overconfident** (RPC 0.60 [0.23,0.86], σ-ratio OK → **fidelity** failure, not amplitude); **PAC** calibrated, full amplitude. Closes **D-19** (amplitude is not a gate criterion; NOT circular). MOS discarded. | D-19/D-24 | **new (2026-06-24)** |
| **F5** | Distilled precip footprint (`scripts/17_fig5_footprint.py`, draft 2026-06-19): **obs \| multi-model composite** (gate-passers) per basin, annotated congruence (PAC +0.67, ATL +0.57, MED ~+0.6 → **reproduced ~equally in all three = does NOT discriminate**; the discriminator is the mechanism). Difference → supplement (`--with-diff`). No stippling: M1 significance is at **mode** level (SCF/rUV MC) and **pattern** level (congruence/bootstrap), not point by point (footprint ~0-1% field-sig, noisy derivative at n=24; field test if a reviewer asks). | M1 (beacon) | refocused |
| **F6** | **COMPOSITE (2026-06-18)**: panel per basin; TOP = trajectories in skill×footprint (cloud of all models×leads, size∝1/lag, colour=mechanism; + arrow of the **multi-model mean** L1→L3, translucent) ; BOTTOM = **fingerprint** systems×lead of that basin (colour=mechanism, no.=value; grey=does not pass gate). A single colour bar. Gives aggregate **and** individual. `scripts/10_trajectories.py --fingerprint` | M3 | **new · resolved** |
| **F7** | **Mechanism synthesis, TWO panels** (`scripts/09_scatter_mechanism.py --layout synthesis`, 2026-06-22): **(a)** causal link mechanism(mean)→footprint; **(b)** large-scale vs local coherence. Colour=basin, size=lead, **fill=robust mean (CI95∌0)**, **bars=CI95** (in (a) mean+footprint; in (b) per signature). Coherence (validation of the mean + decomposition) enters here as panel (b), NOT as a separate/supplementary figure. | M3/synthesis | **new · resolved** |
| **F8** | **Mean-state bias degrades the teleconnection beyond SST skill** (`scripts/25_fig8_meanstate_bias.py`, 2026-06-24; D-23): added-variable plot per basin — x = bias of `mfc_clim=−∇·(q̄V̄)` (residual\|ACC), y = mechanism fidelity (residual\|ACC); **partial r\|ACC PAC −0.60 / ATL −0.69 / MED −0.70** (n=42/basin). Same visual language as F6/F7 (size=lead, fill=robust, CI95 bars). Explains the "skill≠fidelity" and, with D-24, distinguishes MED (calibratable amplitude) from ATL (fidelity failure). Budget decomposition (thermo/dynamic/transient, `scripts/26_`) and q̄/wind variants → supplement. | D-23 | **new (2026-06-24)** |

**The mechanism of the systems** does not go into the manuscript as maps: it enters as a **scalar** (circulation
congruence) in F7/Taylor; the full **maps** go to the supplement (**S15**, see reconciled list).

## Supplement

> **RECONCILED 2026-06-29 — PHYSICAL numbering (= the one emitted by the scripts), repeals the old
> by-category plan (S0–S11).** Anchors **S1–S13 locked** (the file name is set by the emitter; do not
> renumber): `figS1_regions` · `figS2_screening` · `figS3–figS11` (systems SST/precip/series × leads
> 1–3) · `figS12/figS13` (F5 per signature) · `figS14` (**systems mechanism, mirror of F2**) · `figS15`
> (F6 detrend) · `figS16` (F7 budget) · `figS17` (F8 RPC-decomp) · `figS18` (F9 detrend). **S19+ is legacy
> not yet emitted** → order by association with the main-text figure, **reorderable** at no cost.
> **2026-06-30 (storytelling):** the **systems mechanism moves to S14** (mechanism cluster, referenced
> after F6); F6-detrend/budget/RPC/F9-detrend **move down +1 → S15/S16/S17/S18**.
> **Figures = Fig Sx; TABLES = own sequence Table Sx:** the gate-sensitivity leaves the figure
> numbering (it was "table_S16") and becomes **Table S1**. Tables: **Table S1** gate · **S2** systems-sensitivity ·
> **S3** provenance (see tables section).

**Emitted (S1–S17; the former S1 is now F1):**
- **F1** — **Regions and design** (ex-S1, promoted to the main text on 2026-10-30; `scripts/16_fig1_regions.py` →
  `fig1_regions`): (A) world = 3 SST basins + Sahel; (B) West Africa = large-scale
  (– –) and local (· ·) mechanism domains [**key panel**]; (C) cube schematic. Orientation; not a main-text display item.
- **S1** — **SST screening = matrices** system×lead of ACC and MSSS with values + grey gate
  (`scripts/19_fig4_screening.py` → `figS1_screening`). Companion of F4 (Taylor).
- **S2 / S3 / S4** — **Systems, lead 1** (individual mirror of F5; `scripts/31_/32_/33_`):
  S2 = homogeneous SST + per-system stippling (`figS2_systems_sst_L1`) · S3 = precip footprint, no
  stippling (`figS3_systems_precip_L1`) · S4 = U,V series + obs, `rU`/`rV` per cell (`figS4_systems_series_L1`).
- **S5 / S6 / S7** — Same for **lead 2** (`figS5/figS6/figS7`).
- **S8 / S9 / S10** — Same for **lead 3** (`figS8/figS9/figS10`). The L1–L3 battery documents the erosion of
  the teleconnection with lead (online supplement, no page cost).
- **S11 / S12** — **F6 replicas per mechanism SIGNATURE** (`scripts/10_trajectories.py --metric
  large` / `local`): S11 = large scale (`figS11_…_large`) · S12 = local (`figS12_…_local`). Same
  visual language as F6. **The robustness stamp (black corner) is specific to each figure's
  metric**: F6 = combined (`mean_lo > 0` of `mechanism_boot_combined`); S11/S12 = the individual signature
  (`mech_congruence_lo > 0` of its own bootstrap). **A cell robust in the combined metric need NOT
  be robust in each signature** — e.g. PAC/L1 `bom_s2`: large scale +0.98 [+0.90,…] robust, local +0.31 [−0.04,…]
  **not** robust → mean +0.61 [+0.37,…] robust. The stamp reveals **which signature sustains the robustness**;
  agreed caption sentence (`manuscript_brief.md` §6, Fig 6) for **reviewer preemption**.
- **S13** — **Mechanism of the SYSTEMS, mirror of F3** (`scripts/35_figS14_systems_mechanism.py` →
  `figS13_systems_mechanism`): **one-model-one-vote** mean of the gate-passers at lead 1, each system
  regressed on its OWN U; layout identical to F3 (wide PAC χ₂₀₀ Walker; row 2 PAC-local / ATL / MED
  with uvq₈₅₀ quiver). **Stippling = sign agreement ≥2/3** (multi-model analogue of the significance of
  F3). Excludes systems without q850 (NCEP) in the moisture panels → n=16 (χ₂₀₀) / 15 / 15 / 14. Shows
  *visually* that the systems **reproduce the Walker cell** of PAC; closes the gap "the mechanism fields of
  the systems are not seen anywhere" (F6/F7 give only the scalar). **Placed in S13
  (storytelling): mechanism cluster, referenced after F7.** The uvq↔uv **toggle** (pre-fix) **is
  withdrawn** (S15-budget already gives the dynamic attribution).
- **S14** — **Detrend replica of F7** (interannual attribution; `scripts/09_scatter_mechanism.py --layout
  synthesis --detrend` → `figS14_mechanism_synthesis_detrend`): same format as F7, combined mechanism
  without trend, 45 cells/basin. The causal link (panel a) **holds without trend** (r = +0.689 over
  the 120 cells passing the gate) and **MED strengthens** towards the robust cluster (9/45 robust) → the
  chain is **interannual**, not a low-frequency artefact (trend + decadal/AMV). **Conditional: it
  stays only if the main text mentions it**; cites `(Fig S14)`.
- **S15** — **Moisture budget decomposition of the mean-state bias** (supplement to F8;
  `scripts/26_fig8supp_budget.py` → `figS15_budget_mech`): matrix 4 terms × 3 basins (added-variable
  plots; `mfc = thermo + dynamic + transient`). **Result: the degradation is DYNAMIC** — the dynamic row
  −∇·(q̄·δV̄) reproduces the total in all three basins (partial r −0.59/−0.72/−0.66) while the
  thermodynamic one is flat/inconsistent (−0.55/+0.05/−0.26). Same visual language as F8.
  Cites `(Fig S15)` in `manuscript_brief.md` / `methods_brief.md`.
- **S16** — **RPC decomposition + robustness to finite ensemble** (supplement to F9;
  `scripts/28_rpc_amplitude.py --supp` → `figS16_rpc_decomp`): two panels. **(a)** ACC vs PC (diagonal =
  RPC 1) decomposes each regime — **ATL below the diagonal** (PC>ACC → overconfident), **MED above it**
  (RPC≈1), **PAC** high in both; fill = robust RPC verdict as in F9. **(b)** Raw RPC vs
  **ensemble-size-corrected** RPC (debias σ_sig² with σ_noise²/N; Eade 2014 / Scaife & Smith 2018):
  the correction is **negligible** (high S/N of the SST index; medians move ≤0.04, no cell
  crosses RPC=1) → **ATL overconfidence is NOT a finite-ensemble artefact**. Cites `(Fig S16)` in
  `manuscript_brief.md` (ATL overconfidence point).
- **S17** — **Detrend replica of F10** (interannual robustness of the closure; `scripts/30_fig9_rain_skill.py
  --detrend` → `figS17_rain_skill_detrend`): same two panels on detrended data (partition
  `detrend-45`). The fidelity→skill closure is **robustly interannual for PAC** (partial r|ACC +0.705
  [+0.381, +0.875]); ATL (+0.180 [−0.099, +0.506]) and MED (+0.119 [−0.348, +0.581]) are not robust (CI
  crosses 0); in the pool it **attenuates** (+0.169 [−0.120, +0.445], p = 0.051; pool-within +0.209 [−0.086,
  +0.471]). 45 cells/basin (regenerated 2026-09-14 after correcting the ECCC keys of the detrend chain;
  previously 39/basin). **Deliberately sober framing:** the attenuation is reported, NOT interpreted. **Caution
  (norm for the whole manuscript):** over 1993–2016 linear detrending removes low frequency that **confounds
  trend with decadal/AMV** (not separable) → do NOT attribute to "forced trend". The
  trend-vs-interannual decomposition/attribution belongs to a **companion paper (in preparation, Paper 2)**
  citing this one; the main text makes a forward reference. *Stays only if the main text mentions it.* Cites `(Fig
  S17)` in `manuscript_brief.md`.

> **"TREND" CAUTION — norm for the whole manuscript (2026-06-30).** Over **1993–2016 (24 years)** linear
> detrending removes low frequency that **mixes the warming trend with decadal–multidecadal
> variability (AMV/AMO)** — **not separable** in this window. Throughout the manuscript and captions, do NOT
> attribute detrend-sensitive results to "a trend"; word it as *"low frequency (trend +
> decadal)"* and avoid attribution to forcing. The forced-vs-internal attribution belongs to **Paper 2 (in
> preparation)** citing this one. Also applies to S14 (detrend replica of F7, softened language).

**Supplementary tables (own sequence Table Sx; renumbered 2026-09-28).** Main text = **Table 1**
(the 16 analysed systems, one row per system and version; `21_table1_systems.py` →
`table1_systems.md`).
- **Table S1** — **Gate-sensitivity** (`scripts/27_gate_sensitivity.py` → `docs/table_S1_gate_sensitivity.md`
  + CSV; ↔F3): ACC vs ACC+σ-ratio vs ACC+MSSS → per-basin verdict invariant (tropical Pacific
  100/100/100% · tropical Atlantic 0/0/0% · Mediterranean 19/26/19% robust). *Renamed from the
  former "table_S16" on moving to the table sequence.*
- **Table S2** — **Data provenance** (`scripts/table_provenance.py` → `table_S2_data_provenance.md`):
  GPCC v2022, NOAA OISST, HadISST1, ERA5, C3S multi-system; version/DOI/resolution/access (obs from
  `data_provenance.json`; empty cell = the manifest does not carry it). *It was S3 until 2026-09-28.*
- **Table S3** — **Analysis domains** (`scripts/table_domains.py` → `table_S3_domains.md`): one row
  per use (MCA predictor, Sahel predictand, footprint structure, large-scale and local mechanism
  —also mean-state bias—, display domain) × one column per basin, read from
  `config/config.yaml`.
- *The former **Table S2, "Systems, sensitivity versions"** was withdrawn (2026-09-28): the second
  versions per centre are now in Table 1 itself, which went from 10 to 16 rows.*

**Legacy / planned (figures S19+, proposed order · reorderable):**
- *(The **uvq850↔uv850 toggle** (`13_toggle_moisture.py`, pre-fix) **is withdrawn**: S16-budget already gives the
  correct dynamic attribution; the toggle would only add a pre-fix contradiction.)*
- **S19** — Coupling `rUZ` and SCF (tables/bars) vs obs, whole cube (M2; ↔F1).
- **S20** — PRISMA inclusion flow (D-11) + system attribute tables.
- **S21** — Sensitivity per version/centre (D-11): primary vs sensitivity.
- **S22** — Ensemble mean vs distribution across members (M4): CIs/bootstrap; spread/reliability.
- **S23** — Full Taylors (SST and pattern fidelity).

## Resolved decisions (2026-06-15)
- Representative lead for F3/F5: **short + long** in parallel (contrast).
- F5 distillate: **multi-model composite** (of those passing the per-basin gate) + illustrative ones to the supplement.
- F3 mechanism in the **manuscript** (blocks a–c per basin, own variables).
- F4 (screening) and F7 (predictability) **separate** (input vs result).

## Resolved decisions (2026-06-18)
- **F6/F7 closed** (see table): F6 = composite trajectories+fingerprint per basin; F7 = causal link
  mechanism→footprint (panel b). The **fingerprint stays integrated in F6** (not a separate figure).
- **GLOBAL size convention**: larger marker = **less lag** (lead 1 largest). Individual cells/points
  **opaque** (matching the colour bar); the **multi-model mean** carries transparency.
- ACC gate in the fingerprint: cells that do not pass in **grey** (keeping the no.) — may be revised to a contour
  in polishing. Annotate ncep_s2 ATL/MED (no q850 → not assessable) in polishing.

## Open / pending
- **Mechanism uncertainty**: ✅ combined bootstrap implemented (`14_bootstrap_combined.py`, CI95 +
  crosses_zero per cell, n-boot=1000 since 2026-09-14; previously 300). **POST-moisture-flux-fix (D-18, 06-22)** result —
  robustly positive (combined): **PAC 45/45**, **ATL 0/45**, **MED 9/45** (full signal, 4 European centres), **MED 9/45** in detrend (interannual, strengthened). ⚠️ The **51/54 · 0/51 · 0/51**
  quoted below and in ADR D-17 are **PRE-fix** (obsolete, see D-18). In the F6→F7 fingerprint the
  cells with CI∌0 are marked with a border.
- **Synthesis colour**: `Spectral_r` (diverging without white), fingerprint numbers in black. Isolated F7 =
  `scatter_causal.png` (panel b). Size: larger = less lag.
- D-14 polishing (plotting kitchen, PyCharm): legends, fonts, DPI, final palettes.

## Resolved decisions (2026-06-19) — two-signature mechanism (see D-17)
- **Two signatures per basin, no hierarchy**: LARGE SCALE (conduit) + LOCAL (response over the Sahel).
  The variable matches the mechanism TYPE: **PAC dynamic** (large-scale χ₂₀₀, no q; local −∇·(qv)₈₅₀
  unif. 2026-06-22); **ATL/MED moist**
  (uvq₈₅₀ / −∇·(qv)₈₅₀, q in both). Not "independent variable": fidelity to the documented physics.
- **Combined metric = MEAN** (headline, F6/F7; decided by combined bootstrap — the minimum is
  brought down by the noisy local signature: PAC 5/54 vs mean 51/54 robust); min/large/local to the supplement
  (flag `--metric`). In F6 robust cells (CI does not cross 0) are highlighted with a **border** (`--ic-mark`).
- **COHERENCE scatter** (large scale vs local): PAC closes both; ATL/MED weak/fail.
  **RESOLVED (2026-06-22): enters as panel (b) of F7** (`09_ --layout synthesis`); the standalone
  `12_scatter_coherence.py` stays as a utility (supplement/detrend).
- **Dynamic vs thermodynamic attribution — uvq850↔uv850 toggle** (`13_toggle_moisture.py`):
  ~~(PRE-fix: the wind is reproduced and moisture breaks it, ATL Δq +0.38 / MED Δq +0.68)~~ **OBSOLETE** —
  post-fix D-18: adding q does **NOT break** it (ATL Δq −0.01, MED +0.16, no sign flip); the failure is
  **dynamic** (mean-wind bias δV̄, D-23). **WITHDRAWN from the supplement (2026-06-30):** S16-budget already
  gives the correct dynamic attribution; the (pre-fix) toggle would only add contradiction.
- **Mechanism uncertainty**: ~~(PRE-fix: PAC 51/54 · ATL 0/51 · MED 0/51)~~ **OBSOLETE** — see
  above: post-fix (D-18) combined **PAC 45/45 · ATL 0/45 · MED 9/45** (full) / **9/45** (detrend).
- Renaming of basins **ETPAC→PAC, ETATL→ATL** (Eastern Tropical prefix dropped).
