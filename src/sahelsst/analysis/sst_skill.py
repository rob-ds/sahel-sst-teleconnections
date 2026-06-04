"""SST prediction skill and forecast-system selection (D-10).

Reworks the original model-selection step (significant-positive-ACC gridpoint count vs a
Cochran sample-size threshold) into a defensible procedure, per the audit decision D-10:

* **Primary gate -- ACC field significance** (Livezey & Chen 1983) built from coupled
  Ebisuzaki phase-randomised surrogates, which respect the field's spatial autocorrelation,
  replacing Cochran's formula (whose independence assumption is violated by spatially
  autocorrelated grid points).
* **Effective degrees of freedom** in the pointwise ACC test (Bretherton et al. 1999),
  because n = 24 years and the 8-year low-pass reddens the spectrum.
* **FDR control** (Wilks 2016) for the pointwise significance map (Fig. 1).
* **MSSS / Murphy (1988) decomposition** as the reinforcing second metric: ACC only sees
  phase/timing, while the Taylor diagrams already reveal systematic amplitude
  underestimation. MSSS folds in conditional (amplitude) and unconditional (mean) bias.

Design (agreed 2026-06-04): MSSS is computed as a **diagnostic** alongside the ACC gate
(option C). Setting ``msss_gate=True`` in :func:`select_systems` promotes it to a **hard
second gate** (option B) without changing any other code.

All functions take plain anomaly arrays so they are testable without real data; the wiring
to downloaded hindcasts/observations happens in the analysis phase.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import stats as _spstats

from ..core.stats import benjamini_hochberg
from ..core.surrogates import phase_randomize


# --------------------------------------------------------------------------- #
# Anomaly correlation (ACC) and effective degrees of freedom
# --------------------------------------------------------------------------- #
def acc_map(hindcast: np.ndarray, obs: np.ndarray) -> np.ndarray:
    """Anomaly correlation coefficient per grid column.

    Parameters
    ----------
    hindcast, obs
        Anomaly arrays shaped ``(time, space)`` (or ``(time,)`` for a single index).

    Returns
    -------
    np.ndarray
        Pearson correlation along time, shape ``(space,)`` (or scalar for 1-D input).
    """
    h = np.asarray(hindcast, dtype=float)
    o = np.asarray(obs, dtype=float)
    hc = h - h.mean(axis=0, keepdims=True)
    oc = o - o.mean(axis=0, keepdims=True)
    num = (hc * oc).sum(axis=0)
    den = np.sqrt((hc * hc).sum(axis=0) * (oc * oc).sum(axis=0))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den == 0, np.nan, num / den)


def _lag1_cols(field: np.ndarray) -> np.ndarray:
    """Lag-1 autocorrelation along time for each column of ``(time, space)``."""
    f = field - field.mean(axis=0, keepdims=True)
    denom = (f * f).sum(axis=0)
    num = (f[:-1] * f[1:]).sum(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        r1 = np.where(denom == 0, 0.0, num / denom)
    return r1


def effective_n_corr(hindcast: np.ndarray, obs: np.ndarray) -> np.ndarray:
    """Effective sample size for a correlation test (Bretherton et al. 1999).

    ``n_eff = n * (1 - r1x r1y) / (1 + r1x r1y)`` with ``r1`` the lag-1 autocorrelations,
    clipped to ``[3, n]``. Returns one value per column.
    """
    h = np.asarray(hindcast, dtype=float)
    o = np.asarray(obs, dtype=float)
    n = h.shape[0]
    r1h = _lag1_cols(h)
    r1o = _lag1_cols(o)
    prod = r1h * r1o
    with np.errstate(divide="ignore", invalid="ignore"):
        n_eff = n * (1.0 - prod) / (1.0 + prod)
    return np.clip(n_eff, 3.0, float(n))


def _r_critical(n_eff: np.ndarray, alpha: float) -> np.ndarray:
    """One-sided positive critical correlation at level ``alpha`` for given eff. DOF."""
    df = np.clip(n_eff - 2.0, 1.0, None)
    t_crit = _spstats.t.ppf(1.0 - alpha, df=df)
    return t_crit / np.sqrt(t_crit**2 + df)


def acc_pvalue_eff_dof(
    hindcast: np.ndarray, obs: np.ndarray, *, tail: str = "greater"
) -> np.ndarray:
    """Pointwise ACC p-values via a t-test on effective DOF (one-sided positive by default)."""
    r = acc_map(hindcast, obs)
    n_eff = effective_n_corr(hindcast, obs)
    df = np.clip(n_eff - 2.0, 1.0, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = r * np.sqrt(df / (1.0 - r**2))
    if tail == "greater":
        p = _spstats.t.sf(t, df=df)
    elif tail == "two-sided":
        p = 2.0 * _spstats.t.sf(np.abs(t), df=df)
    else:
        raise ValueError("tail must be 'greater' or 'two-sided'")
    return np.where(np.isfinite(r), p, np.nan)


# --------------------------------------------------------------------------- #
# Field significance (the D-10 replacement for Cochran)
# --------------------------------------------------------------------------- #
@dataclass
class FieldSignificance:
    """Outcome of the Monte Carlo field-significance test for one region.

    Attributes
    ----------
    significant_fraction
        Observed fraction of grid points with significant positive ACC.
    n_significant, n_points
        Observed count of significant points and total valid points.
    field_pvalue
        Fraction of surrogate fields whose significant fraction reaches or exceeds the
        observed one (small => the observed skill area is unlikely by chance).
    passes
        ``field_pvalue <= 1 - level/100`` (the region "passes" the gate).
    level, point_alpha
        Field confidence level (percent) and the pointwise alpha used inside.
    significant_mask
        Boolean map of pointwise significant positive ACC (eff-DOF, raw).
    significant_mask_fdr
        Boolean map after Benjamini--Hochberg FDR control at ``point_alpha``.
    """

    significant_fraction: float
    n_significant: int
    n_points: int
    field_pvalue: float
    passes: bool
    level: float
    point_alpha: float
    significant_mask: np.ndarray
    significant_mask_fdr: np.ndarray


def acc_field_significance(
    hindcast: np.ndarray,
    obs: np.ndarray,
    *,
    level: float = 95.0,
    point_alpha: float = 0.05,
    n_surrogates: int = 1000,
    seed: int | None = None,
) -> FieldSignificance:
    """Monte Carlo field significance of positive ACC skill over a region (D-10, gate A+B+C).

    The observed statistic is the fraction of grid points whose positive ACC exceeds the
    one-sided critical value at ``point_alpha`` (using effective DOF). The null distribution
    of that fraction is built from coupled Ebisuzaki surrogates of the hindcast field (which
    preserve its spatial autocorrelation) correlated against the fixed observations. The
    region passes if the observed fraction exceeds the ``level`` percentile of the null.

    MATLAB reference (replaced): the significant-ACC count vs Cochran SSS.
    """
    hindcast = np.asarray(hindcast, dtype=float)
    obs = np.asarray(obs, dtype=float)
    if hindcast.ndim != 2:
        raise ValueError("hindcast and obs must be 2-D (time, space)")

    valid = ~np.isnan(hindcast).any(axis=0) & ~np.isnan(obs).any(axis=0)
    h = hindcast[:, valid]
    o = obs[:, valid]
    n_points = int(valid.sum())

    r_obs = acc_map(h, o)
    n_eff = effective_n_corr(h, o)
    r_crit = _r_critical(n_eff, point_alpha)
    sig_obs = r_obs > r_crit  # significant positive
    n_sig = int(sig_obs.sum())
    frac_obs = n_sig / n_points if n_points else 0.0

    # Null distribution of the significant fraction (coupled surrogates preserve spatial cov).
    oc = o - o.mean(axis=0, keepdims=True)
    o2 = (oc**2).sum(axis=0)
    rng = np.random.default_rng(seed)
    ge = 0
    for k in range(n_surrogates):
        surr = phase_randomize(h, 1, rng=rng, coupled=True)[0]  # (time, space)
        sc = surr - surr.mean(axis=0, keepdims=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            r_s = (sc * oc).sum(axis=0) / np.sqrt((sc**2).sum(axis=0) * o2)
        frac_s = np.count_nonzero(r_s > r_crit) / n_points if n_points else 0.0
        ge += frac_s >= frac_obs
    field_p = ge / n_surrogates

    # Pointwise maps on the full grid (NaN where invalid).
    p_point = acc_pvalue_eff_dof(h, o, tail="greater")
    mask_raw = np.zeros(valid.shape[0], dtype=bool)
    mask_fdr = np.zeros(valid.shape[0], dtype=bool)
    mask_raw[valid] = sig_obs
    fdr_pass = benjamini_hochberg(np.where(r_obs > 0, p_point, np.nan), alpha=point_alpha)
    mask_fdr[valid] = fdr_pass

    return FieldSignificance(
        significant_fraction=frac_obs,
        n_significant=n_sig,
        n_points=n_points,
        field_pvalue=field_p,
        passes=field_p <= (1.0 - level / 100.0),
        level=level,
        point_alpha=point_alpha,
        significant_mask=mask_raw,
        significant_mask_fdr=mask_fdr,
    )


# --------------------------------------------------------------------------- #
# MSSS / Murphy (1988) decomposition -- the reinforcing second metric
# --------------------------------------------------------------------------- #
@dataclass
class MsssDecomposition:
    """Mean-squared-error skill score vs climatology, decomposed (Murphy 1988).

    ``MSSS = correlation**2 - conditional_bias - unconditional_bias`` where
    ``conditional_bias = (r - sigma_ratio)**2`` (amplitude/slope error) and
    ``unconditional_bias = (mean_bias / sigma_obs)**2`` (overall mean error). MSSS = 1 is
    perfect, MSSS = 0 ties the climatology, MSSS < 0 is worse than climatology.
    """

    msss: np.ndarray
    correlation: np.ndarray
    sigma_ratio: np.ndarray
    conditional_bias: np.ndarray
    unconditional_bias: np.ndarray
    mean_bias: np.ndarray


def msss(hindcast: np.ndarray, obs: np.ndarray) -> MsssDecomposition:
    """MSSS and its Murphy (1988) decomposition, per column (or scalar for 1-D)."""
    h = np.asarray(hindcast, dtype=float)
    o = np.asarray(obs, dtype=float)
    mh = h.mean(axis=0)
    mo = o.mean(axis=0)
    sh = h.std(axis=0)
    so = o.std(axis=0)
    r = acc_map(h, o)
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma_ratio = np.where(so == 0, np.nan, sh / so)
        mean_bias = mh - mo
        cond = (r - sigma_ratio) ** 2
        uncond = np.where(so == 0, np.nan, (mean_bias / so) ** 2)
        # Headline MSSS from its definition (1 - MSE/MSE_clim, clim = obs mean): robust even
        # when the forecast has zero variance (the climatology forecast itself). It equals
        # r**2 - cond - uncond wherever the decomposition is well defined.
        mse = ((h - o) ** 2).mean(axis=0)
        var_o = (o - mo) ** 2
        var_o = var_o.mean(axis=0)
        score = np.where(var_o == 0, np.nan, 1.0 - mse / var_o)
    return MsssDecomposition(
        msss=score,
        correlation=r,
        sigma_ratio=sigma_ratio,
        conditional_bias=cond,
        unconditional_bias=uncond,
        mean_bias=mean_bias,
    )


def regional_index(field: np.ndarray) -> np.ndarray:
    """Area-mean index of a region's anomaly field (the SST variability index, à la Fig. 2)."""
    return np.nanmean(np.asarray(field, dtype=float), axis=1)


# --------------------------------------------------------------------------- #
# Per-region skill record and the system-selection driver
# --------------------------------------------------------------------------- #
@dataclass
class RegionalSkill:
    """Skill of one system/lead over one region: the ACC gate plus the MSSS diagnostic."""

    region: str
    field: FieldSignificance
    index_msss: MsssDecomposition  # MSSS of the area-mean index (matches the Taylor diagram)

    @property
    def passes_acc(self) -> bool:
        return self.field.passes

    @property
    def index_msss_value(self) -> float:
        return float(self.index_msss.msss)


@dataclass
class SystemSelection:
    """Selection outcome for one system at one lead time across all regions."""

    system: str
    lead: int
    regions: dict[str, RegionalSkill] = field(default_factory=dict)
    selected: bool = False
    msss_gate: bool = False
    msss_threshold: float = 0.0

    def reason(self) -> str:
        bits = []
        for name, sk in self.regions.items():
            tag = "ACC✓" if sk.passes_acc else "ACC✗"
            if self.msss_gate:
                tag += " MSSS✓" if sk.index_msss_value >= self.msss_threshold else " MSSS✗"
            bits.append(f"{name}[{tag}]")
        return ", ".join(bits)


def regional_skill(
    hindcast: np.ndarray,
    obs: np.ndarray,
    region: str,
    *,
    level: float = 95.0,
    point_alpha: float = 0.05,
    n_surrogates: int = 1000,
    seed: int | None = None,
) -> RegionalSkill:
    """Compute the ACC field-significance gate and the index-MSSS diagnostic for a region."""
    fs = acc_field_significance(
        hindcast, obs, level=level, point_alpha=point_alpha,
        n_surrogates=n_surrogates, seed=seed,
    )
    idx_msss = msss(regional_index(hindcast), regional_index(obs))
    return RegionalSkill(region=region, field=fs, index_msss=idx_msss)


def select_systems(
    data: dict,
    *,
    regions: tuple[str, ...] | None = None,
    level: float = 95.0,
    point_alpha: float = 0.05,
    n_surrogates: int = 1000,
    seed: int | None = None,
    msss_gate: bool = False,
    msss_threshold: float = 0.0,
) -> list[SystemSelection]:
    """Select forecast systems by SST skill across all study regions (D-10).

    Parameters
    ----------
    data
        Nested mapping ``{system: {lead: {region: {"hindcast": arr, "obs": arr}}}}`` where
        each ``arr`` is a ``(time, space)`` anomaly field for that region.
    regions
        Regions that must all pass (default: every region present for the system/lead).
    msss_gate
        If False (default, option C), selection uses only the ACC field-significance gate
        and MSSS is reported as a diagnostic. If True (option B), a system must ALSO have
        index MSSS >= ``msss_threshold`` in every region.

    Returns
    -------
    list[SystemSelection]
        One record per system/lead, with per-region skill, the boolean ``selected`` and a
        human-readable ``reason()``.
    """
    out: list[SystemSelection] = []
    for system, leads in data.items():
        for lead, region_data in leads.items():
            reg_names = tuple(regions) if regions is not None else tuple(region_data)
            sel = SystemSelection(
                system=system, lead=lead, msss_gate=msss_gate, msss_threshold=msss_threshold
            )
            for name in reg_names:
                rd = region_data[name]
                sel.regions[name] = regional_skill(
                    rd["hindcast"], rd["obs"], name,
                    level=level, point_alpha=point_alpha,
                    n_surrogates=n_surrogates, seed=seed,
                )
            acc_ok = all(sk.passes_acc for sk in sel.regions.values())
            if msss_gate:
                msss_ok = all(
                    sk.index_msss_value >= msss_threshold for sk in sel.regions.values()
                )
                sel.selected = acc_ok and msss_ok
            else:
                sel.selected = acc_ok
            out.append(sel)
    return out
