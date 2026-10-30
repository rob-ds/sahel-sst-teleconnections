"""Analysis workflows: SST-skill model selection (D-10), MCA and cross regressions.

Implemented so far:
  * ``sst_skill`` — forecast-system selection by SST prediction skill (D-10): ACC field
    significance (Ebisuzaki + effective DOF + FDR) as the primary gate, with MSSS/Murphy
    decomposition as the reinforcing second metric.

Pending: the MCA(SST, Sahel precip) and cross-regression drivers (Phase 4).
"""

from __future__ import annotations

from .sst_skill import (
    FieldSignificance,
    MsssDecomposition,
    RegionalSkill,
    SystemSelection,
    acc_field_significance,
    acc_map,
    acc_pvalue_eff_dof,
    effective_n_corr,
    msss,
    regional_index,
    regional_skill,
    select_systems,
)

__all__ = [
    "FieldSignificance",
    "MsssDecomposition",
    "RegionalSkill",
    "SystemSelection",
    "acc_field_significance",
    "acc_map",
    "acc_pvalue_eff_dof",
    "effective_n_corr",
    "msss",
    "regional_index",
    "regional_skill",
    "select_systems",
]
