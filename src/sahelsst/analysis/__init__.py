"""Analysis workflows: SST-skill model selection (D-10), MCA and cross regressions.

This namespace exports ``sst_skill``: forecast-system selection by SST prediction skill (D-10).
ACC field significance (Ebisuzaki + effective DOF + FDR) is the primary gate, with the MSSS/Murphy
decomposition as the reinforcing second metric.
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
