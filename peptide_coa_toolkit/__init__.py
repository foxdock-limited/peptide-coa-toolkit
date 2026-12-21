"""peptide-coa-toolkit: reference lookup, net peptide content / molarity calculators
and B2B COA incoming-lot checks for peptide and NAD+ raw materials.

Strictly for B2B cosmetic and research raw-material documentation; not for medical use.
"""
from .calculator import (
    CalculationError,
    active_content_in_powder,
    estimate_net_peptide_content,
    mass_for_concentration,
    molar_concentration,
    net_peptide_content,
)
from .coa_checker import check_coa, check_file, format_report, load_batch_file
from .lookup import list_compounds, load_coa_schema, lookup, resolve_one

__version__ = "1.0.0"
__all__ = [
    "CalculationError",
    "active_content_in_powder",
    "estimate_net_peptide_content",
    "mass_for_concentration",
    "molar_concentration",
    "net_peptide_content",
    "check_coa",
    "check_file",
    "format_report",
    "load_batch_file",
    "list_compounds",
    "load_coa_schema",
    "lookup",
    "resolve_one",
    "__version__",
]
