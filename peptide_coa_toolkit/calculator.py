"""Formulation and weighing calculations for peptide / NAD+ raw materials.

All arithmetic uses :class:`decimal.Decimal` so results are reproducible and
free of binary floating-point drift. Molecular weights come only from the
bundled PubChem-verified reference data or from a user-supplied value.
"""
from __future__ import annotations

from decimal import Decimal, InvalidOperation, ROUND_HALF_UP, localcontext
from typing import Any, Dict, Optional, Union

from .lookup import resolve_one

Number = Union[int, float, str, Decimal]

MASS_TO_MG = {"ug": Decimal("0.001"), "mg": Decimal(1), "g": Decimal(1000), "kg": Decimal("1000000")}
VOLUME_TO_ML = {"ul": Decimal("0.001"), "ml": Decimal(1), "l": Decimal(1000)}

NPC_FORMULA = (
    "NPC (%) = HPLC purity (%) x (100 - water (%)) / 100 x (100 - residual salt/counterion (%)) / 100"
)
WEIGH_FORMULA = "Powder to weigh = target active mass / (NPC (%) / 100)"
CONC_FORMULA = "Concentration (mmol/L = mM) = mass (mg) / molecular weight (g/mol) / volume (mL) x 1000"

NPC_ASSUMPTION = (
    "Estimate only: assumes HPLC area % reflects the peptide fraction of the peptide-related "
    "material and that water and counterion are independent mass fractions of the gross powder. "
    "A net peptide content measured on the lot (e.g., by amino acid analysis or nitrogen "
    "determination) takes precedence over this estimate."
)


class CalculationError(ValueError):
    """Raised for invalid or out-of-range calculation inputs."""


def _dec(value: Any, name: str) -> Decimal:
    if isinstance(value, bool) or value is None:
        raise CalculationError("%s must be a number" % name)
    if isinstance(value, str):
        value = value.strip().rstrip("%").strip()
    try:
        d = Decimal(str(value))
    except (InvalidOperation, ValueError):
        raise CalculationError("%s must be a number, got %r" % (name, value))
    if not d.is_finite():
        raise CalculationError("%s must be a finite number" % name)
    return d


def _percent(value: Any, name: str, allow_zero: bool = True) -> Decimal:
    d = _dec(value, name)
    if d < 0 or d > 100:
        raise CalculationError("%s must be between 0 and 100 %%, got %s" % (name, d))
    if d == 0 and not allow_zero:
        raise CalculationError("%s must be greater than 0 %%" % name)
    return d


def _positive(value: Any, name: str) -> Decimal:
    d = _dec(value, name)
    if d <= 0:
        raise CalculationError("%s must be greater than 0, got %s" % (name, d))
    return d


def _unit(unit: str, table: Dict[str, Decimal], name: str) -> Decimal:
    key = str(unit).strip().lower().replace("\u00b5", "u").replace("\u03bc", "u")
    if key not in table:
        raise CalculationError("unsupported %s unit %r (use one of: %s)" % (name, unit, ", ".join(table)))
    return table[key]


def _round(d: Decimal, places: int) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = 50
        return d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def _out(d: Decimal, places: int = 6) -> str:
    """Human/JSON friendly fixed-precision string without trailing zeros."""
    q = _round(d, places)
    s = format(q, "f")
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s if s not in ("", "-0") else "0"


def estimate_net_peptide_content(
    hplc_purity_pct: Number, water_pct: Number, residual_salt_pct: Number = 0
) -> Decimal:
    """Estimate net peptide content (%) from HPLC purity, water and counterion."""
    p = _percent(hplc_purity_pct, "HPLC purity", allow_zero=False)
    w = _percent(water_pct, "water content")
    s = _percent(residual_salt_pct, "residual salt/counterion")
    if w + s >= 100:
        raise CalculationError("water + residual salt/counterion must be below 100 %")
    with localcontext() as ctx:
        ctx.prec = 50
        return p * (100 - w) / 100 * (100 - s) / 100


def net_peptide_content(
    target_active_mass: Number,
    mass_unit: str = "mg",
    hplc_purity_pct: Optional[Number] = None,
    water_pct: Optional[Number] = None,
    residual_salt_pct: Optional[Number] = None,
    net_peptide_content_pct: Optional[Number] = None,
) -> Dict[str, Any]:
    """Compute net peptide content and the powder mass to weigh for a target active mass.

    Provide either ``net_peptide_content_pct`` (measured on the lot) or
    ``hplc_purity_pct`` together with ``water_pct`` (``residual_salt_pct`` optional,
    default 0). Returns a dict with the NPC used, its source, the powder mass to
    weigh (in the input unit, plus mg and g) and the formulas applied.
    """
    target = _positive(target_active_mass, "target active mass")
    unit_key = str(mass_unit).strip().lower().replace("\u00b5", "u").replace("\u03bc", "u")
    factor = _unit(mass_unit, MASS_TO_MG, "mass")
    warnings = []

    if net_peptide_content_pct is not None:
        if any(v is not None for v in (hplc_purity_pct, water_pct, residual_salt_pct)):
            raise CalculationError(
                "give either a known net peptide content or HPLC purity/water/salt, not both"
            )
        npc = _percent(net_peptide_content_pct, "net peptide content", allow_zero=False)
        source = "reported net peptide content"
    else:
        if hplc_purity_pct is None or water_pct is None:
            raise CalculationError(
                "provide net peptide content, or HPLC purity and water content"
            )
        salt = 0 if residual_salt_pct is None else residual_salt_pct
        if residual_salt_pct is None:
            warnings.append(
                "residual salt/counterion not given; assumed 0 %, which overstates NPC for salt forms"
            )
        npc = estimate_net_peptide_content(hplc_purity_pct, water_pct, salt)
        source = "estimated from HPLC purity, water and counterion"

    with localcontext() as ctx:
        ctx.prec = 50
        weigh = target / (npc / 100)
        weigh_mg = weigh * factor
        target_mg = target * factor

    return {
        "target_active_mass": _out(target),
        "mass_unit": unit_key,
        "net_peptide_content_pct": _out(npc, 4),
        "net_peptide_content_source": source,
        "powder_to_weigh": _out(weigh),
        "powder_to_weigh_mg": _out(weigh_mg),
        "powder_to_weigh_g": _out(weigh_mg / 1000, 9),
        "active_peptide_in_weighed_powder": _out(target),
        "non_peptide_mass_in_weighed_powder": _out(weigh - target),
        "target_active_mass_mg": _out(target_mg),
        "inputs": {
            "hplc_purity_pct": None if hplc_purity_pct is None else _out(_dec(hplc_purity_pct, "HPLC purity")),
            "water_pct": None if water_pct is None else _out(_dec(water_pct, "water content")),
            "residual_salt_pct": None if residual_salt_pct is None else _out(_dec(residual_salt_pct, "residual salt/counterion")),
            "net_peptide_content_pct": None if net_peptide_content_pct is None else _out(_dec(net_peptide_content_pct, "net peptide content")),
        },
        "formulas": [NPC_FORMULA, WEIGH_FORMULA] if source.startswith("estimated") else [WEIGH_FORMULA],
        "assumption": NPC_ASSUMPTION if source.startswith("estimated") else None,
        "warnings": warnings,
    }


def active_content_in_powder(
    powder_mass: Number,
    mass_unit: str = "mg",
    hplc_purity_pct: Optional[Number] = None,
    water_pct: Optional[Number] = None,
    residual_salt_pct: Optional[Number] = None,
    net_peptide_content_pct: Optional[Number] = None,
) -> Dict[str, Any]:
    """Inverse calculation: active peptide contained in a weighed amount of powder."""
    base = net_peptide_content(
        powder_mass, mass_unit, hplc_purity_pct, water_pct, residual_salt_pct, net_peptide_content_pct
    )
    powder = _positive(powder_mass, "powder mass")
    npc = Decimal(base["net_peptide_content_pct"])
    with localcontext() as ctx:
        ctx.prec = 50
        active = powder * npc / 100
    return {
        "powder_mass": _out(powder),
        "mass_unit": base["mass_unit"],
        "net_peptide_content_pct": base["net_peptide_content_pct"],
        "net_peptide_content_source": base["net_peptide_content_source"],
        "active_peptide_content": _out(active),
        "formula": "Active peptide = powder mass x NPC (%) / 100",
        "assumption": base["assumption"],
        "warnings": base["warnings"],
    }


def molar_concentration(
    mass: Number,
    volume: Number,
    compound: Optional[str] = None,
    molecular_weight: Optional[Number] = None,
    mass_unit: str = "mg",
    volume_unit: str = "mL",
) -> Dict[str, Any]:
    """Compute molar concentration (M, mM, uM) from mass, volume and molecular weight.

    Give ``compound`` (name, alias, CAS, CID) to use the bundled PubChem MW, or
    ``molecular_weight`` for a custom value (e.g., a salt form stated on the COA).
    """
    if (compound is None) == (molecular_weight is None):
        raise CalculationError("give exactly one of compound or molecular_weight")
    m = _positive(mass, "mass")
    v = _positive(volume, "volume")
    mf = _unit(mass_unit, MASS_TO_MG, "mass")
    vf = _unit(volume_unit, VOLUME_TO_ML, "volume")

    ref = None
    notes = []
    if compound is not None:
        ref = resolve_one(compound)
        mw = Decimal(ref["molecular_weight_g_mol"])
        mw_source = "PubChem CID %s (%s)" % (ref["pubchem_cid"], ref["molecular_formula"])
        notes.append(ref["typical_counterion_or_salt_notes"])
        notes.append(
            "MW is for the PubChem-listed form; if the lot is a salt, use the salt MW from the COA via --mw."
        )
    else:
        mw = _positive(molecular_weight, "molecular weight")
        mw_source = "user-supplied"

    with localcontext() as ctx:
        ctx.prec = 50
        mass_mg = m * mf
        vol_ml = v * vf
        mmol = mass_mg / mw
        molar = mmol / vol_ml  # mol/L
        mm = molar * 1000
        um = molar * Decimal(1000000)

    return {
        "compound": None if ref is None else {
            "compound_id": ref["compound_id"],
            "name": ref["common_or_inci_name"],
            "cas_number": ref["cas_number"],
        },
        "molecular_weight_g_mol": _out(mw),
        "molecular_weight_source": mw_source,
        "mass": _out(m),
        "mass_unit": str(mass_unit).strip(),
        "volume": _out(v),
        "volume_unit": str(volume_unit).strip(),
        "amount_mmol": _out(mmol, 9),
        "concentration_M": _out(molar, 9),
        "concentration_mM": _out(mm, 6),
        "concentration_uM": _out(um, 3),
        "formula": CONC_FORMULA,
        "notes": notes,
    }


def mass_for_concentration(
    concentration: Number,
    concentration_unit: str,
    volume: Number,
    compound: Optional[str] = None,
    molecular_weight: Optional[Number] = None,
    volume_unit: str = "mL",
    mass_unit: str = "mg",
) -> Dict[str, Any]:
    """Mass of substance needed to prepare a given volume at a target concentration."""
    if (compound is None) == (molecular_weight is None):
        raise CalculationError("give exactly one of compound or molecular_weight")
    c = _positive(concentration, "concentration")
    v = _positive(volume, "volume")
    cu = str(concentration_unit).strip().lower().replace("\u00b5", "u").replace("\u03bc", "u")
    to_molar = {"m": Decimal(1), "mm": Decimal("0.001"), "um": Decimal("0.000001")}
    if cu not in to_molar:
        raise CalculationError("unsupported concentration unit %r (use M, mM, uM)" % concentration_unit)
    vf = _unit(volume_unit, VOLUME_TO_ML, "volume")
    mf = _unit(mass_unit, MASS_TO_MG, "mass")
    ref = resolve_one(compound) if compound is not None else None
    mw = Decimal(ref["molecular_weight_g_mol"]) if ref else _positive(molecular_weight, "molecular weight")
    with localcontext() as ctx:
        ctx.prec = 50
        mol = c * to_molar[cu] * (v * vf / 1000)
        mass_mg = mol * mw * 1000
        mass_out = mass_mg / mf
    return {
        "compound": None if ref is None else ref["common_or_inci_name"],
        "molecular_weight_g_mol": _out(mw),
        "target_concentration": _out(c),
        "concentration_unit": concentration_unit,
        "volume": _out(v),
        "volume_unit": volume_unit,
        "mass_needed": _out(mass_out),
        "mass_unit": mass_unit,
        "mass_needed_mg": _out(mass_mg),
        "formula": "Mass (mg) = concentration (mM) x volume (mL) x MW (g/mol) / 1000",
        "note": "Mass of pure substance; divide by NPC/100 if weighing a peptide powder with known net peptide content.",
    }
