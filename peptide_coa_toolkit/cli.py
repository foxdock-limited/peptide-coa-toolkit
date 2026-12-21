"""Command-line interface for peptide-coa-toolkit."""
from __future__ import annotations

import argparse
import json
import sys
from typing import Any, Dict, List, Optional

from . import __version__
from .calculator import (
    CalculationError,
    active_content_in_powder,
    mass_for_concentration,
    molar_concentration,
    net_peptide_content,
)
from .coa_checker import FAIL, check_coa, format_report, load_batch_file
from .lookup import list_compounds, load_coa_schema, lookup

EXIT_OK = 0
EXIT_INPUT_ERROR = 2
EXIT_AUDIT_FAIL = 1
EXIT_NOT_FOUND = 3


def _print_json(obj: Any) -> None:
    print(json.dumps(obj, indent=2, ensure_ascii=False))


def _cmd_lookup(args: argparse.Namespace) -> int:
    hits = lookup(" ".join(args.query))
    if args.json:
        _print_json({"query": " ".join(args.query), "count": len(hits), "results": hits})
        return EXIT_OK if hits else EXIT_NOT_FOUND
    if not hits:
        print("No reference compound matches %r. Run 'peptide-coa list' to see all 14." % " ".join(args.query))
        return EXIT_NOT_FOUND
    for i, h in enumerate(hits):
        if i:
            print()
        print("%s  %s" % (h["compound_id"], h["common_or_inci_name"]))
        print("  Category:          %s" % h["category"])
        print("  CAS number:        %s" % h["cas_number"])
        print("  PubChem CID:       %s" % h["pubchem_cid"])
        print("  Molecular formula: %s" % h["molecular_formula"])
        print("  Molecular weight:  %s g/mol" % h["molecular_weight_g_mol"])
        print("  Typical form:      %s" % h["typical_physical_form"])
        print("  Salt/counterion:   %s" % h["typical_counterion_or_salt_notes"])
        print("  Identity methods:  %s" % h["primary_identity_methods"])
        print("  Purity method:     %s" % h["primary_purity_method"])
        print("  NPC/assay note:    %s" % h["net_peptide_or_assay_note"])
        print("  Source:            %s" % h["reference_source_url"])
    if len(hits) > 1:
        print("\n%d matches; refine the query (e.g., use the CAS number) for a single record." % len(hits))
    return EXIT_OK


def _cmd_list(args: argparse.Namespace) -> int:
    if args.coa_fields:
        fields = load_coa_schema()
        if args.json:
            _print_json(fields)
            return EXIT_OK
        for f in fields:
            print("%s  %-24s %s" % (f["field_id"], f["verification_domain"], f["parameter_name"]))
            print("      method: %s | unit: %s" % (f["typical_analytical_method"], f["unit_or_format"]))
            print("      hold/query trigger: %s" % f["hold_query_trigger"])
        return EXIT_OK
    rows = list_compounds()
    if args.json:
        _print_json(rows)
        return EXIT_OK
    print("%-11s %-12s %-10s %-18s %-10s %s" % ("ID", "CAS", "CID", "Formula", "MW g/mol", "Name"))
    for r in rows:
        print("%-11s %-12s %-10s %-18s %-10s %s" % (
            r["compound_id"], r["cas_number"], r["pubchem_cid"], r["molecular_formula"],
            r["molecular_weight_g_mol"], r["name"]))
    return EXIT_OK


def _cmd_npc(args: argparse.Namespace) -> int:
    fn = active_content_in_powder if args.powder_mass is not None else net_peptide_content
    mass = args.powder_mass if args.powder_mass is not None else args.target
    if mass is None:
        raise CalculationError("give --target (target active mass) or --powder-mass")
    res = fn(
        mass,
        mass_unit=args.unit,
        hplc_purity_pct=args.purity,
        water_pct=args.water,
        residual_salt_pct=args.salt,
        net_peptide_content_pct=args.npc,
    )
    if args.json:
        _print_json(res)
        return EXIT_OK
    u = res["mass_unit"]
    print("Net peptide content: %s %%  (%s)" % (res["net_peptide_content_pct"], res["net_peptide_content_source"]))
    if args.powder_mass is not None:
        print("Powder weighed:      %s %s" % (res["powder_mass"], u))
        print("Active peptide:      %s %s" % (res["active_peptide_content"], u))
        print("Formula: %s" % res["formula"])
    else:
        print("Target active mass:  %s %s" % (res["target_active_mass"], u))
        if u == "mg":
            print("Powder to weigh:     %s mg" % res["powder_to_weigh"])
        elif u == "g":
            print("Powder to weigh:     %s g  (= %s mg)" % (res["powder_to_weigh"], res["powder_to_weigh_mg"]))
        else:
            print("Powder to weigh:     %s %s  (= %s mg = %s g)" % (
                res["powder_to_weigh"], u, res["powder_to_weigh_mg"], res["powder_to_weigh_g"]))
        print("Non-peptide mass:    %s %s (water, counterion, other)" % (res["non_peptide_mass_in_weighed_powder"], u))
        for f in res["formulas"]:
            print("Formula: %s" % f)
    if res.get("assumption"):
        print("Note: %s" % res["assumption"])
    for w in res["warnings"]:
        print("Warning: %s" % w)
    return EXIT_OK


def _cmd_conc(args: argparse.Namespace) -> int:
    compound = args.compound
    mw = args.mw
    if args.target is not None:
        res = mass_for_concentration(args.target, args.target_unit, args.volume, compound=compound,
                                     molecular_weight=mw, volume_unit=args.volume_unit, mass_unit=args.mass_unit)
        if args.json:
            _print_json(res)
            return EXIT_OK
        print("Molecular weight: %s g/mol" % res["molecular_weight_g_mol"])
        print("Mass needed:      %s %s  (= %s mg) for %s %s at %s %s" % (
            res["mass_needed"], res["mass_unit"], res["mass_needed_mg"], res["volume"], res["volume_unit"],
            res["target_concentration"], res["concentration_unit"]))
        print("Formula: %s" % res["formula"])
        print("Note: %s" % res["note"])
        return EXIT_OK
    if args.mass is None:
        raise CalculationError("give --mass (or --target for the reverse calculation)")
    res = molar_concentration(args.mass, args.volume, compound=compound, molecular_weight=mw,
                              mass_unit=args.mass_unit, volume_unit=args.volume_unit)
    if args.json:
        _print_json(res)
        return EXIT_OK
    if res["compound"]:
        print("Compound:         %s %s (CAS %s)" % (
            res["compound"]["compound_id"], res["compound"]["name"], res["compound"]["cas_number"]))
    print("Molecular weight: %s g/mol  (%s)" % (res["molecular_weight_g_mol"], res["molecular_weight_source"]))
    print("Mass / volume:    %s %s / %s %s" % (res["mass"], res["mass_unit"], res["volume"], res["volume_unit"]))
    print("Concentration:    %s mM  = %s uM  = %s M" % (
        res["concentration_mM"], res["concentration_uM"], res["concentration_M"]))
    print("Formula: %s" % res["formula"])
    for n in res["notes"]:
        print("Note: %s" % n)
    return EXIT_OK


def _cmd_check(args: argparse.Namespace) -> int:
    spec: Optional[Dict[str, Any]] = None
    if args.spec:
        with open(args.spec, "r", encoding="utf-8") as fh:
            spec = json.load(fh)
        if not isinstance(spec, dict):
            raise ValueError("spec file must be a JSON object")
    records = load_batch_file(args.file)
    reports = [check_coa(r, spec=spec) for r in records]
    if args.json:
        _print_json(reports if len(reports) > 1 else reports[0])
    else:
        print("\n\n".join(format_report(r) for r in reports))
    if any(r["overall_status"] == FAIL for r in reports):
        return EXIT_AUDIT_FAIL
    return EXIT_OK


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="peptide-coa",
        description="Peptide / NAD+ raw-material reference lookup, net peptide content and molarity "
                    "calculations, and B2B COA incoming-lot checks. For B2B cosmetic and research "
                    "raw-material documentation only; not for medical use.",
    )
    p.add_argument("--version", action="version", version="peptide-coa %s" % __version__)
    sub = p.add_subparsers(dest="command", required=True)

    def js(sp: argparse.ArgumentParser) -> None:
        sp.add_argument("--json", action="store_true", help="machine-readable JSON output")

    s = sub.add_parser("lookup", help="look up a compound by name/INCI, alias, CAS, PubChem CID or record ID")
    s.add_argument("query", nargs="+")
    js(s)
    s.set_defaults(func=_cmd_lookup)

    s = sub.add_parser("list", help="list the 14 reference compounds (or --coa-fields for the COA schema)")
    s.add_argument("--coa-fields", action="store_true", help="list the 10 COA QC verification fields instead")
    js(s)
    s.set_defaults(func=_cmd_list)

    s = sub.add_parser("calc-npc", help="net peptide content and powder weighing calculation")
    s.add_argument("--target", help="target active peptide mass")
    s.add_argument("--powder-mass", help="inverse mode: powder mass already weighed; reports active peptide content")
    s.add_argument("--unit", default="mg", help="mass unit: ug, mg (default), g, kg")
    s.add_argument("--purity", help="HPLC purity %%")
    s.add_argument("--water", help="water content %%")
    s.add_argument("--salt", help="residual salt/counterion %% (default 0 if omitted)")
    s.add_argument("--npc", help="known net peptide content %% (instead of purity/water/salt)")
    js(s)
    s.set_defaults(func=_cmd_npc)

    s = sub.add_parser("calc-conc", help="molar concentration (mM / uM) from mass and volume")
    g = s.add_mutually_exclusive_group(required=True)
    g.add_argument("--compound", help="compound name, alias, CAS or CID (uses bundled PubChem MW)")
    g.add_argument("--mw", help="custom molecular weight in g/mol")
    s.add_argument("--mass", help="mass of substance")
    s.add_argument("--mass-unit", default="mg", help="ug, mg (default), g, kg")
    s.add_argument("--volume", required=True, help="volume of solution")
    s.add_argument("--volume-unit", default="mL", help="uL, mL (default), L")
    s.add_argument("--target", help="reverse mode: target concentration; reports mass needed")
    s.add_argument("--target-unit", default="mM", help="M, mM (default), uM")
    js(s)
    s.set_defaults(func=_cmd_conc)

    s = sub.add_parser("check-coa", help="audit a batch COA file (JSON or CSV)")
    s.add_argument("file")
    s.add_argument("--spec", help="JSON file with agreed specification limits")
    js(s)
    s.set_defaults(func=_cmd_check)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (CalculationError, ValueError) as exc:
        if getattr(args, "json", False):
            _print_json({"error": str(exc)})
        else:
            print("Error: %s" % exc, file=sys.stderr)
        return EXIT_INPUT_ERROR
    except FileNotFoundError as exc:
        print("Error: file not found: %s" % exc.filename, file=sys.stderr)
        return EXIT_INPUT_ERROR
    except json.JSONDecodeError as exc:
        print("Error: invalid JSON: %s" % exc, file=sys.stderr)
        return EXIT_INPUT_ERROR


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
