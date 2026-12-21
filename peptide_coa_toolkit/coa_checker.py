"""B2B certificate-of-analysis (COA) incoming-lot checker.

Checks a batch record (JSON or CSV) against the bundled 10-field COA QC
verification schema and reports PASS / WARN / FAIL per field with reasons.

Principles
----------
* The tool contains **no universal acceptance limits**. Numeric limits are only
  applied when the buyer's own agreed specification is supplied (``spec``).
  Without a spec, a present value is reported, not judged.
* Missing-field severity follows the schema's own hold/query triggers.
* Every result is a documentation check; it does not replace laboratory testing.
"""
from __future__ import annotations

import csv
import datetime as _dt
import io
import json
import re
from decimal import Decimal, InvalidOperation
from typing import Any, Dict, List, Optional, Tuple

from .lookup import (
    cas_check_digit_valid,
    find_by_cas,
    load_coa_schema,
    lookup,
)

PASS, WARN, FAIL = "PASS", "WARN", "FAIL"
_RANK = {PASS: 0, WARN: 1, FAIL: 2}

# Peptide vs non-peptide classification is taken from the dataset 'category' field.


def _blank(v: Any) -> bool:
    if v is None:
        return True
    if isinstance(v, str) and v.strip().lower() in ("", "n/a", "na", "-", "none", "null", "not reported", "nr"):
        return True
    return False


def _num(v: Any) -> Optional[Decimal]:
    """Parse a numeric value, tolerating a trailing % and surrounding text like '>= 98'."""
    if isinstance(v, bool) or v is None:
        return None
    if isinstance(v, (int, float, Decimal)):
        d = Decimal(str(v))
        return d if d.is_finite() else None
    s = str(v).strip().replace(",", ".") if re.match(r"^\s*\d+,\d+\s*%?\s*$", str(v)) else str(v).strip()
    m = re.match(r"^[>=<~\s]*([+-]?\d+(?:\.\d+)?)\s*%?", s)
    if not m:
        return None
    try:
        return Decimal(m.group(1))
    except InvalidOperation:
        return None


def _norm_key(k: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(k).strip().lower()).strip("_")


# Accepted input keys (normalised) -> canonical key
ALIASES = {
    "product_name": ["product_name", "product", "name", "inci", "inci_name", "product_inci_name", "sequence"],
    "cas_number": ["cas_number", "cas", "cas_no", "cas_rn"],
    "lot_number": ["lot_number", "lot", "batch", "batch_number", "lot_no", "batch_no", "lot_batch_no"],
    "label_lot_number": ["label_lot_number", "label_lot", "container_lot", "container_label_lot"],
    "packing_list_lot_number": ["packing_list_lot_number", "packing_list_lot"],
    "ms_identity": ["ms_identity", "ms", "molecular_identity", "identity", "ms_result", "mass_spec"],
    "observed_mass": ["observed_mass", "observed_mass_da", "ms_observed_mass"],
    "hplc_purity": ["hplc_purity", "hplc", "purity", "chromatographic_purity", "hplc_purity_pct", "purity_hplc"],
    "hplc_method_or_wavelength": ["hplc_method_or_wavelength", "hplc_method", "detection_wavelength", "wavelength"],
    "chromatogram_attached": ["chromatogram_attached", "chromatogram"],
    "net_peptide_content": ["net_peptide_content", "npc", "net_peptide_content_pct"],
    "assay": ["assay", "assay_pct", "content_assay"],
    "assay_basis": ["assay_basis", "basis", "reporting_basis"],
    "water_content": ["water_content", "water", "moisture", "water_content_pct", "residual_moisture"],
    "counterion": ["counterion", "salt_form", "counterion_salt_form", "counter_ion"],
    "residual_solvents_tfa": ["residual_solvents_tfa", "residual_solvents", "residual_solvent", "tfa", "tfa_content"],
    "appearance": ["appearance", "physical_appearance"],
    "test_date": ["test_date", "date_of_analysis", "analysis_date", "manufacture_date", "manufacturing_date"],
    "retest_or_expiry_date": ["retest_or_expiry_date", "retest_date", "expiry_date", "expiry", "expiration_date", "shelf_life"],
    "storage": ["storage", "storage_conditions", "storage_condition"],
    "issuing_lab": ["issuing_lab", "laboratory", "lab", "issued_by", "qc_lab"],
    "signature": ["signature", "signed_by", "approved_by", "authorised_by", "authorized_by", "qc_signature"],
    "purchase_order_name": ["purchase_order_name", "ordered_product", "po_product_name"],
}
_ALIAS_LOOKUP = {a: canon for canon, al in ALIASES.items() for a in al}


def normalise_record(raw: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    unknown: Dict[str, Any] = {}
    for k, v in raw.items():
        nk = _norm_key(k)
        canon = _ALIAS_LOOKUP.get(nk)
        if canon is None:
            unknown[k] = v
        elif canon not in out or _blank(out[canon]):
            out[canon] = v
    if unknown:
        out["_unmapped_fields"] = unknown
    return out


def load_batch_file(path: str) -> List[Dict[str, Any]]:
    """Load batch records from a .json or .csv file.

    JSON: an object, a list of objects, or {"batches": [...]}. A top-level
    "spec" object is returned attached under key "_spec" on each record.
    CSV: wide format (one row per batch, one column per field) or long format
    (columns ``field,value`` for a single batch).
    """
    with open(path, "r", encoding="utf-8-sig") as fh:
        text = fh.read()
    spec = None
    if path.lower().endswith(".json") or text.lstrip()[:1] in ("{", "["):
        data = json.loads(text)
        if isinstance(data, dict) and "batches" in data:
            spec = data.get("spec")
            data = data["batches"]
        elif isinstance(data, dict) and "spec" in data and isinstance(data.get("spec"), dict):
            spec = data.pop("spec")
            if "coa" in data and isinstance(data["coa"], dict):
                data = data["coa"]
        records = data if isinstance(data, list) else [data]
    else:
        rows = list(csv.reader(io.StringIO(text)))
        rows = [r for r in rows if any(c.strip() for c in r)]
        if not rows:
            raise ValueError("empty CSV file")
        header = [_norm_key(h) for h in rows[0]]
        if len(header) == 2 and header[0] in ("field", "parameter", "key") and header[1] in ("value", "result"):
            records = [{r[0]: (r[1] if len(r) > 1 else "") for r in rows[1:]}]
        else:
            records = [dict(zip(rows[0], r)) for r in rows[1:]]
    out = []
    for rec in records:
        if not isinstance(rec, dict):
            raise ValueError("each batch record must be an object")
        rec = dict(rec)
        if spec is not None:
            rec["_spec"] = spec
        out.append(rec)
    if not out:
        raise ValueError("no batch records found")
    return out


def _identify(rec: Dict[str, Any]) -> Tuple[Optional[Dict[str, Any]], List[Dict[str, Any]]]:
    cas = rec.get("cas_number")
    if not _blank(cas):
        c = find_by_cas(str(cas))
        if c:
            return c, [c]
    name = rec.get("product_name")
    if not _blank(name):
        hits = lookup(str(name))
        if len(hits) == 1:
            return hits[0], hits
        return None, hits
    return None, []


def _is_peptide(compound: Optional[Dict[str, Any]], rec: Dict[str, Any]) -> Optional[bool]:
    if compound is None:
        return None
    cat = compound.get("category", "").lower()
    if "copper peptide" in cat:
        return True
    if "peptide" in cat:
        return True
    return False


def _date(v: Any) -> Optional[_dt.date]:
    s = str(v).strip()
    try:
        return _dt.date.fromisoformat(s[:10])
    except ValueError:
        return None


class _Report:
    def __init__(self) -> None:
        self.fields: List[Dict[str, Any]] = []

    def add(self, check_id: str, name: str, status: str, message: str, schema_id: Optional[str] = None,
            value: Any = None) -> None:
        self.fields.append({
            "check": check_id,
            "schema_field": schema_id,
            "name": name,
            "status": status,
            "value": None if value is None else (value if isinstance(value, (str, int, float, bool)) else str(value)),
            "message": message,
        })


def _pct_check(rep: _Report, check_id: str, schema_id: str, name: str, value: Any,
               spec: Dict[str, Any], min_key: Optional[str], max_key: Optional[str]) -> Optional[Decimal]:
    n = _num(value)
    if n is None:
        rep.add(check_id, name, FAIL, "%s is not numeric: %r" % (name, value), schema_id, value)
        return None
    if n < 0 or n > 100:
        rep.add(check_id, name, FAIL, "%s = %s %% is outside 0-100 %%" % (name, n), schema_id, value)
        return None
    if n == 0:
        rep.add(check_id, name, FAIL, "%s is 0 %%" % name, schema_id, value)
        return n
    msgs = []
    status = PASS
    if min_key and not _blank(spec.get(min_key)):
        lim = _num(spec.get(min_key))
        if lim is None:
            status = WARN
            msgs.append("spec %s is not numeric" % min_key)
        elif n < lim:
            rep.add(check_id, name, FAIL, "%s = %s %% is below agreed minimum %s %%" % (name, n, lim), schema_id, value)
            return n
        else:
            msgs.append("meets agreed minimum %s %%" % lim)
    if max_key and not _blank(spec.get(max_key)):
        lim = _num(spec.get(max_key))
        if lim is None:
            status = WARN
            msgs.append("spec %s is not numeric" % max_key)
        elif n > lim:
            rep.add(check_id, name, FAIL, "%s = %s %% is above agreed maximum %s %%" % (name, n, lim), schema_id, value)
            return n
        else:
            msgs.append("within agreed maximum %s %%" % lim)
    if not msgs:
        msgs.append("reported; no agreed limit supplied, value not judged")
    rep.add(check_id, name, status, "%s = %s %%: %s" % (name, n, "; ".join(msgs)), schema_id, value)
    return n


def check_coa(record: Dict[str, Any], spec: Optional[Dict[str, Any]] = None,
              today: Optional[_dt.date] = None) -> Dict[str, Any]:
    """Audit one batch record and return a structured report."""
    if not isinstance(record, dict):
        raise ValueError("batch record must be a dict")
    spec = dict(spec or record.get("_spec") or {})
    today = today or _dt.date.today()
    raw = {k: v for k, v in record.items() if not str(k).startswith("_")}
    rec = normalise_record(raw)
    rep = _Report()
    schema = {f["field_id"]: f for f in load_coa_schema()}

    compound, candidates = _identify(rec)
    peptide = _is_peptide(compound, rec)

    # 1. Product name / INCI (COA-01) and CAS (COA-02) -- brief item "CAS/INCI"
    name = rec.get("product_name")
    if _blank(name):
        rep.add("INCI", "Product / INCI name", FAIL, "product / INCI name missing", "COA-01")
    else:
        po = rec.get("purchase_order_name") or spec.get("product_name")
        if not _blank(po):
            a = re.sub(r"[^a-z0-9]", "", str(name).lower())
            b = re.sub(r"[^a-z0-9]", "", str(po).lower())
            if b and b not in a and a not in b:
                rep.add("INCI", "Product / INCI name", FAIL,
                        "COA name %r differs from ordered product %r" % (name, po), "COA-01", name)
            else:
                rep.add("INCI", "Product / INCI name", PASS, "name consistent with ordered product", "COA-01", name)
        elif compound is not None:
            rep.add("INCI", "Product / INCI name", PASS,
                    "matches reference record %s (%s)" % (compound["compound_id"], compound["common_or_inci_name"]),
                    "COA-01", name)
        elif len(candidates) > 1:
            rep.add("INCI", "Product / INCI name", WARN,
                    "name matches more than one reference record (%s); confirm with CAS"
                    % ", ".join(c["compound_id"] for c in candidates), "COA-01", name)
        else:
            rep.add("INCI", "Product / INCI name", WARN,
                    "name not found in the 14-compound reference set; verify manually", "COA-01", name)

    cas = rec.get("cas_number")
    if _blank(cas):
        rep.add("CAS", "CAS Registry Number", FAIL, "CAS number missing", "COA-02")
    elif not re.match(r"^\d{2,7}-\d{2}-\d$", str(cas).strip()):
        rep.add("CAS", "CAS Registry Number", FAIL, "CAS number %r is malformed (expected NN..N-NN-N)" % cas, "COA-02", cas)
    elif not cas_check_digit_valid(str(cas)):
        rep.add("CAS", "CAS Registry Number", FAIL, "CAS number %s has an invalid check digit" % cas, "COA-02", cas)
    else:
        by_cas = find_by_cas(str(cas))
        name_hits = lookup(str(name)) if not _blank(name) else []
        if by_cas and name_hits and by_cas["compound_id"] not in [h["compound_id"] for h in name_hits]:
            rep.add("CAS", "CAS Registry Number", FAIL,
                    "CAS %s belongs to %s but the name points to %s"
                    % (cas, by_cas["common_or_inci_name"], " / ".join(h["common_or_inci_name"] for h in name_hits)),
                    "COA-02", cas)
        elif by_cas:
            rep.add("CAS", "CAS Registry Number", PASS, "CAS %s matches reference record %s" % (cas, by_cas["compound_id"]), "COA-02", cas)
        elif name_hits and len(name_hits) == 1 and _blank(find_by_cas(str(cas))):
            rep.add("CAS", "CAS Registry Number", WARN,
                    "check digit valid, but CAS %s differs from reference CAS %s for %s; salt, hydrate or complex "
                    "forms can carry different CAS numbers, confirm the stated form"
                    % (cas, name_hits[0]["cas_number"], name_hits[0]["common_or_inci_name"]), "COA-02", cas)
        else:
            rep.add("CAS", "CAS Registry Number", PASS if not name_hits else WARN,
                    "check digit valid; CAS not in the 14-compound reference set", "COA-02", cas)

    # 2. Lot / batch number (COA-03)
    lot = rec.get("lot_number")
    if _blank(lot):
        rep.add("LOT", "Lot / batch number", FAIL, "lot / batch number missing", "COA-03")
    else:
        mism = []
        for key, label in (("label_lot_number", "container label"), ("packing_list_lot_number", "packing list")):
            other = rec.get(key)
            if not _blank(other) and str(other).strip().upper() != str(lot).strip().upper():
                mism.append("%s lot %r" % (label, other))
        if mism:
            rep.add("LOT", "Lot / batch number", FAIL,
                    "COA lot %r differs from %s" % (lot, ", ".join(mism)), "COA-03", lot)
        else:
            rep.add("LOT", "Lot / batch number", PASS, "lot number present" + (
                " and consistent with provided label/packing list" if any(
                    not _blank(rec.get(k)) for k in ("label_lot_number", "packing_list_lot_number")) else
                "; compare with container label and packing list"), "COA-03", lot)

    # 3. MS identity (COA-04)
    ms = rec.get("ms_identity")
    obs = rec.get("observed_mass")
    if _blank(ms) and _blank(obs):
        rep.add("MS", "MS identity", WARN, "no molecular identity (MS) data supplied; " + schema["COA-04"]["hold_query_trigger"], "COA-04")
    else:
        txt = " ".join(str(x) for x in (ms, obs) if not _blank(x))
        low = txt.lower()
        if any(w in low for w in ("not consistent", "inconsistent", "fail", "mismatch", "does not match", "not conform")):
            rep.add("MS", "MS identity", FAIL, "MS identity reported as not consistent: %s" % txt, "COA-04", txt)
        else:
            observed = _num(obs) if not _blank(obs) else None
            if observed is None:
                m = re.search(r"(\d{2,5}(?:\.\d+)?)", str(ms) if not _blank(ms) else "")
                observed = Decimal(m.group(1)) if m else None
            ref_c = compound
            if observed is not None and ref_c is not None:
                ref_mw = Decimal(ref_c["molecular_weight_g_mol"])
                diff = abs(observed - ref_mw)
                tol = _num(spec.get("ms_tolerance_da")) or Decimal("1.0")
                # also compare against common ion forms [M+H]+ / [M-H]- within tolerance
                diffs = [diff, abs(observed - (ref_mw + 1)), abs(observed - (ref_mw - 1)), abs(observed - ref_mw / 2)]
                if min(diffs) <= tol:
                    rep.add("MS", "MS identity", PASS,
                            "observed mass %s consistent with reference MW %s of %s (tolerance %s Da; also checks [M+H]/[M-H] and doubly charged)"
                            % (observed, ref_mw, ref_c["compound_id"], tol), "COA-04", txt)
                else:
                    rep.add("MS", "MS identity", WARN,
                            "observed mass %s differs from reference MW %s of %s by %s Da; salt/complex forms differ, compare with the theoretical mass of the stated form"
                            % (observed, ref_mw, ref_c["compound_id"], _round2(diff)), "COA-04", txt)
            elif any(w in low for w in ("consistent", "conform", "pass", "match", "identical")):
                rep.add("MS", "MS identity", PASS, "MS identity reported as consistent: %s" % txt, "COA-04", txt)
            else:
                rep.add("MS", "MS identity", WARN, "MS data present but cannot be compared automatically: %s" % txt, "COA-04", txt)

    # 4. HPLC purity (COA-05)
    hp = rec.get("hplc_purity")
    hplc_val = None
    if _blank(hp):
        rep.add("HPLC", "HPLC purity", WARN, "HPLC purity not reported", "COA-05")
    else:
        hplc_val = _pct_check(rep, "HPLC", "COA-05", "HPLC purity", hp, spec, "hplc_purity_min", None)
        if rep.fields[-1]["status"] == PASS and _blank(rec.get("hplc_method_or_wavelength")) and _blank(rec.get("chromatogram_attached")):
            rep.fields[-1]["status"] = WARN
            rep.fields[-1]["message"] += "; no method/detection wavelength or chromatogram indicated"

    # 5. Net peptide content (COA-06) / assay (COA-07)
    npc = rec.get("net_peptide_content")
    assay = rec.get("assay")
    npc_val = None
    if not _blank(npc):
        npc_val = _pct_check(rep, "NPC", "COA-06", "Net peptide content", npc, spec, "net_peptide_content_min", None)
    elif not _blank(assay):
        _pct_check(rep, "NPC", "COA-07", "Assay", assay, spec, "assay_min", None)
        if rep.fields[-1]["status"] == PASS and _blank(rec.get("assay_basis")) and peptide is False:
            rep.fields[-1]["status"] = WARN
            rep.fields[-1]["message"] += "; assay basis / salt form not stated"
    else:
        if peptide is False:
            rep.add("NPC", "Assay (non-peptide)", WARN, "assay not reported; " + schema["COA-07"]["hold_query_trigger"], "COA-07")
        else:
            rep.add("NPC", "Net peptide content", WARN,
                    "net peptide content not reported (HPLC purity is not net peptide content)", "COA-06")
    if npc_val is not None and hplc_val is not None and npc_val == hplc_val:
        rep.add("NPC_VS_HPLC", "NPC vs HPLC purity", WARN,
                "net peptide content equals HPLC purity (%s %%); confirm NPC was measured independently and not copied from HPLC" % npc_val,
                "COA-06")

    # 6. Water content (COA-08)
    wc = rec.get("water_content")
    if _blank(wc):
        rep.add("WATER", "Water content", WARN, "water content not reported; " + schema["COA-08"]["hold_query_trigger"], "COA-08")
    else:
        _pct_check(rep, "WATER", "COA-08", "Water content", wc, spec, None, "water_content_max")

    # 7. Residual solvents / TFA -> counterion / salt form (COA-09)
    ci = rec.get("counterion")
    rs = rec.get("residual_solvents_tfa")
    if _blank(ci) and _blank(rs):
        rep.add("SALT", "Counterion / salt form (residual solvents / TFA)", WARN,
                "counterion / salt form not declared; " + schema["COA-09"]["hold_query_trigger"], "COA-09")
    else:
        val = "; ".join(str(x) for x in (ci, rs) if not _blank(x))
        exp = spec.get("counterion")
        if not _blank(exp) and not _blank(ci) and str(exp).strip().lower() not in str(ci).strip().lower():
            rep.add("SALT", "Counterion / salt form (residual solvents / TFA)", FAIL,
                    "counterion %r differs from agreed %r" % (ci, exp), "COA-09", val)
        elif not _blank(rs) and not _blank(spec.get("residual_solvent_max")) and _num(rs) is not None:
            lim = _num(spec.get("residual_solvent_max"))
            if _num(rs) > lim:
                rep.add("SALT", "Counterion / salt form (residual solvents / TFA)", FAIL,
                        "residual solvent/TFA %s %% above agreed maximum %s %%" % (_num(rs), lim), "COA-09", val)
            else:
                rep.add("SALT", "Counterion / salt form (residual solvents / TFA)", PASS,
                        "declared: %s; residual within agreed maximum %s %%" % (val, lim), "COA-09", val)
        else:
            rep.add("SALT", "Counterion / salt form (residual solvents / TFA)", PASS, "declared: %s" % val, "COA-09", val)

    # 8. Appearance (part of COA-10)
    ap = rec.get("appearance")
    if _blank(ap):
        rep.add("APPEAR", "Appearance", WARN, "appearance not reported", "COA-10")
    else:
        exp = spec.get("appearance")
        if not _blank(exp) and str(exp).strip().lower() not in str(ap).strip().lower():
            rep.add("APPEAR", "Appearance", WARN,
                    "appearance %r does not contain agreed description %r; review visually" % (ap, exp), "COA-10", ap)
        else:
            rep.add("APPEAR", "Appearance", PASS, "appearance reported: %s" % ap, "COA-10", ap)

    # 9. Storage / expiry / dates (part of COA-10)
    storage = rec.get("storage")
    rt = rec.get("retest_or_expiry_date")
    td = rec.get("test_date")
    problems = []
    fails = []
    if _blank(storage):
        problems.append("storage conditions missing")
    if _blank(rt):
        problems.append("retest/expiry date missing")
    else:
        d = _date(rt)
        if d is None:
            problems.append("retest/expiry date %r is not ISO 8601 (YYYY-MM-DD)" % rt)
        elif d < today:
            fails.append("retest/expiry date %s has passed (check date %s)" % (d.isoformat(), today.isoformat()))
    if not _blank(td) and _date(td) is None:
        problems.append("test date %r is not ISO 8601 (YYYY-MM-DD)" % td)
    elif _blank(td):
        problems.append("test date missing")
    if fails:
        rep.add("STORAGE", "Storage / dates / expiry", FAIL, "; ".join(fails + problems), "COA-10", rt)
    elif problems:
        rep.add("STORAGE", "Storage / dates / expiry", WARN, "; ".join(problems), "COA-10", rt)
    else:
        rep.add("STORAGE", "Storage / dates / expiry", PASS,
                "storage, test date and retest/expiry date reported; retest/expiry %s not passed" % _date(rt).isoformat(), "COA-10", rt)

    # 10. Issuing lab / signature (documentation completeness)
    lab = rec.get("issuing_lab")
    sig = rec.get("signature")
    miss = [n for n, v in (("issuing laboratory", lab), ("signature/approval", sig)) if _blank(v)]
    if miss:
        rep.add("ISSUER", "Issuing lab / signature", WARN, "%s missing" % " and ".join(miss), None,
                "; ".join(str(x) for x in (lab, sig) if not _blank(x)) or None)
    else:
        rep.add("ISSUER", "Issuing lab / signature", PASS, "issued by %s, signed/approved by %s" % (lab, sig), None,
                "%s; %s" % (lab, sig))

    overall = PASS
    for f in rep.fields:
        if _RANK[f["status"]] > _RANK[overall]:
            overall = f["status"]
    counts = {s: sum(1 for f in rep.fields if f["status"] == s) for s in (PASS, WARN, FAIL)}
    return {
        "lot_number": None if _blank(lot) else str(lot),
        "product_name": None if _blank(name) else str(name),
        "reference_compound": None if compound is None else {
            "compound_id": compound["compound_id"],
            "name": compound["common_or_inci_name"],
            "cas_number": compound["cas_number"],
            "pubchem_cid": compound["pubchem_cid"],
            "molecular_weight_g_mol": compound["molecular_weight_g_mol"],
        },
        "overall_status": overall,
        "counts": counts,
        "checks": rep.fields,
        "missing_or_flagged": [f["name"] for f in rep.fields if f["status"] != PASS],
        "spec_applied": spec or None,
        "unmapped_fields": rec.get("_unmapped_fields") or None,
        "disclaimer": "Documentation check for B2B cosmetic and research raw materials; not a laboratory test and not for medical use.",
    }


def _round2(d: Decimal) -> str:
    return format(d.quantize(Decimal("0.01")), "f")


def check_file(path: str, spec: Optional[Dict[str, Any]] = None) -> List[Dict[str, Any]]:
    return [check_coa(r, spec=spec) for r in load_batch_file(path)]


def format_report(report: Dict[str, Any]) -> str:
    lines = []
    lines.append("COA audit: %s | lot: %s" % (report.get("product_name") or "(no product name)", report.get("lot_number") or "(missing)"))
    ref = report.get("reference_compound")
    if ref:
        lines.append("Reference: %s %s | CAS %s | PubChem CID %s | MW %s g/mol" % (
            ref["compound_id"], ref["name"], ref["cas_number"], ref["pubchem_cid"], ref["molecular_weight_g_mol"]))
    c = report["counts"]
    lines.append("Overall: %s  (PASS %d / WARN %d / FAIL %d)" % (report["overall_status"], c[PASS], c[WARN], c[FAIL]))
    lines.append("-" * 78)
    for f in report["checks"]:
        lines.append("[%-4s] %-44s %s" % (f["status"], f["name"], f["message"]))
    if report.get("unmapped_fields"):
        lines.append("Unmapped input fields (ignored): %s" % ", ".join(report["unmapped_fields"]))
    lines.append("-" * 78)
    lines.append(report["disclaimer"])
    return "\n".join(lines)
