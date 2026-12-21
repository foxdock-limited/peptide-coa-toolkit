"""Compound lookup over the bundled, PubChem-verified reference dataset.

The reference data (14 records) is copied byte-for-byte from the FoxDock Limited
open reference dataset (CC-BY-4.0). No chemical constant in this module is
computed or invented; values are returned exactly as stored.
"""
from __future__ import annotations

import csv
import io
import json
import re
from importlib import resources
from typing import Any, Dict, List, Optional

REFERENCE_FILE = "peptide_nad_raw_material_reference_v1.json"
SCHEMA_FILE = "coa_qc_verification_schema_v1.csv"

_CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")


def _data_text(name: str) -> str:
    return resources.files(__package__ + ".data").joinpath(name).read_text(encoding="utf-8")


def load_dataset() -> Dict[str, Any]:
    """Return the full bundled reference dataset (metadata, compounds, COA fields)."""
    return json.loads(_data_text(REFERENCE_FILE))


def load_compounds() -> List[Dict[str, Any]]:
    return load_dataset()["compounds"]


def load_coa_schema() -> List[Dict[str, str]]:
    """Return the 10-field COA QC verification schema as a list of dicts."""
    text = _data_text(SCHEMA_FILE).replace("\r\n", "\n")
    return list(csv.DictReader(io.StringIO(text)))


def cas_check_digit_valid(cas: str) -> bool:
    """Validate the CAS Registry Number check digit (standard CAS algorithm)."""
    cas = str(cas).strip()
    if not _CAS_RE.match(cas):
        return False
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    total = sum(i * int(d) for i, d in enumerate(reversed(body), start=1))
    return total % 10 == check


def _norm(text: str) -> str:
    text = str(text).lower().strip()
    text = text.replace("\u03b2", "beta")
    text = re.sub(r"[\s_\-/,;:()\[\]{}+.]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def _aliases(compound: Dict[str, Any]) -> List[str]:
    """Names and aliases derived from the record's own name field.

    'Copper Tripeptide-1 (GHK-Cu; prezatide copper)' yields the full string,
    'Copper Tripeptide-1', 'GHK-Cu' and 'prezatide copper'.
    """
    raw = compound["common_or_inci_name"]
    out = [raw]
    m = re.match(r"^(.*?)\s*\((.*)\)\s*$", raw)
    if m:
        out.append(m.group(1))
        for part in m.group(2).split(";"):
            part = re.sub(r"^also listed as\s*", "", part.strip(), flags=re.I)
            if part:
                out.append(part)
    out.append(compound["compound_id"])
    return out


def _public(compound: Dict[str, Any]) -> Dict[str, Any]:
    rec = dict(compound)
    rec["aliases"] = _aliases(compound)[1:]
    rec["molecular_weight_basis"] = (
        "PubChem molecular weight for the stated formula; salt/complex forms as supplied "
        "may differ. Confirm the form on the lot COA."
    )
    return rec


def list_compounds() -> List[Dict[str, Any]]:
    """Return a compact list of all 14 reference compounds."""
    return [
        {
            "compound_id": c["compound_id"],
            "name": c["common_or_inci_name"],
            "cas_number": c["cas_number"],
            "pubchem_cid": c["pubchem_cid"],
            "molecular_formula": c["molecular_formula"],
            "molecular_weight_g_mol": c["molecular_weight_g_mol"],
        }
        for c in load_compounds()
    ]


def lookup(query: Any, partial: bool = True) -> List[Dict[str, Any]]:
    """Find reference compounds by name/INCI, alias, CAS number, PubChem CID or record ID.

    Returns a list of matching records (exact matches first). An empty list means
    no match. Raises ``ValueError`` for an empty query.
    """
    if query is None:
        raise ValueError("query must not be empty")
    q = str(query).strip()
    if not q:
        raise ValueError("query must not be empty")
    compounds = load_compounds()

    qid = re.sub(r"^cid\s*:?\s*", "", q, flags=re.I).strip()
    exact: List[Dict[str, Any]] = []
    for c in compounds:
        if qid == c["cas_number"] or qid == str(c["pubchem_cid"]) or q.upper() == c["compound_id"]:
            exact.append(c)
    if exact:
        return [_public(c) for c in exact]

    nq = _norm(q)
    for c in compounds:
        if any(_norm(a) == nq for a in _aliases(c)):
            exact.append(c)
    if exact or not partial:
        return [_public(c) for c in exact]

    if len(nq) < 3:
        return []
    hits = []
    for c in compounds:
        hay = " | ".join(_norm(a) for a in _aliases(c))
        if nq in hay:
            hits.append(c)
    return [_public(c) for c in hits]


def resolve_one(query: Any) -> Dict[str, Any]:
    """Return exactly one record, or raise ``ValueError`` if none or ambiguous."""
    hits = lookup(query)
    if not hits:
        raise ValueError("no reference compound matches %r (use 'list' to see the 14 records)" % (query,))
    if len(hits) > 1:
        names = "; ".join("%s %s" % (h["compound_id"], h["common_or_inci_name"]) for h in hits)
        raise ValueError("query %r is ambiguous: %s" % (query, names))
    return hits[0]


def find_by_cas(cas: str) -> Optional[Dict[str, Any]]:
    for c in load_compounds():
        if c["cas_number"] == str(cas).strip():
            return c
    return None
