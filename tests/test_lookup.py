import hashlib
import os
import unittest

from peptide_coa_toolkit import lookup as L
from peptide_coa_toolkit.lookup import cas_check_digit_valid, list_compounds, load_coa_schema, lookup, resolve_one

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_DATA = os.path.join(HERE, "..", "peptide_coa_toolkit", "data")
SRC = "/workspace/backlink-bot/2026-12-21/zenodo-dataset"

EXPECTED = {
    "FD-REF-001": ("89030-95-5", "71587328", "402.92"),
    "FD-REF-002": ("49557-75-7", "73587", "340.38"),
    "FD-REF-003": ("616204-22-9", "71587772", "887.0"),
    "FD-REF-004": ("214047-00-4", "9897237", "802.1"),
    "FD-REF-005": ("147732-56-7", "10231864", "578.8"),
    "FD-REF-006": ("221227-05-0", "10078408", "694.9"),
    "FD-REF-007": ("305-84-0", "439224", "226.23"),
    "FD-REF-008": ("53-84-9", "5892", "663.4"),
    "FD-REF-009": ("70-18-8", "124886", "307.33"),
    "FD-REF-010": ("820959-17-9", "11620163", "492.5"),
    "FD-REF-011": ("885024-94-2", "16129319", "582.6"),
    "FD-REF-012": ("64963-01-5", "10099522", "569.6"),
    "FD-REF-013": ("1094-61-7", "14180", "334.22"),
    "FD-REF-014": ("58-68-4", "439153", "665.4"),
}


def ids(hits):
    return [h["compound_id"] for h in hits]


class DataIntegrityTests(unittest.TestCase):
    def test_bundled_files_identical_to_verified_source(self):
        if not os.path.isdir(SRC):
            self.skipTest("source dataset not present")
        for name in ("peptide_nad_raw_material_reference_v1.json", "coa_qc_verification_schema_v1.csv"):
            with open(os.path.join(SRC, name), "rb") as a, open(os.path.join(PKG_DATA, name), "rb") as b:
                self.assertEqual(hashlib.sha256(a.read()).hexdigest(), hashlib.sha256(b.read()).hexdigest(), name)

    def test_fourteen_compounds_and_values(self):
        rows = list_compounds()
        self.assertEqual(len(rows), 14)
        for r in rows:
            self.assertEqual((r["cas_number"], r["pubchem_cid"], r["molecular_weight_g_mol"]), EXPECTED[r["compound_id"]])

    def test_all_reference_cas_check_digits_valid(self):
        for r in list_compounds():
            self.assertTrue(cas_check_digit_valid(r["cas_number"]), r["cas_number"])

    def test_schema_has_ten_fields(self):
        s = load_coa_schema()
        self.assertEqual([f["field_id"] for f in s], ["COA-%02d" % i for i in range(1, 11)])


class LookupTests(unittest.TestCase):
    def test_by_cas(self):
        self.assertEqual(ids(lookup("49557-75-7")), ["FD-REF-002"])

    def test_by_cid(self):
        self.assertEqual(ids(lookup("73587")), ["FD-REF-002"])
        self.assertEqual(ids(lookup("CID 5892")), ["FD-REF-008"])
        self.assertEqual(ids(lookup("cid:14180")), ["FD-REF-013"])

    def test_by_record_id(self):
        self.assertEqual(ids(lookup("fd-ref-012")), ["FD-REF-012"])

    def test_by_inci_and_alias(self):
        self.assertEqual(ids(lookup("Copper Tripeptide-1")), ["FD-REF-001"])
        self.assertEqual(ids(lookup("GHK-Cu")), ["FD-REF-001"])
        self.assertEqual(ids(lookup("ghk cu")), ["FD-REF-001"])
        self.assertEqual(ids(lookup("GHK")), ["FD-REF-002"])
        self.assertEqual(ids(lookup("Argireline")), ["FD-REF-003"])
        self.assertEqual(ids(lookup("acetyl hexapeptide-3")), ["FD-REF-003"])
        self.assertEqual(ids(lookup("NMN")), ["FD-REF-013"])
        self.assertEqual(ids(lookup("NAD+")), ["FD-REF-008"])
        self.assertEqual(ids(lookup("glutathione")), ["FD-REF-009"])

    def test_partial_ambiguous(self):
        self.assertEqual(sorted(ids(lookup("tripeptide"))), ["FD-REF-001", "FD-REF-002", "FD-REF-005"])
        with self.assertRaises(ValueError):
            resolve_one("tripeptide")

    def test_no_match(self):
        self.assertEqual(lookup("aspirin"), [])
        with self.assertRaises(ValueError):
            resolve_one("aspirin")

    def test_empty_query(self):
        for q in ("", "   ", None):
            with self.assertRaises(ValueError):
                lookup(q)

    def test_short_partial_not_matched(self):
        self.assertEqual(lookup("zz"), [])

    def test_exact_only(self):
        self.assertEqual(lookup("tripep", partial=False), [])

    def test_record_contains_notes(self):
        r = resolve_one("GHK")
        for k in ("typical_counterion_or_salt_notes", "typical_physical_form", "molecular_weight_basis", "aliases"):
            self.assertIn(k, r)

    def test_cas_check_digit(self):
        self.assertTrue(cas_check_digit_valid("50-00-0"))
        self.assertFalse(cas_check_digit_valid("50-00-1"))
        self.assertFalse(cas_check_digit_valid("abc"))
        self.assertFalse(cas_check_digit_valid("49557757"))


if __name__ == "__main__":
    unittest.main()
