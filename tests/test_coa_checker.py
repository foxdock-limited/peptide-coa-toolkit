import datetime as dt
import json
import os
import tempfile
import unittest

from peptide_coa_toolkit.coa_checker import check_coa, check_file, format_report, load_batch_file

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
EX = os.path.join(ROOT, "examples")
TODAY = dt.date(2026, 12, 21)


def load(name):
    with open(os.path.join(EX, name), encoding="utf-8") as fh:
        return json.load(fh)


def status_of(report, check):
    return [c["status"] for c in report["checks"] if c["check"] == check]


class ExampleTests(unittest.TestCase):
    def test_examples_marked_example_data(self):
        for n in ("sample_coa_valid.json", "sample_coa_missing_fields.json"):
            self.assertIn("EXAMPLE DATA", load(n)["_comment"])

    def test_valid_example_passes(self):
        r = check_coa(load("sample_coa_valid.json"), today=TODAY)
        self.assertEqual(r["overall_status"], "PASS", format_report(r))
        self.assertEqual(r["counts"]["PASS"], 11)
        self.assertEqual(r["reference_compound"]["compound_id"], "FD-REF-002")

    def test_missing_example_fails(self):
        r = check_coa(load("sample_coa_missing_fields.json"), today=TODAY)
        self.assertEqual(r["overall_status"], "FAIL")
        self.assertEqual(status_of(r, "CAS"), ["FAIL"])
        self.assertEqual(status_of(r, "LOT"), ["FAIL"])
        self.assertEqual(status_of(r, "MS"), ["WARN"])
        self.assertIn("Net peptide content", r["missing_or_flagged"])


class StatusTests(unittest.TestCase):
    def base(self):
        d = load("sample_coa_valid.json")
        d.pop("_comment")
        return d

    def test_warn_when_optional_missing(self):
        d = self.base()
        del d["net_peptide_content"]
        r = check_coa(d, today=TODAY)
        self.assertEqual(r["overall_status"], "WARN")
        self.assertEqual(status_of(r, "NPC"), ["WARN"])

    def test_missing_lot_fails(self):
        d = self.base()
        del d["lot_number"]
        self.assertEqual(status_of(check_coa(d, today=TODAY), "LOT"), ["FAIL"])

    def test_missing_product_name_fails(self):
        d = self.base()
        del d["product_name"]
        self.assertEqual(status_of(check_coa(d, today=TODAY), "INCI"), ["FAIL"])

    def test_cas_name_mismatch_fails(self):
        d = self.base()
        d["cas_number"] = "70-18-8"  # glutathione
        r = check_coa(d, today=TODAY)
        self.assertEqual(status_of(r, "CAS"), ["FAIL"])

    def test_malformed_cas_fails(self):
        d = self.base()
        d["cas_number"] = "49557757"
        self.assertEqual(status_of(check_coa(d, today=TODAY), "CAS"), ["FAIL"])

    def test_copper_vs_free_peptide_confusion(self):
        d = self.base()
        d["product_name"] = "Copper Tripeptide-1"
        d["cas_number"] = "49557-75-7"  # copper-free GHK
        self.assertEqual(status_of(check_coa(d, today=TODAY), "CAS"), ["FAIL"])

    def test_out_of_range_values_fail(self):
        for key, val in (("hplc_purity", "105%"), ("water_content", "-2"), ("net_peptide_content", "120"),
                         ("hplc_purity", "high")):
            d = self.base()
            d[key] = val
            with self.subTest(key=key, val=val):
                self.assertEqual(check_coa(d, today=TODAY)["overall_status"], "FAIL")

    def test_spec_limits(self):
        d = self.base()
        r = check_coa(d, spec={"hplc_purity_min": 99}, today=TODAY)
        self.assertEqual(status_of(r, "HPLC"), ["FAIL"])
        r = check_coa(d, spec={"hplc_purity_min": 98, "water_content_max": 5, "net_peptide_content_min": 80}, today=TODAY)
        self.assertEqual(r["overall_status"], "PASS", format_report(r))
        r = check_coa(d, spec={"water_content_max": 3}, today=TODAY)
        self.assertEqual(status_of(r, "WATER"), ["FAIL"])
        r = check_coa(d, spec={"net_peptide_content_min": 90}, today=TODAY)
        self.assertEqual(status_of(r, "NPC"), ["FAIL"])
        r = check_coa(d, spec={"counterion": "TFA"}, today=TODAY)
        self.assertEqual(status_of(r, "SALT"), ["FAIL"])

    def test_expired_fails(self):
        d = self.base()
        d["retest_or_expiry_date"] = "2026-01-01"
        self.assertEqual(status_of(check_coa(d, today=TODAY), "STORAGE"), ["FAIL"])

    def test_bad_date_format_warns(self):
        d = self.base()
        d["retest_or_expiry_date"] = "01/11/2028"
        self.assertEqual(status_of(check_coa(d, today=TODAY), "STORAGE"), ["WARN"])

    def test_ms_inconsistent_text_fails(self):
        d = self.base()
        d["ms_identity"] = "Not consistent with theoretical mass"
        self.assertEqual(status_of(check_coa(d, today=TODAY), "MS"), ["FAIL"])

    def test_ms_wrong_mass_warns(self):
        d = self.base()
        d["ms_identity"] = "observed 500.0 Da"
        self.assertEqual(status_of(check_coa(d, today=TODAY), "MS"), ["WARN"])

    def test_npc_equals_hplc_warns(self):
        d = self.base()
        d["net_peptide_content"] = d["hplc_purity"]
        self.assertEqual(status_of(check_coa(d, today=TODAY), "NPC_VS_HPLC"), ["WARN"])

    def test_non_peptide_uses_assay(self):
        d = self.base()
        d.update({"product_name": "NMN", "cas_number": "1094-61-7", "ms_identity": "observed 335.1 Da [M+H]+"})
        del d["net_peptide_content"]
        r = check_coa(d, today=TODAY)
        self.assertEqual(status_of(r, "NPC"), ["WARN"])
        self.assertEqual([c["schema_field"] for c in r["checks"] if c["check"] == "NPC"], ["COA-07"])
        d["assay"] = "99.1%"
        d["assay_basis"] = "as-is"
        r = check_coa(d, today=TODAY)
        self.assertEqual(r["overall_status"], "PASS", format_report(r))

    def test_alias_keys(self):
        d = {"Product Name": "Tripeptide-1", "CAS No": "49557-75-7", "Batch No": "L1", "HPLC Purity (%)": "99",
             "Detection wavelength": "220 nm"}
        r = check_coa(d, today=TODAY)
        self.assertEqual(status_of(r, "LOT"), ["PASS"])
        self.assertEqual(status_of(r, "CAS"), ["PASS"])

    def test_unmapped_fields_reported(self):
        d = self.base()
        d["colour_index"] = "x"
        self.assertIn("colour_index", check_coa(d, today=TODAY)["unmapped_fields"])

    def test_non_dict_rejected(self):
        with self.assertRaises(ValueError):
            check_coa([1, 2])

    def test_empty_record_fails(self):
        self.assertEqual(check_coa({}, today=TODAY)["overall_status"], "FAIL")


class FileLoadingTests(unittest.TestCase):
    def test_csv_wide_and_long(self):
        d = load("sample_coa_valid.json")
        d.pop("_comment")
        with tempfile.TemporaryDirectory() as tmp:
            wide = os.path.join(tmp, "wide.csv")
            with open(wide, "w", encoding="utf-8") as fh:
                fh.write(",".join(d) + "\n" + ",".join('"%s"' % v for v in d.values()) + "\n")
            long_ = os.path.join(tmp, "long.csv")
            with open(long_, "w", encoding="utf-8") as fh:
                fh.write("field,value\n" + "".join('%s,"%s"\n' % kv for kv in d.items()))
            for p in (wide, long_):
                reps = check_file(p)
                self.assertEqual(len(reps), 1)
                self.assertEqual(reps[0]["lot_number"], "EXAMPLE-LOT-0001")
                self.assertEqual(reps[0]["overall_status"], "PASS", format_report(reps[0]))

    def test_json_list_and_batches_wrapper(self):
        d = load("sample_coa_valid.json")
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "list.json")
            with open(p, "w", encoding="utf-8") as fh:
                json.dump([d, d], fh)
            self.assertEqual(len(load_batch_file(p)), 2)
            p2 = os.path.join(tmp, "wrap.json")
            with open(p2, "w", encoding="utf-8") as fh:
                json.dump({"spec": {"hplc_purity_min": 99}, "batches": [d]}, fh)
            reps = check_file(p2)
            self.assertEqual(reps[0]["overall_status"], "FAIL")

    def test_empty_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "e.csv")
            open(p, "w").close()
            with self.assertRaises(ValueError):
                load_batch_file(p)


if __name__ == "__main__":
    unittest.main()
