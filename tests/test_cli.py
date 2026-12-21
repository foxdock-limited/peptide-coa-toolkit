import io
import json
import os
import subprocess
import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout

from peptide_coa_toolkit.cli import main

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
EX = os.path.join(ROOT, "examples")


def run(*args):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main(list(args))
    return code, out.getvalue(), err.getvalue()


class CLITests(unittest.TestCase):
    def test_lookup_text_and_json(self):
        code, out, _ = run("lookup", "GHK-Cu")
        self.assertEqual(code, 0)
        self.assertIn("402.92", out)
        self.assertIn("89030-95-5", out)
        code, out, _ = run("lookup", "49557-75-7", "--json")
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out)["results"][0]["pubchem_cid"], "73587")

    def test_lookup_not_found(self):
        code, out, _ = run("lookup", "aspirin")
        self.assertEqual(code, 3)

    def test_list(self):
        code, out, _ = run("list", "--json")
        self.assertEqual(len(json.loads(out)), 14)
        code, out, _ = run("list", "--coa-fields", "--json")
        self.assertEqual(len(json.loads(out)), 10)
        code, out, _ = run("list")
        self.assertIn("FD-REF-014", out)

    def test_calc_npc(self):
        code, out, _ = run("calc-npc", "--target", "100", "--purity", "98.5", "--water", "5", "--salt", "10", "--json")
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out)["powder_to_weigh_mg"], "118.740167")
        code, out, _ = run("calc-npc", "--target", "100", "--npc", "80")
        self.assertEqual(code, 0)
        self.assertIn("125", out)
        code, out, _ = run("calc-npc", "--powder-mass", "200", "--npc", "75")
        self.assertIn("150", out)

    def test_calc_npc_invalid(self):
        code, out, err = run("calc-npc", "--target", "100", "--npc", "120")
        self.assertEqual(code, 2)
        self.assertIn("Error", err)
        code, out, err = run("calc-npc", "--target", "-5", "--npc", "80", "--json")
        self.assertEqual(code, 2)
        self.assertIn("error", json.loads(out))

    def test_calc_conc(self):
        code, out, _ = run("calc-conc", "--compound", "GHK", "--mass", "10", "--volume", "10", "--json")
        self.assertEqual(json.loads(out)["concentration_mM"], "2.937893")
        code, out, _ = run("calc-conc", "--mw", "1000", "--target", "1", "--volume", "10")
        self.assertEqual(code, 0)
        self.assertIn("10 mg", out)

    def test_check_coa(self):
        code, out, _ = run("check-coa", os.path.join(EX, "sample_coa_valid.json"))
        self.assertEqual(code, 0)
        self.assertIn("Overall: PASS", out)
        code, out, _ = run("check-coa", os.path.join(EX, "sample_coa_missing_fields.json"), "--json")
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(out)["overall_status"], "FAIL")

    def test_check_missing_file(self):
        code, out, err = run("check-coa", os.path.join(EX, "does_not_exist.json"))
        self.assertEqual(code, 2)
        self.assertIn("not found", err)

    def test_module_entrypoint_subprocess(self):
        env = dict(os.environ, PYTHONPATH=ROOT, PYTHONDONTWRITEBYTECODE="1")
        p = subprocess.run([sys.executable, "-W", "error", "-m", "peptide_coa_toolkit", "lookup", "NMN"],
                           cwd=ROOT, env=env, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("1094-61-7", p.stdout)
        self.assertEqual(p.stderr, "")

    def test_version(self):
        with self.assertRaises(SystemExit) as cm:
            run("--version")
        self.assertEqual(cm.exception.code, 0)


if __name__ == "__main__":
    unittest.main()
