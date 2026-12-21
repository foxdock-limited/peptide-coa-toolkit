import unittest
from decimal import Decimal

from peptide_coa_toolkit.calculator import (
    CalculationError,
    active_content_in_powder,
    estimate_net_peptide_content,
    mass_for_concentration,
    molar_concentration,
    net_peptide_content,
)


class NPCTests(unittest.TestCase):
    def test_estimate_precision(self):
        # 98.5 * 0.95 * 0.90 = 84.2175
        self.assertEqual(estimate_net_peptide_content("98.5", "5", "10"), Decimal("84.2175"))
        r = net_peptide_content(100, "mg", hplc_purity_pct="98.5", water_pct="5", residual_salt_pct="10")
        self.assertEqual(r["net_peptide_content_pct"], "84.2175")
        # 100 / 0.842175 = 118.740167...
        self.assertEqual(r["powder_to_weigh_mg"], "118.740167")
        self.assertEqual(r["powder_to_weigh_g"], "0.118740167")

    def test_salt_defaults_to_zero_with_warning(self):
        r = net_peptide_content(100, hplc_purity_pct=99, water_pct=5)
        self.assertEqual(r["net_peptide_content_pct"], "94.05")
        self.assertTrue(r["warnings"])

    def test_known_npc(self):
        r = net_peptide_content("1", "g", net_peptide_content_pct="80")
        self.assertEqual(r["powder_to_weigh"], "1.25")
        self.assertEqual(r["powder_to_weigh_mg"], "1250")
        self.assertEqual(r["net_peptide_content_source"], "reported net peptide content")

    def test_units(self):
        r = net_peptide_content(1, "g", net_peptide_content_pct=50)
        self.assertEqual(r["powder_to_weigh"], "2")
        self.assertEqual(r["powder_to_weigh_mg"], "2000")
        r = net_peptide_content(500, "ug", net_peptide_content_pct=50)
        self.assertEqual(r["powder_to_weigh_mg"], "1")

    def test_percent_sign_and_strings(self):
        r = net_peptide_content("100 mg".split()[0], hplc_purity_pct="98.5%", water_pct="5 %", residual_salt_pct="10%")
        self.assertEqual(r["net_peptide_content_pct"], "84.2175")

    def test_roundtrip_inverse(self):
        fwd = net_peptide_content(100, hplc_purity_pct="98.5", water_pct="5", residual_salt_pct="10")
        inv = active_content_in_powder(fwd["powder_to_weigh"], hplc_purity_pct="98.5", water_pct="5", residual_salt_pct="10")
        self.assertAlmostEqual(float(inv["active_peptide_content"]), 100.0, places=5)

    def test_inverse_known(self):
        r = active_content_in_powder(200, net_peptide_content_pct=75)
        self.assertEqual(r["active_peptide_content"], "150")

    def test_decimal_no_float_drift(self):
        r = net_peptide_content("0.1", net_peptide_content_pct="0.1")
        self.assertEqual(r["powder_to_weigh"], "100")

    def test_boundaries(self):
        bad = [
            dict(target_active_mass=-1, net_peptide_content_pct=80),
            dict(target_active_mass=0, net_peptide_content_pct=80),
            dict(target_active_mass=10, net_peptide_content_pct=0),
            dict(target_active_mass=10, net_peptide_content_pct=100.1),
            dict(target_active_mass=10, net_peptide_content_pct=-5),
            dict(target_active_mass=10, hplc_purity_pct=101, water_pct=5),
            dict(target_active_mass=10, hplc_purity_pct=0, water_pct=5),
            dict(target_active_mass=10, hplc_purity_pct=98, water_pct=-1),
            dict(target_active_mass=10, hplc_purity_pct=98, water_pct=5, residual_salt_pct=101),
            dict(target_active_mass=10, hplc_purity_pct=98, water_pct=60, residual_salt_pct=40),
            dict(target_active_mass=10, hplc_purity_pct=98),  # water missing
            dict(target_active_mass=10),  # nothing
            dict(target_active_mass=10, net_peptide_content_pct=80, hplc_purity_pct=98),  # both modes
            dict(target_active_mass="abc", net_peptide_content_pct=80),
            dict(target_active_mass="nan", net_peptide_content_pct=80),
            dict(target_active_mass="inf", net_peptide_content_pct=80),
            dict(target_active_mass=True, net_peptide_content_pct=80),
            dict(target_active_mass=10, net_peptide_content_pct=80, mass_unit="lb"),
        ]
        for kw in bad:
            mass_unit = kw.pop("mass_unit", "mg")
            target = kw.pop("target_active_mass")
            with self.subTest(kw=kw, target=target):
                with self.assertRaises(CalculationError):
                    net_peptide_content(target, mass_unit, **kw)

    def test_exactly_100_percent_allowed(self):
        r = net_peptide_content(10, net_peptide_content_pct=100)
        self.assertEqual(r["powder_to_weigh"], "10")


class ConcentrationTests(unittest.TestCase):
    def test_with_reference_compound(self):
        r = molar_concentration(10, 10, compound="GHK")
        # 10 mg / 340.38 g/mol / 10 mL * 1000 = 2.937893...
        self.assertEqual(r["molecular_weight_g_mol"], "340.38")
        self.assertEqual(r["concentration_mM"], "2.937893")
        self.assertEqual(r["concentration_uM"], "2937.893")
        self.assertEqual(r["compound"]["compound_id"], "FD-REF-002")

    def test_by_cas_and_units(self):
        a = molar_concentration(10, 10, compound="49557-75-7")
        b = molar_concentration(0.01, 0.01, compound="GHK", mass_unit="g", volume_unit="L")
        c = molar_concentration(10000, 10000, compound="73587", mass_unit="ug", volume_unit="uL")
        self.assertEqual(a["concentration_mM"], b["concentration_mM"])
        self.assertEqual(a["concentration_mM"], c["concentration_mM"])

    def test_custom_mw(self):
        r = molar_concentration(1, 1, molecular_weight=1000, mass_unit="g", volume_unit="L")
        self.assertEqual(r["concentration_mM"], "1")  # 1 g / 1000 g/mol / 1 L = 1 mM
        self.assertEqual(r["concentration_M"], "0.001")

    def test_micro_sign_unit(self):
        r = molar_concentration(1, 1, molecular_weight=1000, mass_unit="\u00b5g", volume_unit="\u00b5L")
        self.assertEqual(r["concentration_mM"], "1")

    def test_reverse(self):
        r = mass_for_concentration(1, "mM", 10, compound="GHK")
        # 1 mM * 10 mL * 340.38 / 1000 = 3.4038 mg
        self.assertEqual(r["mass_needed_mg"], "3.4038")
        fwd = molar_concentration(r["mass_needed_mg"], 10, compound="GHK")
        self.assertEqual(fwd["concentration_mM"], "1")

    def test_errors(self):
        cases = [
            lambda: molar_concentration(-1, 10, compound="GHK"),
            lambda: molar_concentration(1, 0, compound="GHK"),
            lambda: molar_concentration(1, -3, compound="GHK"),
            lambda: molar_concentration(1, 1),
            lambda: molar_concentration(1, 1, compound="GHK", molecular_weight=100),
            lambda: molar_concentration(1, 1, molecular_weight=-5),
            lambda: molar_concentration(1, 1, molecular_weight=0),
            lambda: molar_concentration(1, 1, compound="tripeptide"),
            lambda: molar_concentration(1, 1, compound="aspirin"),
            lambda: molar_concentration(1, 1, compound="GHK", volume_unit="gal"),
            lambda: molar_concentration("x", 1, compound="GHK"),
            lambda: mass_for_concentration(1, "nM", 10, compound="GHK"),
            lambda: mass_for_concentration(-1, "mM", 10, compound="GHK"),
        ]
        for i, fn in enumerate(cases):
            with self.subTest(i=i):
                with self.assertRaises((CalculationError, ValueError)):
                    fn()


if __name__ == "__main__":
    unittest.main()
