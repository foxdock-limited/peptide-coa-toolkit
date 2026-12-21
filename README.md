# peptide-coa-toolkit

A small, dependency-free Python toolkit for **cosmetic formulators, R&D staff and B2B buyers of peptide and NAD+ raw materials**. It helps answer three recurring questions when a lot of lyophilized raw material arrives or a formulation is being prepared:

1. **Which compound is this, exactly?** Look up 14 common peptide / NAD+ raw materials by INCI or common name, alias, CAS number or PubChem CID, and see the PubChem-verified molecular formula, molecular weight, and salt-form / counterion notes.
2. **How much powder do I actually need to weigh?** HPLC purity is not net peptide content. Convert a target active-peptide mass into the mass of lyophilized powder to weigh, using the lot's net peptide content, or estimate it from HPLC purity, water and residual salt / counterion.
3. **Is this certificate of analysis (COA) complete and consistent?** Audit a batch COA (JSON or CSV) against a 10-field incoming-lot QC schema and get a structured `PASS / WARN / FAIL` report that points out missing fields, mismatched identifiers, lot mismatches and out-of-range values.

Pure Python standard library, Python 3.9+. Works offline.

## Installation

```bash
pip install .            # from a clone of this repository
peptide-coa --version
```

Or run it without installing:

```bash
python3 -m peptide_coa_toolkit list
```

## Command-line examples

### Look up a compound

```text
$ peptide-coa lookup GHK-Cu
FD-REF-001  Copper Tripeptide-1 (GHK-Cu; prezatide copper)
  Category:          Copper peptide complex (cosmetic raw material)
  CAS number:        89030-95-5
  PubChem CID:       71587328
  Molecular formula: C14H23CuN6O4+
  Molecular weight:  402.92 g/mol
  ...
  Salt/counterion:   PubChem records the copper(II) complex as the cation C14H23CuN6O4+; supplied material may be a salt or formulated form. Confirm the counterion and copper content basis on the lot COA. Distinct from copper-free Tripeptide-1 (GHK, CID 73587).
```

`peptide-coa lookup 49557-75-7`, `peptide-coa lookup 73587` and `peptide-coa lookup "CID 73587"` work as well. Add `--json` for machine-readable output. `peptide-coa list` prints all 14 records; `peptide-coa list --coa-fields` prints the COA schema.

### Net peptide content and weighing

```text
$ peptide-coa calc-npc --target 100 --purity 98.5 --water 5 --salt 10
Net peptide content: 84.2175 %  (estimated from HPLC purity, water and counterion)
Target active mass:  100 mg
Powder to weigh:     118.740167 mg
Non-peptide mass:    18.740167 mg (water, counterion, other)
Formula: NPC (%) = HPLC purity (%) x (100 - water (%)) / 100 x (100 - residual salt/counterion (%)) / 100
Formula: Powder to weigh = target active mass / (NPC (%) / 100)
```

If the lot COA reports a measured net peptide content, use it directly:

```bash
peptide-coa calc-npc --target 1 --unit g --npc 80          # -> weigh 1.25 g
peptide-coa calc-npc --powder-mass 200 --npc 75            # inverse: active peptide in 200 mg powder -> 150 mg
```

Mass units: `ug`, `mg` (default), `g`, `kg`. Invalid input (negative values, zero, percentages above 100, water + salt >= 100 %, non-numeric text, mixing the two input modes) is rejected with exit code 2.

The estimate assumes HPLC area % reflects the peptide fraction of the peptide-related material and that water and counterion are independent mass fractions of the gross powder. A net peptide content measured on the lot (e.g. by amino acid analysis or nitrogen determination) takes precedence.

### Molar concentration

```text
$ peptide-coa calc-conc --compound GHK --mass 10 --volume 10
Compound:         FD-REF-002 Tripeptide-1 (GHK; glycyl-L-histidyl-L-lysine; prezatide) (CAS 49557-75-7)
Molecular weight: 340.38 g/mol  (PubChem CID 73587 (C14H24N6O4))
Mass / volume:    10 mg / 10 mL
Concentration:    2.937893 mM  = 2937.893 uM  = 0.002937893 M
```

Use `--mw` instead of `--compound` for a custom molecular weight (for example the salt-form MW stated on a COA). Reverse mode: `--target 1 --target-unit mM --volume 10` reports the mass needed.

### Check a COA

```bash
peptide-coa check-coa examples/sample_coa_valid.json
peptide-coa check-coa examples/sample_coa_missing_fields.json --json
peptide-coa check-coa batch.csv --spec my_agreed_spec.json
```

Exit codes: `0` = overall PASS or WARN, `1` = overall FAIL, `2` = input error, `3` = lookup found nothing.

The checker reports on these 10 checks:

| # | Check | Source schema field |
|---|-------|---------------------|
| 1 | Lot / batch number (also compared with container label and packing list lots if given) | COA-03 |
| 2 | Product / INCI name (compared with the ordered product if given) | COA-01 |
| 3 | CAS Registry Number (format, check digit, consistency with the named substance) | COA-02 |
| 4 | MS identity (observed mass compared with the reference molecular weight) | COA-04 |
| 5 | HPLC purity | COA-05 |
| 6 | Net peptide content, or assay for non-peptide raw materials | COA-06 / COA-07 |
| 7 | Water content | COA-08 |
| 8 | Counterion / salt form, residual solvents / TFA | COA-09 |
| 9 | Appearance; storage, test date and retest / expiry date | COA-10 |
| 10 | Issuing laboratory and signature / approval | documentation completeness |

Severity rules: a missing or inconsistent lot number, product name or CAS number is `FAIL`; so are values outside 0-100 %, a passed retest / expiry date, and breaches of **your own agreed specification**. Missing analytical or documentation details are `WARN`. **The toolkit contains no universal acceptance limits**: numeric limits are applied only when you supply a spec file, for example:

```json
{"hplc_purity_min": 98, "net_peptide_content_min": 80, "water_content_max": 6, "counterion": "acetate"}
```

Input files may be JSON (one object, a list, or `{"spec": {...}, "batches": [...]}`) or CSV (one row per batch, or `field,value` rows for one batch). Common column spellings such as `Batch No`, `CAS No` or `HPLC Purity (%)` are recognised.

The files in `examples/` are **EXAMPLE DATA** for demonstration only, not real batch COAs.

## Python API

```python
from peptide_coa_toolkit import lookup, net_peptide_content, molar_concentration, check_coa

lookup("GHK-Cu")[0]["molecular_weight_g_mol"]          # '402.92'
net_peptide_content(100, "mg", hplc_purity_pct=98.5, water_pct=5, residual_salt_pct=10)
net_peptide_content(1, "g", net_peptide_content_pct=80)
molar_concentration(10, 10, compound="GHK")             # mM / uM
check_coa({"product_name": "NMN", "cas_number": "1094-61-7", "lot_number": "..."})
```

## Bundled reference data and verification

The 14 compound records and the 10-field COA schema are copied byte-for-byte from the FoxDock Limited open reference dataset *Open Reference Dataset of Cosmetic and Research Peptide Raw Materials, NAD+, and Related Biochemical Intermediates, with a COA QC Verification Schema (v1)*. In that dataset every CAS number, PubChem CID, molecular formula and molecular weight was checked against the PubChem PUG REST API on 2026-12-21 with 0 errors, and each CAS number appears in the PubChem synonym list of the cited CID. The unit tests include a SHA-256 comparison against the source files and a CAS check-digit check for all 14 records.

Compounds covered: Copper Tripeptide-1 (GHK-Cu), Tripeptide-1 (GHK), Acetyl Hexapeptide-8, Palmitoyl Pentapeptide-4, Palmitoyl Tripeptide-1, Palmitoyl Tetrapeptide-7, Carnosine, NAD+, Glutathione (reduced), Acetyl Tetrapeptide-5, Hexapeptide-9, Pentapeptide-18, NMN, NADH.

Molecular weights are those of the form listed in PubChem. Supplied material may be a salt, hydrate or complex with a different molecular weight; confirm the form on the lot COA, which governs.

The bundled data files remain under CC-BY-4.0 as published in the source dataset; the code is MIT-licensed.

## Development

```bash
python3 -W error -m unittest discover -s tests -v
```

## Disclaimer

This toolkit is intended **only for verifying B2B cosmetic and research raw-material quality documentation and for formulation calculations**. It is not for medical use, makes no human-use, therapeutic or efficacy claims, and does not replace laboratory testing or the agreed purchase specification. The COA check is a documentation review, not an analytical result.

## About

Developed and maintained by **FoxDock Limited** (Hong Kong), authorized global sales agent for a mainland China peptide raw-materials manufacturer. Related reference tools and guides: <https://zhongtide.com/tools/>

## License

MIT License. See [LICENSE](LICENSE).
