"""Automated test suite for ChemIon Balancer 2.0 (high-school & intro chemistry scope)."""

from __future__ import annotations

import os
import subprocess
import sys
import time
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import balancer


class TestValidEquations(unittest.TestCase):
    VALID_CASES = [
        # High-school & ionic redox classics
        ("Fe^2+ + MnO4^- + H^+ = Fe^3+ + Mn^2+ + H2O", "5Fe²⁺ + MnO₄⁻ + 8H⁺ = 5Fe³⁺ + Mn²⁺ + 4H₂O"),
        ("Fe²⁺ + MnO₄⁻ + H⁺ → Fe³⁺ + Mn²⁺ + H₂O", "5Fe²⁺ + MnO₄⁻ + 8H⁺ = 5Fe³⁺ + Mn²⁺ + 4H₂O"),
        ("Cr2O7^2- + Fe^2+ + H^+ = Cr^3+ + Fe^3+ + H2O", "Cr₂O₇²⁻ + 6Fe²⁺ + 14H⁺ = 2Cr³⁺ + 6Fe³⁺ + 7H₂O"),
        ("Cu + HNO3 = Cu(NO3)2 + NO + H2O", "3Cu + 8HNO₃ = 3Cu(NO₃)₂ + 2NO + 4H₂O"),
        ("KMnO4 + HCl = KCl + MnCl2 + Cl2 + H2O", "2KMnO₄ + 16HCl = 2KCl + 2MnCl₂ + 5Cl₂ + 8H₂O"),
        ("Fe^+2 + Cl2 = Fe^+3 + Cl^-", "2Fe²⁺ + Cl₂ = 2Fe³⁺ + 2Cl⁻"),
        ("Cl2 + OH^- = Cl^- + ClO^- + H2O", "Cl₂ + 2OH⁻ = Cl⁻ + ClO⁻ + H₂O"),
        # Mixed valence, organics, peroxides, superoxides, hydrides
        ("Fe3O4 + H^+ = Fe^2+ + Fe^3+ + H2O", "Fe₃O₄ + 8H⁺ = Fe²⁺ + 2Fe³⁺ + 4H₂O"),
        ("Pb3O4 + HNO3 = Pb(NO3)2 + PbO2 + H2O", "Pb₃O₄ + 4HNO₃ = 2Pb(NO₃)₂ + PbO₂ + 2H₂O"),
        ("NH4NO3 = N2O + H2O", "NH₄NO₃ = N₂O + 2H₂O"),
        ("C3H8 + O2 = CO2 + H2O", "C₃H₈ + 5O₂ = 3CO₂ + 4H₂O"),
        ("C12H22O11 + O2 = CO2 + H2O", "C₁₂H₂₂O₁₁ + 12O₂ = 12CO₂ + 11H₂O"),
        ("CH3COOH + NaHCO3 = CH3COONa + H2O + CO2", "CH₃COOH + NaHCO₃ = CH₃COONa + H₂O + CO₂"),
        ("H2O2 = H2O + O2", "2H₂O₂ = 2H₂O + O₂"),
        ("Na2O2 + H2O = NaOH + O2", "2Na₂O₂ + 2H₂O = 4NaOH + O₂"),
        ("KO2 + CO2 = K2CO3 + O2", "4KO₂ + 2CO₂ = 2K₂CO₃ + 3O₂"),
        ("NaH + H2O = NaOH + H2", "NaH + H₂O = NaOH + H₂"),
        ("NaBH4 + H2O = NaBO2 + H2", "NaBH₄ + 2H₂O = NaBO₂ + 4H₂"),
        ("OF2 + H2O = O2 + HF", "OF₂ + H₂O = O₂ + 2HF"),
        # Complexes, hydrates, nested brackets, Unicode minus & zero-width chars
        ("K4[Fe(CN)6] + KMnO4 + H2SO4 = KHSO4 + Fe2(SO4)3 + MnSO4 + HNO3 + CO2 + H2O",
         "10K₄[Fe(CN)₆] + 122KMnO₄ + 299H₂SO₄ = 162KHSO₄ + 5Fe₂(SO₄)₃ + 122MnSO₄ + 60HNO₃ + 60CO₂ + 188H₂O"),
        ("Ca10(PO4)6(OH)2 + H^+ = Ca^2+ + H2PO4^- + H2O", "Ca₁₀(PO₄)₆(OH)₂ + 14H⁺ = 10Ca²⁺ + 6H₂PO₄⁻ + 2H₂O"),
        ("CuSO4·5H2O = CuSO4 + H2O", "CuSO₄·5H₂O = CuSO₄ + 5H₂O"),
        ("CuSO4.5H2O = CuSO4 + H2O", "CuSO₄·5H₂O = CuSO₄ + 5H₂O"),
        ("FeS2 + O2 = Fe2O3 + SO2", "4FeS₂ + 11O₂ = 2Fe₂O₃ + 8SO₂"),
        ("I2 + S2O3^2- = I^- + S4O6^2-", "I₂ + 2S₂O₃²⁻ = 2I⁻ + S₄O₆²⁻"),
        ("As2S3 + NO3^- + H^+ + H2O = H3AsO4 + SO4^2- + NO",
         "3As₂S₃ + 28NO₃⁻ + 10H⁺ + 4H₂O = 6H₃AsO₄ + 9SO₄²⁻ + 28NO"),
        ("Fe^2+ + MnO4^− + H^+ = Fe^3+ + Mn^2+ + H2O", "5Fe²⁺ + MnO₄⁻ + 8H⁺ = 5Fe³⁺ + Mn²⁺ + 4H₂O"),
        ("H2O\u200d = H2 + O2", "2H₂O = 2H₂ + O₂"),
    ]

    def test_valid_equations(self) -> None:
        for raw, expected in self.VALID_CASES:
            with self.subTest(eq=raw):
                res = balancer.analyze_equation(raw)
                self.assertTrue(res.ok, f"Expected PASS for {raw}, got: {res.status} / {res.error_message}")
                self.assertEqual(res.balanced_unicode, expected)
                self.assertEqual(res.charge_ledger[0], res.charge_ledger[1])
                for _, l, r in res.atom_ledger:
                    self.assertEqual(l, r)

    def test_nested_brackets_atom_count(self) -> None:
        self.assertEqual(balancer.parse_formula_atoms("((OH)2)2", "((OH)2)2"), {"O": 4, "H": 4})
        self.assertEqual(balancer.parse_formula_atoms("K4[Fe(CN)6]", "K4[Fe(CN)6]"), {"K": 4, "Fe": 1, "C": 6, "N": 6})


class TestRejectedAndSafetyCases(unittest.TestCase):
    REJECT_CASES = [
        # Charge & atom conservation traps
        ("Fe^2+ = Fe^3+", "conservation_failed"),
        ("Na = Na^+", "conservation_failed"),
        ("Cu^+ = Cu^2+", "conservation_failed"),
        ("H2O = H2O2", "conservation_failed"),
        ("O2^- = O2^2-", "conservation_failed"),
        # Missing charge on common radicals
        ("SO4 + H2O = H2SO4", "invalid_valence"),
        ("OH + H^+ = H2O", "invalid_valence"),
        ("NH4 + OH^- = NH3 + H2O", "invalid_valence"),
        ("MnO4 + Fe^2+ + H^+ = Mn^2+ + Fe^3+ + H2O", "invalid_valence"),
        ("CO3 + H^+ = CO2 + H2O", "invalid_valence"),
        ("NO3 + H^+ = HNO3", "invalid_valence"),
        ("CN + O2 = CO2 + N2", "invalid_valence"),
        # Non-physical standalone ions
        ("Na^2+ + Cl2 = Na^3+ + Cl^-", "invalid_valence"),
        ("Fe^6+ + H2O = Fe^3+ + O2 + H^+", "invalid_valence"),
        ("Mn^7+ + Fe^2+ = Mn^2+ + Fe^3+", "invalid_valence"),
        # Inert noble gas & unsupported superheavy elements
        ("HeO + H2 = He + H2O", "invalid_valence"),
        ("Rf + O2 = RfO2", "invalid_valence"),
        # Underdetermined multi-solution system
        ("H2O2 + MnO4^- + H^+ = Mn^2+ + O2 + H2O", "underdetermined"),
        # Syntax / bracket / charge / leading-coefficient errors
        ("Fe^2 + Cl2 = Fe^3+ + Cl^-", "error"),
        ("Fe2(SO4 = Fe2(SO4)3", "error"),
        ("Fe2(SO4)) = Fe2(SO4)3", "error"),
        ("Fe2()3 = Fe", "error"),
        ("H2O + = H2O", "error"),
        ("+ H2 + O2 = H2O", "error"),
        ("2H2 + O2 = 2H2O", "error"),
        ("Fe2o3 + HCl = FeCl3 + H2O", "error"),
        ("H2 + O2 = H2O = H2O2", "error"),
        ("H2 + O2", "error"),
        ("", "error"),
        ("H0O = H2 + O2", "error"),
    ]

    def test_rejected_equations(self) -> None:
        for raw, expected_status in self.REJECT_CASES:
            with self.subTest(eq=raw):
                res = balancer.analyze_equation(raw)
                self.assertFalse(res.ok, f"Expected REJECT for {raw}, got balanced: {res.balanced_unicode}")
                self.assertEqual(res.status, expected_status, f"{raw}: {res.status} / {res.error_message}")

    def test_huge_input_safety(self) -> None:
        for raw in (
            "H" + "9" * 4301 + " = H2",
            "Fe^" + "9" * 5000 + "+ = Fe^2+",
            "FeMnCrCNSClBrIP = FeMnCrCNSClBrIP",
        ):
            t0 = time.perf_counter()
            res = balancer.analyze_equation(raw)
            self.assertFalse(res.ok)
            self.assertLess(time.perf_counter() - t0, 0.2)

    def test_hash_seed_determinism(self) -> None:
        script = (
            "import balancer; "
            "print(balancer.analyze_equation('H2O = H2O2').status, "
            "balancer.analyze_equation('Fe^2+ = Fe^3+').status, "
            "balancer.balance('Fe^2+ + MnO4^- + H^+ = Fe^3+ + Mn^2+ + H2O'))"
        )
        proj_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        outputs = set()
        for seed in ("0", "1", "2", "42"):
            env = dict(os.environ, PYTHONHASHSEED=seed, PYTHONIOENCODING="utf-8")
            out = subprocess.check_output(
                [sys.executable, "-c", script],
                cwd=proj_dir,
                env=env,
                text=True,
                encoding="utf-8",
            ).strip()
            outputs.add(out)
        self.assertEqual(len(outputs), 1, f"Output drifted across PYTHONHASHSEED: {outputs}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
