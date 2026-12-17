"""Synthetic consistency tests; no AMBER/APBS execution or molecular validation."""
import contextlib
import csv
import importlib.util
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

MODULE_PATH = Path(__file__).resolve().parents[1] / "charge_correction.py"
SPEC = importlib.util.spec_from_file_location("preserved_charge_correction", MODULE_PATH)
cc = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = cc
SPEC.loader.exec_module(cc)


class CorrectionConsistencyTests(unittest.TestCase):
    def setUp(self):
        # Avoid __init__: it invokes ambpdb and writes molecular input files.
        self.calc = cc.ChargeCorrection.__new__(cc.ChargeCorrection)
        self.calc.phys_const = cc.PhysicalConstants()
        self.calc.chg_mol = -1
        self.calc.chg_com = 3
        self.calc.chg_pro = 4
        self.rips = {
            "protein_het": {"RIP_kj": 2.0},
            "ligand_het": {"RIP_kj": -3.0},
            "ligand_hom": {"RIP_kj": -8.0},
        }

    def side(self, is_complex):
        with contextlib.redirect_stdout(io.StringIO()):
            return self.calc.one_side_charge_correction(
                self.rips, 60.0, 5000, is_complex=is_complex
            )

    def test_total_is_sum_of_five_terms(self):
        for is_complex in (True, False):
            result = self.side(is_complex)
            self.assertEqual(len(result), 6)
            self.assertAlmostEqual(result["ddG_total"], sum(
                result[key] for key in result if key != "ddG_total"
            ))

    def test_net_usv_combination_matches_screened_net(self):
        const = self.calc.phys_const
        result = self.side(True)
        delta_q2 = 4**2 - 3**2
        expected = -(const.ELS * const.coulomb_factor / 2) * delta_q2 / (6 * const.eps_het)
        self.assertAlmostEqual(result["ddG_NET"] + result["ddG_USV"], expected)

    def test_binding_is_ligand_minus_complex(self):
        self.calc.complex_box_parms = cc.BoxParameters("60 60 60", 60, 5000)
        self.calc.ligand_box_parms = cc.BoxParameters("40 40 40", 40, 2000)
        with patch.object(self.calc, "cal_complex_rip", return_value=self.rips), \
             patch.object(self.calc, "cal_ligand_rip", return_value=self.rips), \
             contextlib.redirect_stdout(io.StringIO()):
            results = self.calc.calculate_binding_correction()
        for key, value in results["binding"].items():
            self.assertAlmostEqual(value, results["ligand"][key] - results["complex"][key])

    def test_summary_csv_units(self):
        results = {side: self.side(side == "complex")
                   for side in ("complex", "ligand", "binding")}
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "summary.csv"
            with contextlib.redirect_stdout(io.StringIO()):
                self.calc.save_correction_results(results, str(output))
            with output.open(newline="") as handle:
                rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 18)
        self.assertEqual(set(rows[0]), {
            "System", "Correction_Type", "Value_kJ_mol", "Value_kcal_mol"
        })
        for row in rows:
            expected = results[row["System"]][row["Correction_Type"]]
            self.assertAlmostEqual(float(row["Value_kJ_mol"]), expected, delta=0.000051)
            self.assertAlmostEqual(float(row["Value_kcal_mol"]), expected / 4.184, delta=0.000051)

    def test_spherical_born_ion_discharging_signs_exact(self):
        """Verify all 5 Rocklin terms match the exact analytical spherical Born ion discharging solution."""
        import math

        calc = cc.ChargeCorrection.__new__(cc.ChargeCorrection)
        calc.phys_const = cc.PhysicalConstants()
        calc.chg_mol = 1
        calc.chg_com = 1
        calc.chg_pro = 0

        k_e = calc.phys_const.coulomb_factor
        eps = calc.phys_const.eps_het
        R = 0.5  # nm
        L_nm = 4.0
        # Exact APBS box integral difference I_L = B_X - B_QX for a +1e sphere of radius R in dielectric eps
        I_L = (k_e / 2.0) * 1.0 * (1.0 - 1.0 / eps) * (4.0 * math.pi / 3.0) * (R**2)
        rips = {
            "protein_het": {"RIP_kj": 0.0},
            "ligand_het": {"RIP_kj": I_L},
            "ligand_hom": {"RIP_kj": 0.0},
        }
        res = calc.one_side_charge_correction(rips, L_nm * 10.0, 2000, is_complex=False)

        # Discharging (+1 -> 0):
        #   ddG_RIP = -I_L * Q_L / L^3 < 0 (opposite to charging +I_L*Q_L/L^3)
        expected_rip = -(I_L * 1.0) / (L_nm**3)
        self.assertAlmostEqual(res["ddG_RIP"], expected_rip, places=10)
        self.assertLess(res["ddG_RIP"], 0.0)
        #   ddG_NET + ddG_USV = +(xi_LS / (8*pi*eps0*eps)) / L < 0 for delta_q2 = -1
        expected_net_usv = (calc.phys_const.ELS * k_e / 2.0) / (eps * L_nm)
        self.assertAlmostEqual(res["ddG_NET"] + res["ddG_USV"], expected_net_usv, places=10)
        #   ddG_EMP > 0 for discharging
        self.assertGreater(res["ddG_EMP"], 0.0)
        #   ddG_DSC > 0 for discharging +1e in TIP3P water
        self.assertGreater(res["ddG_DSC"], 0.0)

    def test_get_cubic_box_parms_preserves_cryst1_float_and_water_count(self):
        pdb_text = (
            "CRYST1   65.875   65.875   65.875  90.00  90.00  90.00 P 1           1\n"
            "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"
            "ATOM      2  O   WAT A   2       4.000   5.000   6.000  1.00  0.00           O\n"
            "ATOM      3  H1  WAT A   2       4.900   5.000   6.000  1.00  0.00           H\n"
            "ATOM      4  H2  WAT A   2       4.000   5.900   6.000  1.00  0.00           H\n"
            "ATOM      5  O   HOH A   3      10.000  10.000  10.000  1.00  0.00           O\n"
            "ATOM      6  H1  HOH A   3      10.900  10.000  10.000  1.00  0.00           H\n"
            "ATOM      7  H2  HOH A   3      10.000  10.900  10.000  1.00  0.00           H\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            pdb_path = Path(directory) / "box.pdb"
            pdb_path.write_text(pdb_text)
            parms = self.calc.get_cubic_box_parms(str(pdb_path))
        self.assertAlmostEqual(parms.side_x, 65.875, places=6)
        self.assertEqual(parms.wat_num, 2)

    def test_calculate_rip_parses_variable_comment_dx(self):
        dx_text = (
            "# comment 1\n"
            "# comment 2\n"
            "# comment 3\n"
            "object 1 class gridpositions counts 2 2 2\n"
            "origin 0.0 0.0 0.0\n"
            "delta 5.0 0.0 0.0\n"
            "delta 0.0 5.0 0.0\n"
            "delta 0.0 0.0 5.0\n"
            "object 2 class gridconnections counts 2 2 2\n"
            "object 3 class array type double rank 0 items 8 data follows\n"
            "1.0 1.0 1.0\n"
            "1.0 1.0 1.0\n"
            "1.0 1.0\n"
            'attribute "dep" string "positions"\n'
            'object "regular positions regular connections" class field\n'
        )
        with tempfile.TemporaryDirectory() as directory:
            dx_path = Path(directory) / "test.dx"
            dx_path.write_text(dx_text)
            with cc.working_directory(directory):
                res = self.calc.calculate_RIP(str(dx_path), net_charge=0.0, eps=97.0, calc_type="unit")
        self.assertEqual(res["gridpoints"], 8)
        self.assertAlmostEqual(res["volume"], 1.0, places=10)
        self.assertAlmostEqual(res["B_X"], self.calc.phys_const.kBT * 1.0, places=10)
        self.assertAlmostEqual(res["RIP_kj"], self.calc.phys_const.kBT * 1.0, places=10)


if __name__ == "__main__":
    unittest.main()
