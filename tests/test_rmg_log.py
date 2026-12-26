from __future__ import annotations

import os
import tempfile
import unittest

import numpy as np
from comp_sys import CompLabeledSys, IsPBC
from context import dpdata

from dpdata.unit import EnergyConversion, LengthConversion

BOHR = LengthConversion("bohr", "angstrom").value()
HARTREE = EnergyConversion("hartree", "eV").value()
RYDBERG = EnergyConversion("rydberg", "eV").value()
KBAR = 0.0006241509074460763

HEADER = """\
    Calculation type:         {calc_type}
    X Basis Vector:       7.881       0.000       0.000 a0
    Y Basis Vector:       0.000       7.881       0.000 a0
    Z Basis Vector:       0.000       0.000       7.881 a0
    Number of ions:                          2
"""
MD = "Molecular dynamics - CVE"
SCF = "Quench electrons - Fixed ions SCF calculation"
EHRENFEST = "Time dependent DFT (TDDFT) calculation with Ehrenfest dynamics."
# volume per atom of a cubic cell with a = 7.8811 bohr
VOLUME = 7.8811**3 * BOHR**3 / 2


def block(
    x,
    fx,
    energy=-1.0,
    sum_force=True,
    converged=True,
    unit="Ha",
    volume=VOLUME,
):
    """Write one SCF cycle followed by its force table."""
    text = ""
    if not converged:
        text += " Convergence criterion not met but max_scf_steps 20 was reached.\n"
    if energy is not None:
        text += f"\nfinal total energy from eig sum = {energy:16.8f} {unit}\n"
    if sum_force:
        text += "\nSUM FORCE =     0.000000000000      0.000000000000      0.0\n"
    text += f" volume and energy per atom = {volume:18.8f}  {-13.6:18.8f} eV\n"
    text += f"\n\n\n  IONIC POSITIONS [a0] AND FORCES [{unit}/a0]\n"
    text += "  Charge analysis using: Voronoi Deformation Density\n\n"
    text += "@ION  Ion  Species       X           Y           Z       Charge  Mag"
    text += "       FX          FY         FZ      Movable\n"
    for ion, (symbol, xx, ff) in enumerate((("Ni", 0.0, -fx), ("O", x, fx)), 1):
        text += f"@ION  {ion:3d}  {symbol:>4s}     {xx:10.7f}  {0:10.7f}  {0:10.7f}"
        text += f"   {0.1:6.3f} {0:6.3f}  {ff:10.7f}  {0:10.7f}  {0:10.7f}  1 1 1\n"
    return text


class TestRMGVariableCell(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.file_name = "rmg/graphite_vc_relax.rmglog"
        cls.system_1 = dpdata.LabeledSystem(cls.file_name, fmt="rmg/log")
        cls.data = cls.system_1.data

    def test_atoms(self):
        self.assertEqual(self.data["atom_names"], ["C"])
        self.assertEqual(self.data["atom_numbs"], [4])
        self.assertEqual(self.system_1.get_nframes(), 9)

    def test_energies(self):
        np.testing.assert_allclose(
            self.data["energies"][[0, -1]],
            np.array([-22.95557248, -22.95605731]) * HARTREE,
        )

    def test_cells(self):
        a, c = 4.67472361, 12.79954806
        np.testing.assert_allclose(
            self.data["cells"][1],
            np.array(
                [[a, 0, 0], [-2.33736181, 4.04842941, 0], [0, 0, c]],
            )
            * BOHR,
            atol=1e-7,
        )

    def test_coords_follow_the_cell(self):
        # RMG prints z = 3.19 bohr in every step, but the interlayer distance
        # is always half of the current c axis.
        for cell, coord in zip(self.data["cells"], self.data["coords"]):
            np.testing.assert_allclose(coord[:2, 2], cell[2, 2] / 4, atol=1e-6)
            np.testing.assert_allclose(coord[2:, 2], cell[2, 2] * 3 / 4, atol=1e-6)

    def test_virials(self):
        volumes = np.linalg.det(self.data["cells"])
        for idx, stress in (
            (0, [42.540189, 42.540189, 18.237366]),
            (-1, [0.313211, 0.313211, 0.031718]),
        ):
            np.testing.assert_allclose(
                self.data["virials"][idx],
                np.diag(stress) * KBAR * volumes[idx],
                atol=1e-5,
            )

    def test_virials_are_consistent_with_energies(self):
        # The forces vanish by symmetry, so dE = -virial : strain.
        cells = self.data["cells"]
        mean_cells = (cells[1:] + cells[:-1]) / 2
        strain = np.linalg.solve(mean_cells, np.diff(cells, axis=0))
        virials = (self.data["virials"][1:] + self.data["virials"][:-1]) / 2
        np.testing.assert_allclose(
            np.diff(self.data["energies"]),
            -np.sum(virials * strain, axis=(1, 2)),
            atol=1.5e-4,
        )

    def test_unlabeled(self):
        system = dpdata.System(self.file_name, fmt="rmg/log")
        np.testing.assert_allclose(system["coords"], self.data["coords"])
        np.testing.assert_allclose(system["cells"], self.data["cells"])

    def test_begin_step(self):
        part = dpdata.LabeledSystem(self.file_name, fmt="rmg/log", begin=1, step=3)
        np.testing.assert_allclose(part["energies"], self.data["energies"][1::3])


class TestRMGDeepMDRoundTrip(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.places = self.e_places = self.f_places = self.v_places = 5
        self.system_1 = dpdata.LabeledSystem(
            "rmg/graphite_vc_relax.rmglog", fmt="rmg/log"
        )
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.system_1.to("deepmd/npy", self.tmpdir.name, prec=np.float64)
        self.system_2 = dpdata.LabeledSystem(self.tmpdir.name, fmt="deepmd/npy")


class TestRMGOldLayout(unittest.TestCase):
    """RMG 5 prefixes the energy line and has no magnetization column."""

    def test_relax(self):
        data = dpdata.LabeledSystem("rmg/co_relax.rmglog", fmt="rmg/log").data
        self.assertEqual(data["atom_names"], ["C", "O"])
        self.assertEqual(data["energies"].shape, (3,))
        self.assertNotIn("virials", data)
        np.testing.assert_allclose(data["energies"][0], -21.57005738 * HARTREE)
        np.testing.assert_allclose(
            data["coords"][1, :, 0], np.array([7.9280009, 10.0716336]) * BOHR
        )
        np.testing.assert_allclose(
            data["forces"][1, :, 0],
            np.array([0.0031937, -0.0033581]) * HARTREE / BOHR,
        )


class TestRMGFrameSelection(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.file_name = os.path.join(self.tmpdir.name, "input.00.log")

    def write(self, calc_type, *blocks):
        with open(self.file_name, "w") as fp:
            fp.write(HEADER.format(calc_type=calc_type) + "".join(blocks))

    def load(self, **kwargs):
        return dpdata.LabeledSystem(self.file_name, fmt="rmg/log", **kwargs)

    def test_md_skips_stale_forces_and_final_quench(self):
        self.write(
            MD,
            block(3.9, 0.0, energy=-1.0, sum_force=False),
            block(4.0, 0.1, energy=-1.1),
            block(4.1, 0.2, energy=-1.2),
            block(4.1, 0.2, energy=-1.2, sum_force=False),
        )
        data = self.load().data
        np.testing.assert_allclose(data["energies"], np.array([-1.1, -1.2]) * HARTREE)
        np.testing.assert_allclose(
            data["forces"][:, 1, 0], np.array([0.1, 0.2]) * HARTREE / BOHR
        )

    def test_md_without_force_marker(self):
        self.write(
            MD,
            block(3.9, 0.0, sum_force=False),
            block(4.0, 0.1, sum_force=False),
            block(4.0, 0.1, sum_force=False),
        )
        self.assertEqual(self.load().get_nframes(), 1)

    def test_ehrenfest_steps_have_no_energy(self):
        self.write(EHRENFEST, block(4.0, 0.1), block(4.1, 0.2, energy=None))
        self.assertEqual(self.load().get_nframes(), 1)
        self.assertEqual(dpdata.System(self.file_name, fmt="rmg/log").get_nframes(), 2)

    def test_nan_forces(self):
        self.write(MD, block(4.0, 0.1), block(4.1, np.nan))
        with self.assertWarnsRegex(UserWarning, "NaN"):
            system = self.load()
        self.assertEqual(system.get_nframes(), 1)

    def test_convergence_check(self):
        self.write(MD, block(4.0, 0.1, converged=False), block(4.1, 0.2))
        with self.assertWarnsRegex(UserWarning, "without SCF convergence"):
            system = self.load()
        np.testing.assert_allclose(system["coords"][:, 1, 0], 4.1 * BOHR)
        self.assertEqual(self.load(convergence_check=False).get_nframes(), 2)

    def test_rydberg(self):
        self.write(SCF, block(4.0, 0.1, unit="Ry"))
        data = self.load().data
        np.testing.assert_allclose(data["energies"], -1.0 * RYDBERG)
        np.testing.assert_allclose(data["forces"][0, 1, 0], 0.1 * RYDBERG / BOHR)

    def test_cubic_cell_precision(self):
        self.write(SCF, block(4.0, 0.1))
        np.testing.assert_allclose(
            self.load()["cells"][0], np.eye(3) * 7.8811 * BOHR, atol=1e-7
        )

    def test_bcc_cell_precision(self):
        a = 6.0469  # printed with half of the lattice constant: 3.02345
        volume = a**3 / 2 * BOHR**3 / 2
        text = HEADER.format(calc_type=SCF)
        for old, new in (
            ("7.881       0.000       0.000", "3.023       3.023      -3.023"),
            ("0.000       7.881       0.000", "-3.023       3.023       3.023"),
            ("0.000       0.000       7.881", "3.023      -3.023       3.023"),
        ):
            self.assertIn(old, text)
            text = text.replace(old, new)
        with open(self.file_name, "w") as fp:
            fp.write(text + block(1.0, 0.1, volume=volume))
        np.testing.assert_allclose(
            np.linalg.norm(self.load()["cells"][0], axis=1),
            np.sqrt(3) / 2 * a * BOHR,
            atol=1e-6,
        )

    def test_left_handed_cell(self):
        text = HEADER.format(calc_type=SCF)
        text = text.replace(
            "       0.000       7.881 a0", "       0.000      -7.881 a0"
        )
        with open(self.file_name, "w") as fp:
            fp.write(text + block(4.0, 0.1))
        data = self.load().data
        np.testing.assert_allclose(
            data["cells"][0], np.eye(3) * 7.8811 * BOHR, atol=1e-7
        )
        # The force on O still points away from Ni.
        bond = data["coords"][0, 1] - data["coords"][0, 0]
        np.testing.assert_allclose(np.linalg.norm(bond), 4.0 * BOHR)
        np.testing.assert_allclose(
            data["forces"][0, 1] @ bond / np.linalg.norm(bond), 0.1 * HARTREE / BOHR
        )

    def test_truncated_table(self):
        last = block(4.1, 0.2)
        self.write(MD, block(4.0, 0.1), last[: last.rindex("@ION") + 30])
        self.assertEqual(self.load().get_nframes(), 1)

    def test_nscf(self):
        self.write("NSCF calculate", block(4.0, 0.1, energy=0.0))
        with self.assertRaisesRegex(RuntimeError, "NSCF"):
            self.load()
        self.assertEqual(dpdata.System(self.file_name, fmt="rmg/log").get_nframes(), 1)

    def test_unrecorded_cell_change(self):
        self.write(
            "Structure Optimization.",
            block(4.0, 0.1),
            block(4.1, 0.2, volume=VOLUME * 1.01),
        )
        with self.assertRaisesRegex(RuntimeError, "not recorded"):
            self.load()

    def write_variable_cell(self, header, cell="7.0"):
        lattice = "".join(
            f" lattice a{ii}: "
            + " ".join(cell if ii == jj else "0.0" for jj in range(3))
            + "\n"
            for ii in range(3)
        )
        with open(self.file_name, "w") as fp:
            fp.write(header + HEADER.format(calc_type="Structure Optimization."))
            fp.write(block(3.5, 0.1) + lattice)
            fp.write(block(3.5, 0.1, volume=float(cell) ** 3 * BOHR**3 / 2))

    def test_variable_cell_convention(self):
        scale = 7.0 / 7.8811
        for header, factor in (
            ("Build Date:        Jul 31 2020  09:17:56\n", 1.0),
            ("Build Date:        Sep  9 2020  09:17:56\n", 1.0),
            ("Build Date:        Oct  2 2025  17:13:07\n", scale),
            ("    bfgs: New volume      =   343.000000\n", scale),
        ):
            with self.subTest(header=header):
                self.write_variable_cell(header)
                data = self.load().data
                np.testing.assert_allclose(data["cells"][1], np.eye(3) * 7.0 * BOHR)
                np.testing.assert_allclose(data["coords"][1, 1, 0], 3.5 * factor * BOHR)
                np.testing.assert_allclose(
                    data["forces"][1, 1, 0], 0.1 * factor * HARTREE / BOHR
                )

    def test_unknown_variable_cell_convention(self):
        self.write_variable_cell("")
        for cls in (dpdata.System, dpdata.LabeledSystem):
            with self.assertRaisesRegex(RuntimeError, "no build date"):
                cls(self.file_name, fmt="rmg/log")

    def test_not_rmg(self):
        with open(self.file_name, "w") as fp:
            fp.write("something else\n")
        with self.assertRaisesRegex(RuntimeError, "not an RMG log"):
            self.load()


if __name__ == "__main__":
    unittest.main()
