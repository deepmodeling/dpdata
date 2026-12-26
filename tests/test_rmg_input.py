from __future__ import annotations

import os
import re
import tempfile
import unittest

import numpy as np
from context import dpdata

from dpdata.unit import LengthConversion

BOHR = LengthConversion("bohr", "angstrom").value()


def make_system(cell, frac, names=("Ni", "O"), types=(0, 1)):
    cells = np.array([cell], dtype=float)
    types = np.array(types)
    return dpdata.System(
        data={
            "atom_names": list(names),
            "atom_numbs": [int(np.sum(types == ii)) for ii in range(len(names))],
            "atom_types": types,
            "cells": cells,
            "coords": np.array([frac], dtype=float) @ cells,
            "orig": np.zeros(3),
        }
    )


class TestRMGInput(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.cell = np.array([[4.0, 0.1, 0.0], [0.2, 4.5, 0.0], [0.0, 0.3, 5.0]])
        self.frac = np.array([[0.0, 0.0, 0.0], [-0.25, 0.5, 1.5]])
        self.system = make_system(self.cell, self.frac)

    def write(self, system=None, **kwargs):
        """Write an input and parse it into a dict of option values."""
        file_name = os.path.join(self.tmpdir.name, "input")
        (system or self.system).to("rmg/input", file_name, **kwargs)
        with open(file_name) as fp:
            text = fp.read()
        return {kk: vv.strip() for kk, vv in re.findall(r'(\w+) = "([^"]*)"', text)}

    @staticmethod
    def lattice(options):
        return np.array(options["lattice_vector"].split(), dtype=float).reshape(3, 3)

    @staticmethod
    def atoms(options):
        return [line.split() for line in options["atoms"].splitlines()]

    def test_structure(self):
        options = self.write()
        self.assertEqual(options["calculation_mode"], "Quench Electrons")
        self.assertEqual(options["bravais_lattice_type"], "None")
        self.assertEqual(options["lattice_units"], "Bohr")
        self.assertEqual(options["atomic_coordinate_type"], "Cell Relative")
        np.testing.assert_allclose(self.lattice(options), self.cell / BOHR, atol=1e-10)
        atoms = self.atoms(options)
        self.assertEqual([aa[0] for aa in atoms], ["Ni", "O"])
        np.testing.assert_allclose(
            np.array([aa[1:4] for aa in atoms], dtype=float),
            [[0, 0, 0], [0.75, 0.5, 0.5]],
            atol=1e-11,
        )
        self.assertEqual(atoms[0][4:], ["1", "1", "1"])

    def test_tiny_negative_coordinate(self):
        self.system.data["coords"][0, 0, 0] = -1e-15
        xx = float(self.atoms(self.write())[0][1])
        self.assertEqual(xx, 0.0)

    def test_options(self):
        options = self.write(
            calculation_mode="Relax Structure",
            wavefunction_grid=np.array([32, 36, 40]),
            kpoint_mesh=(2, 2, 1),
            stress=True,
            use_symmetry=False,
            pseudopotential={"Ni": "Ni.UPF", "O": "O.UPF"},
            energy_convergence_criterion=1e-9,
        )
        self.assertEqual(options["calculation_mode"], "Relax Structure")
        self.assertEqual(options["wavefunction_grid"], "32 36 40")
        self.assertEqual(options["kpoint_mesh"], "2 2 1")
        self.assertEqual(options["stress"], "true")
        self.assertEqual(options["use_symmetry"], "false")
        self.assertEqual(options["pseudopotential"], "Ni Ni.UPF  O O.UPF")
        self.assertEqual(float(options["energy_convergence_criterion"]), 1e-9)

    def test_invalid_options(self):
        for value in ("run #1", 'a "quote"', "a=b", "", "two\nlines"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.write(description=value)
        with self.assertRaisesRegex(ValueError, "cannot be overridden"):
            self.write(a_length=10.0)

    def test_kpoints(self):
        rows = [[0, 0, 0, 1], [0.5, 0, 0, 3]]
        for value in (rows, np.array(rows), "0 0 0 1\n0.5 0 0 3\n"):
            with self.subTest(value=value):
                options = self.write(kpoints=value)
                lines = options["kpoints"].splitlines()
                self.assertEqual(len(lines), 2)
                np.testing.assert_allclose(
                    np.array([line.split() for line in lines], dtype=float), rows
                )
                self.assertEqual(options["kpoint_mesh"], "0 0 0")
                self.assertEqual(options["use_symmetry"], "0")
        self.assertEqual(
            self.write(kpoints=[0, 0, 0.5])["kpoints"].split(), ["0.0", "0.0", "0.5"]
        )
        options = self.write(
            kpoints=rows, calculation_mode="Band Structure Only", kpoint_mesh=[2, 2, 2]
        )
        self.assertEqual(options["kpoint_mesh"], "2 2 2")

    def test_invalid_kpoints(self):
        rows = [[0, 0, 0], [0.5, 0, 0]]
        for kwargs in (
            {"kpoints": [[0, 0], [0.5, 0]]},
            {"kpoints": "0 0 0 1 0.5 0 0 3"},
            {"kpoints": "0 0 x"},
            {"kpoints": ""},
            {"kpoints": [0, 0, np.nan]},
            {"kpoints": rows, "kpoint_mesh": [2, 2, 2]},
            {"kpoints": rows, "use_symmetry": True},
            {"kpoints": rows, "use_symmetry": 2},
        ):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                self.write(**kwargs)

    def test_frame_idx(self):
        frame = make_system(self.cell * 1.1, self.frac)
        self.system.append(frame)
        np.testing.assert_allclose(
            self.lattice(self.write(frame_idx=1)), self.cell * 1.1 / BOHR, atol=1e-10
        )

    def test_move_flags(self):
        self.system.data["move"] = np.array(
            [[[False, False, False], [True, True, False]]]
        )
        atoms = self.atoms(self.write())
        self.assertEqual(atoms[0][4:], ["0", "0", "0"])
        self.assertEqual(atoms[1][4:], ["1", "1", "0"])

    def test_init_spin(self):
        atoms = self.atoms(self.write(spin_polarization=True, init_spin={"Ni": 0.25}))
        self.assertEqual([float(aa[7]) for aa in atoms], [0.25, 0.0])
        atoms = self.atoms(self.write(spin_polarization=True, init_spin=[0.1, -0.2]))
        self.assertEqual([float(aa[7]) for aa in atoms], [0.1, -0.2])
        atoms = self.atoms(
            self.write(noncollinear=True, init_spin={"Ni": (0.25, 90, 45)})
        )
        self.assertEqual([float(xx) for xx in atoms[0][7:]], [0.25, 90, 45])
        self.assertEqual(len(atoms[1]), 10)

    def test_invalid_init_spin(self):
        for kwargs in (
            {"spin_polarization": True},
            {"spinorbit": True},
            {"init_spin": [0.1]},
            {"init_spin": {"Fe": 0.1}},
            {"init_spin": [0.6, 0.0]},
            {"init_spin": [np.nan, 0.0]},
            {"noncollinear": True, "init_spin": {"Ni": (0.1, np.inf, 0)}},
            {"noncollinear": True, "init_spin": [0.1, 0.1]},
        ):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                self.write(**kwargs)

    def test_unsupported_systems(self):
        with self.assertRaisesRegex(ValueError, "element symbols"):
            self.write(make_system(self.cell, self.frac, names=("TYPE_0", "O")))
        self.system.data["nopbc"] = True
        with self.assertRaisesRegex(ValueError, "periodic"):
            self.write()

    def test_lattice_mistaken_for_bcc(self):
        # Primitive cell of anatase (Quantum ESPRESSO ibrav=7) in the orientation
        # used by dpdata. RMG 7.1 would replace it by a cubic cell with 1.8 times
        # the volume.
        aa, cc = 3.78, 9.5
        cell = np.array([[aa, -aa, cc], [aa, aa, cc], [-aa, -aa, cc]]) / 2
        cell = np.linalg.cholesky(cell @ cell.T)
        lattice = self.lattice(self.write(make_system(cell, self.frac)))
        lengths = np.linalg.norm(lattice, axis=1)
        self.assertGreater(lengths[2] - lengths[0], 2e-5)
        np.testing.assert_allclose(lattice, cell / BOHR, atol=5e-5)

    def test_cubic_lattices_are_unchanged(self):
        for cell in (
            np.eye(3) * 4,
            (np.ones((3, 3)) - np.eye(3)) * 2,
            np.array([[1, 1, -1], [-1, 1, 1], [1, -1, 1]]) * 2,
        ):
            lattice = self.lattice(self.write(make_system(cell, self.frac)))
            np.testing.assert_allclose(lattice, cell / BOHR, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
