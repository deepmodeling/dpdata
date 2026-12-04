from __future__ import annotations

import unittest
from io import StringIO

import numpy as np
from comp_sys import CompLabeledSys, IsNoPBC
from context import dpdata

from dpdata.formats.dftbplus.output import read_dftb_plus


class TestDeepmdLoadAmmonia(unittest.TestCase, CompLabeledSys, IsNoPBC):
    def setUp(self):
        energy_convert = dpdata.unit.EnergyConversion("hartree", "eV").value()
        force_convert = dpdata.unit.ForceConversion(
            "hartree/bohr", "eV/angstrom"
        ).value()

        self.system_1 = dpdata.LabeledSystem(
            ("dftbplus/dftb_pin.hsd", "dftbplus/detailed.out"), fmt="dftbplus"
        )

        self.system_2 = dpdata.LabeledSystem(
            data={
                "atom_types": np.array([0, 1, 1, 1]),
                "atom_names": ["N", "H"],
                "atom_numbs": [1, 3],
                "coords": np.array(
                    [
                        [
                            [1.014150, 0.112320, 0.047370],
                            [3.909390, 0.037985, -0.101159],
                            [0.702550, -0.851820, -0.060860],
                            [0.702550, 0.603740, -0.789160],
                        ]
                    ]
                ),
                "energies": np.array([-3.2963983884]) * energy_convert,
                "forces": np.array(
                    [
                        [
                            [0.016567056203, 0.002817951422, 0.005634574270],
                            [-0.018803818530, -0.000002880649, -0.000006015442],
                            [0.001118562874, -0.005291070259, -0.000870711110],
                            [0.001118199454, 0.002475999486, -0.004757847718],
                        ]
                    ]
                )
                * force_convert,
                "cells": np.zeros((1, 3, 3)),
                "orig": np.zeros(3),
                "nopbc": True,
            }
        )
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 6

    def test_parser_reads_more_than_four_atoms(self):
        input_text = """Geometry = GenFormat {
5 C
C H
1 1 0.0 0.0 0.0
2 2 1.0 0.0 0.0
3 2 0.0 1.0 0.0
4 2 0.0 0.0 1.0
5 1 1.0 1.0 1.0
}
"""
        output_text = """Total energy: -1.0 H
Total Forces
1 0.1 0.2 0.3
2 0.4 0.5 0.6
3 0.7 0.8 0.9
4 1.0 1.1 1.2
5 1.3 1.4 1.5
"""
        symbols, coords, energy, forces = read_dftb_plus(
            StringIO(input_text), StringIO(output_text)
        )
        self.assertEqual(len(symbols), 5)
        self.assertEqual(coords.shape, (5, 3))
        self.assertEqual(forces.shape, (5, 3))
        self.assertEqual(energy, -1.0)

    def test_parser_converts_fractional_genformat_coordinates(self):
        input_text = """Geometry = GenFormat {
2 F
H O
1 1 0.5 0.0 0.0
2 2 0.0 0.5 0.0
0.1 0.2 0.3
2.0 0.0 0.0
0.0 4.0 0.0
0.0 0.0 6.0
}
"""
        output_text = """Total energy: -1.0 H
Total Forces
1 0.1 0.2 0.3
2 0.4 0.5 0.6
"""

        symbols, coords, _, _ = read_dftb_plus(
            StringIO(input_text), StringIO(output_text)
        )

        np.testing.assert_array_equal(symbols, ["H", "O"])
        np.testing.assert_allclose(
            coords,
            [[1.1, 0.2, 0.3], [0.1, 2.2, 0.3]],
        )

    def test_parser_rejects_input_without_genformat_geometry(self):
        with self.assertRaisesRegex(ValueError, "Geometry block not found"):
            read_dftb_plus(
                StringIO("Hamiltonian = DFTB {}\n"),
                StringIO("Total energy: -1.0 H\n"),
            )


class TestDftbplusPeriodic(unittest.TestCase):
    forces_text = """Total energy: -1.0 H
Total Forces
1 0.0 0.0 0.0
2 0.0 0.0 0.0
"""
    stress_text = """
Total stress tensor
1.0e-6 0.0 0.0
0.0 2.0e-6 0.0
0.0 0.0 3.0e-6
"""

    @staticmethod
    def load(input_text, output_text):
        return dpdata.LabeledSystem(
            (StringIO(input_text), StringIO(output_text)), fmt="dftbplus"
        )

    def test_supercell_keeps_cell_and_converts_stress_to_virial(self):
        input_text = """Geometry = GenFormat {
2 S
Si
1 1 0.0 0.0 0.0
2 1 1.0 1.0 1.0
0.0 0.0 0.0
5.0 0.0 0.0
0.0 5.0 0.0
0.0 0.0 5.0
}
"""
        system = self.load(input_text, self.forces_text + self.stress_text)

        self.assertFalse(system.nopbc)
        np.testing.assert_allclose(system["cells"][0], np.eye(3) * 5.0)
        # DFTB+ prints the stress in Hartree/Bohr^3 with the opposite sign to
        # ASE's, so the virial is +volume * stress.
        pressure_convert = dpdata.unit.PressureConversion(
            "hartree/bohr^3", "eV/angstrom^3"
        ).value()
        np.testing.assert_allclose(
            system["virials"][0],
            np.diag([1.0e-6, 2.0e-6, 3.0e-6]) * 125.0 * pressure_convert,
        )

    def test_fractional_geometry_keeps_cell_without_virial(self):
        input_text = """Geometry = GenFormat {
2 F
H O
1 1 0.5 0.0 0.0
2 2 0.0 0.5 0.0
0.0 0.0 0.0
2.0 0.0 0.0
0.0 4.0 0.0
0.0 0.0 6.0
}
"""
        system = self.load(input_text, self.forces_text)

        self.assertFalse(system.nopbc)
        np.testing.assert_allclose(system["cells"][0], np.diag([2.0, 4.0, 6.0]))
        np.testing.assert_allclose(
            system["coords"][0], [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]]
        )
        # Without a stress tensor in the output there is no virial label.
        self.assertNotIn("virials", system.data)

    def test_indented_stress_tensor_header_is_parsed(self):
        input_text = """Geometry = GenFormat {
2 S
Si
1 1 0.0 0.0 0.0
2 1 1.0 1.0 1.0
0.0 0.0 0.0
5.0 0.0 0.0
0.0 5.0 0.0
0.0 0.0 5.0
}
"""
        indented_stress = """
  Total stress tensor
1.0e-6 0.0 0.0
0.0 2.0e-6 0.0
0.0 0.0 3.0e-6
"""
        system = self.load(input_text, self.forces_text + indented_stress)
        pressure_convert = dpdata.unit.PressureConversion(
            "hartree/bohr^3", "eV/angstrom^3"
        ).value()
        np.testing.assert_allclose(
            system["virials"][0],
            np.diag([1.0e-6, 2.0e-6, 3.0e-6]) * 125.0 * pressure_convert,
        )


if __name__ == "__main__":
    unittest.main()
