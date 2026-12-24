from __future__ import annotations

import os
import unittest

import numpy as np
from pwmat.config_ref_ch4 import Testconfigch4

import dpdata
from dpdata.formats.pwmat.atomconfig import to_system_data


class Testconfig(unittest.TestCase, Testconfigch4):
    def setUp(self):
        self.system = dpdata.System()
        self.system.from_pwmat_atomconfig(os.path.join("pwmat", "atom.config"))


class TestpwmatconfigTypeMap(unittest.TestCase):
    def setUp(self):
        sys0 = dpdata.System("pwmat/atom.config", fmt="atom.config")
        sys0.data["atom_names"] = ["A", "H", "B", "C", "D"]
        sys0.data["atom_numbs"] = [0, 1, 0, 1, 0]
        sys0.data["atom_types"] = np.array([0, 0, 0, 1], dtype=int)
        sys1 = dpdata.System(
            "pwmat/atom.config",
            fmt="pwmat/atom.config",
            type_map=["A", "H", "B", "C", "D"],
        )
        self.system_1 = sys0
        self.system_2 = sys1
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 6


class TestpwmatconfigUnsortedSpecies(unittest.TestCase):
    def test_species_follow_coordinates(self):
        # atoms are not ordered by atomic number in the file
        lines = [
            "3",
            "LATTICE",
            "10.0 0.0 0.0",
            "0.0 10.0 0.0",
            "0.0 0.0 10.0",
            "POSITION",
            "8 0.1 0.1 0.1 1 1 1",
            "1 0.2 0.2 0.2 1 1 1",
            "6 0.3 0.3 0.3 1 1 1",
        ]
        data = to_system_data(lines)
        self.assertEqual(data["atom_names"], ["H", "C", "O"])
        self.assertEqual(data["atom_numbs"], [1, 1, 1])
        np.testing.assert_allclose(
            data["coords"][0], [[2.0, 2.0, 2.0], [3.0, 3.0, 3.0], [1.0, 1.0, 1.0]]
        )


if __name__ == "__main__":
    unittest.main()
