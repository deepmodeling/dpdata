from __future__ import annotations

import os
import unittest
from io import StringIO

import numpy as np
from context import dpdata
from poscars.poscar_ref_oh import TestPOSCARoh


class TestDump(unittest.TestCase, TestPOSCARoh):
    def setUp(self):
        self.system = dpdata.System(
            os.path.join("poscars", "conf_unfold.dump"), type_map=["O", "H"]
        )


class TestDump2(unittest.TestCase, TestPOSCARoh):
    def setUp(self):
        self.tmp_system = dpdata.System(
            os.path.join("poscars", "conf_unfold.dump"), type_map=["O", "H"]
        )
        self.system = self.tmp_system.sub_system([1])

    def test_nframes(self):
        self.assertEqual(self.tmp_system.get_nframes(), 2)


class TestDumpUnwrap(unittest.TestCase, TestPOSCARoh):
    def setUp(self):
        self.unwrap = True
        self.system = dpdata.System(
            os.path.join("poscars", "conf_unfold.dump"),
            type_map=["O", "H"],
            unwrap=self.unwrap,
        )


class TestDumpImageFlags(unittest.TestCase):
    def test_incomplete_image_flag(self):
        frame = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0 4
0 4
0 4
ITEM: ATOMS id type xs ys zs ix iy iz
1 1 .25 .5 .75 0 0 {}
"""
        dump = frame.format(1) + frame.format("-")
        with self.assertWarnsRegex(UserWarning, "incomplete frame 1 .*unparsable atom"):
            system = dpdata.System(StringIO(dump), fmt="lammps/dump", unwrap=True)
        np.testing.assert_allclose(system["coords"], [[[1, 2, 7]]])

        wrapped = dpdata.System(StringIO(dump), fmt="lammps/dump")
        self.assertEqual(wrapped.get_nframes(), 2)
        explicit = dump.replace("xs ys zs", "xsu ysu zsu")
        system = dpdata.System(StringIO(explicit), fmt="lammps/dump", unwrap=True)
        self.assertEqual(system.get_nframes(), 2)

    def test_triclinic_images(self):
        # Cell vectors (8, 0, 0), (2, 6, 0), (-1, 1, 4), origin (-2, -3, -1).
        for columns, first, second in [
            ("x y z", "0.25 0.75 2", "2.5 0.5 1"),
            ("xs ys zs", "0.25 0.5 0.75", "0.5 0.5 0.5"),
            ("xu yu zu", "4.25 -3.25 10", "2.5 0.5 1"),
        ]:
            with self.subTest(columns=columns):
                dump = f"""ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS xy xz yz pp pp pp
-3 8 2
-3 4 -1
-1 3 1
ITEM: ATOMS id type {columns} iz ix iy
2 1 {second} 0 0 0
1 1 {first} 2 1 -1
"""
                system = dpdata.System(StringIO(dump), fmt="lammps/dump", unwrap=True)
                np.testing.assert_allclose(
                    system["coords"][0], [[6.25, -0.25, 11], [4.5, 3.5, 2]]
                )


if __name__ == "__main__":
    unittest.main()
