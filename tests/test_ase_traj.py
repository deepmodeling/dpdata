from __future__ import annotations

import os
import tempfile
import unittest

import numpy as np
from comp_sys import CompLabeledSys, CompSys, IsPBC
from context import dpdata

try:
    import ase  # noqa: F401
except ModuleNotFoundError:
    skip_ase = True
else:
    skip_ase = False


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtraj1(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.multi_systems = dpdata.MultiSystems.from_file(
            "ase_traj/HeAlO.traj", fmt="ase/structure"
        )
        self.system_1 = self.multi_systems.systems["Al0He4O0"]
        self.system_2 = dpdata.LabeledSystem("ase_traj/Al0He4O0", fmt="deepmd")
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 4


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtraj2(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.system_temp0 = dpdata.MultiSystems.from_file(
            file_name="ase_traj/HeAlO.traj", fmt="ase/structure"
        )
        self.system_1 = self.system_temp0.systems["Al2He1O3"]  # .sort_atom_types()
        self.system_temp1 = dpdata.LabeledSystem("ase_traj/Al2He1O3", fmt="deepmd")
        self.system_temp2 = dpdata.LabeledSystem("ase_traj/Al4He4O6", fmt="deepmd")
        self.system_temp3 = dpdata.MultiSystems(self.system_temp2, self.system_temp1)
        self.system_2 = self.system_temp3.systems["Al2He1O3"]
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 4


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtraj3(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.system_1 = dpdata.System("ase_traj/MoS2", fmt="deepmd")
        self.system_2 = dpdata.System("ase_traj/MoS2.traj", fmt="ase/traj")
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 4


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtraj3Labeled(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.system_1 = dpdata.LabeledSystem("ase_traj/MoS2", fmt="deepmd")
        self.system_2 = dpdata.LabeledSystem("ase_traj/MoS2.traj", fmt="ase/traj")
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 4


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtraj4(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.system_1 = dpdata.System("ase_traj/MoS2", fmt="deepmd")
        self.system_1.to(file_name="ase_traj/tmp.traj", fmt="ase/traj")
        self.system_2 = dpdata.System("ase_traj/tmp.traj", fmt="ase/traj")
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 4


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtraj4Labeled(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.system_1 = dpdata.LabeledSystem("ase_traj/MoS2", fmt="deepmd")
        self.system_1.to(file_name="ase_traj/tmp1.traj", fmt="ase/traj")
        self.system_2 = dpdata.LabeledSystem("ase_traj/tmp1.traj", fmt="ase/traj")
        self.places = 6
        self.e_places = 6
        self.f_places = 6
        self.v_places = 4


@unittest.skipIf(skip_ase, "skip ase related test. install ase to fix")
class TestASEtrajMixedVirials(unittest.TestCase):
    def test_nine_values_and_matrix(self):
        from ase import Atoms
        from ase.calculators.singlepoint import SinglePointCalculator
        from ase.io.trajectory import Trajectory

        virials = np.arange(18.0).reshape(2, 3, 3)
        with tempfile.TemporaryDirectory() as tmpdir:
            file_name = os.path.join(tmpdir, "mixed.traj")
            with Trajectory(file_name, "w") as traj:
                for virial in (virials[0].ravel(), virials[1]):
                    atoms = Atoms("H", cell=[5, 5, 5], pbc=True)
                    atoms.info["virial"] = virial
                    atoms.calc = SinglePointCalculator(
                        atoms, energy=0.0, forces=np.zeros((1, 3))
                    )
                    traj.write(atoms)
            system = dpdata.LabeledSystem(file_name, fmt="ase/traj")
        np.testing.assert_array_equal(system.data["virials"], virials)


if __name__ == "__main__":
    unittest.main()
