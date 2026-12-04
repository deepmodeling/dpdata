from __future__ import annotations

import os
import shutil
import tempfile
import unittest

import numpy as np
from context import dpdata
from test_vasp_poscar_dump import myfilecmp

from dpdata.formats.abacus.stru import parse_pos_oneline


class TestStruDump(unittest.TestCase):
    def setUp(self):
        self.system_ch4 = dpdata.System("abacus.scf/STRU.ch4", fmt="stru")

    def tearDown(self):
        if os.path.isfile("STRU_tmp"):
            os.remove("STRU_tmp")

    def test_dump_stru(self):
        self.system_ch4.to(
            "stru",
            "STRU_tmp",
            mass=[12, 1],
            pp_file=["C.upf", "H.upf"],
            numerical_orbital=["C.orb", "H.orb"],
            numerical_descriptor="jle.orb",
        )
        myfilecmp(self, "abacus.scf/stru_test", "STRU_tmp")

    def test_read_stru(self):
        my_sys = dpdata.System("abacus.scf/stru_test", fmt="stru")
        self.assertEqual(my_sys.data["pp_files"], ["C.upf", "H.upf"])
        self.assertEqual(my_sys.data["orb_files"], ["C.orb", "H.orb"])
        self.assertEqual(my_sys.data["dpks_descriptor"], "jle.orb")
        my_sys.to("stru", "STRU_tmp")
        with open("STRU_tmp") as f:
            c = f.read()
        self.assertTrue("ATOMIC_SPECIES\nC 12.000 C.upf\nH 1.000 H.upf" in c)
        self.assertTrue("NUMERICAL_ORBITAL\nC.orb\nH.orb" in c)
        self.assertTrue("NUMERICAL_DESCRIPTOR\njle.orb" in c)

    def test_dump_stru_without_pporb(self):
        self.system_ch4.to("stru", "STRU_tmp", mass=[12, 1])
        self.assertTrue(os.path.isfile("STRU_tmp"))

    def test_dumpStruLinkFile(self):
        os.makedirs("abacus.scf/tmp", exist_ok=True)
        self.system_ch4.to(
            "stru",
            "abacus.scf/tmp/STRU_tmp",
            mass=[12, 1],
            pp_file=["abacus.scf/C.upf", "abacus.scf/H.upf"],
            numerical_orbital=["abacus.scf/C.orb", "abacus.scf/H.orb"],
            numerical_descriptor="abacus.scf/jle.orb",
            link_file=True,
        )
        myfilecmp(self, "abacus.scf/stru_test", "abacus.scf/tmp/STRU_tmp")

        self.assertTrue(os.path.islink("abacus.scf/tmp/C.upf"))
        self.assertTrue(os.path.islink("abacus.scf/tmp/H.upf"))
        self.assertTrue(os.path.islink("abacus.scf/tmp/C.orb"))
        self.assertTrue(os.path.islink("abacus.scf/tmp/H.orb"))
        self.assertTrue(os.path.islink("abacus.scf/tmp/jle.orb"))

        if os.path.isdir("abacus.scf/tmp"):
            shutil.rmtree("abacus.scf/tmp")

    def test_dump_stru_pporb_mismatch(self):
        with self.assertRaises(KeyError, msg="pp_file is a dict and lack of pp for H"):
            self.system_ch4.to(
                "stru",
                "STRU_tmp",
                mass=[12, 1],
                pp_file={"C": "C.upf", "O": "O.upf"},
                numerical_orbital={"C": "C.orb", "H": "H.orb"},
            )

        with self.assertRaises(
            ValueError, msg="pp_file is a list and lack of pp for H"
        ):
            self.system_ch4.to(
                "stru",
                "STRU_tmp",
                mass=[12, 1],
                pp_file=["C.upf"],
                numerical_orbital={"C": "C.orb", "H": "H.orb"},
            )

        with self.assertRaises(
            KeyError, msg="numerical_orbital is a dict and lack of orbital for H"
        ):
            self.system_ch4.to(
                "stru",
                "STRU_tmp",
                mass=[12, 1],
                pp_file={"C": "C.upf", "H": "H.upf"},
                numerical_orbital={"C": "C.orb", "O": "O.orb"},
            )

        with self.assertRaises(
            ValueError, msg="numerical_orbital is a list and lack of orbital for H"
        ):
            self.system_ch4.to(
                "stru",
                "STRU_tmp",
                mass=[12, 1],
                pp_file=["C.upf", "H.upf"],
                numerical_orbital=["C.orb"],
            )

    def test_dump_spinconstrain(self):
        self.system_ch4.to(
            "stru",
            "STRU_tmp",
            mass=[12, 1],
            pp_file={"C": "C.upf", "H": "H.upf"},
            numerical_orbital={"C": "C.orb", "H": "H.orb"},
            mag=[4, [1, 1, 1], 1, 1, 1],
            sc=[True, True, [True, False, True], False, True],
            move=[1, 1, 1, 0, 0],
            angle1=[None, None, 100, 90, 80],
            angle2=[100, 90, 80, 70, None],
            lambda_=[[0.1, 0.2, 0.3], [0.4, 0.5, 0.6], [0.7, 0.8, 0.9], None, None],
        )

        assert os.path.isfile("STRU_tmp")
        with open("STRU_tmp") as f:
            c = f.read()

        with open("abacus.scf/stru.ref") as f:
            stru_ref = f.read()
        assert c == stru_ref

    def test_dump_spin(self):
        sys_tmp = dpdata.System("abacus.scf/stru.ref", fmt="stru")
        sys_tmp.data["spins"] = [
            [[1, 2, 3], [4, 5, 6], [1, 1, 1], [2, 2, 2], [3, 3, 3]]
        ]
        sys_tmp.to(
            "stru",
            "STRU_tmp",
            mass=[12, 1],
            pp_file=["C.upf", "H.upf"],
            numerical_orbital=["C.orb", "H.orb"],
        )
        assert os.path.isfile("STRU_tmp")
        with open("STRU_tmp") as f:
            c = f.read()
        stru_ref = """C
0.0
1
5.192682633809 4.557725978258 4.436846615358 1 1 1 mag 1.000000000000 2.000000000000 3.000000000000
H
0.0
4
5.416431453540 4.011298860305 3.511161492417 1 1 1 mag 4.000000000000 5.000000000000 6.000000000000
4.131588222365 4.706745191323 4.431136645083 1 1 1 mag 1.000000000000 1.000000000000 1.000000000000
5.630930319126 5.521640894956 4.450356541303 0 0 0 mag 2.000000000000 2.000000000000 2.000000000000
5.499851012568 4.003388899277 5.342621842622 0 0 0 mag 3.000000000000 3.000000000000 3.000000000000
"""
        self.assertTrue(stru_ref in c)

    def test_dump_move_from_vasp(self):
        self.system = dpdata.System()
        self.system.from_vasp_poscar(os.path.join("poscars", "POSCAR.oh.c"))
        self.system.to(
            "abacus/stru",
            "STRU_tmp",
            pp_file={"O": "O.upf", "H": "H.upf"},
        )
        assert os.path.isfile("STRU_tmp")
        with open("STRU_tmp") as f:
            c = f.read()

        stru_ref = """O
0.0
1
0.000000000000 0.000000000000 0.000000000000 1 1 0
H
0.0
1
1.262185604418 0.701802783513 0.551388341420 0 0 0
"""
        self.assertTrue(stru_ref in c)

        self.system.to(
            "abacus/stru",
            "STRU_tmp",
            pp_file={"O": "O.upf", "H": "H.upf"},
            move=[[True, False, True], [False, True, False]],
        )
        assert os.path.isfile("STRU_tmp")
        with open("STRU_tmp") as f:
            c = f.read()

        stru_ref = """O
0.0
1
0.000000000000 0.000000000000 0.000000000000 1 0 1
H
0.0
1
1.262185604418 0.701802783513 0.551388341420 0 1 0
"""
        self.assertTrue(stru_ref in c)

    def test_dump_chaotic_atomic_species(self):
        import copy

        import numpy as np

        temp_system = copy.deepcopy(self.system_ch4)
        temp_system.data["atom_types"] = np.array([1, 0, 1, 1, 1])
        temp_system.data["coords"] = np.array(
            [[[1, 1, 1], [0, 0, 0], [2, 2, 2], [3, 3, 3], [4, 4, 4]]]
        )
        temp_system.data["move"] = np.array(
            [[[1, 0, 0], [0, 1, 1], [1, 1, 1], [1, 1, 1], [1, 1, 1]]]
        )
        velocity = np.array([[1, 1, 1], [2, 2, 2], [3, 3, 3], [4, 4, 4], [5, 5, 5]])
        mag = np.array(
            [[11, 11, 11], [22, 22, 22], [33, 33, 33], [44, 44, 44], [55, 55, 55]]
        )
        constrain = np.array([1, 0, 1, 0, 1])
        sc = np.array([[0, 1, 1], [0, 0, 1], [1, 1, 1], [1, 1, 1], [1, 1, 1]])
        lambda_ = np.array(
            [
                [0.1, 0.2, 0.3],
                [0.4, 0.5, 0.6],
                [0.7, 0.8, 0.9],
                [1.0, 1.1, 1.2],
                [1.3, 1.4, 1.5],
            ]
        )
        temp_system.to(
            "stru",
            "STRU_tmp",
            velocity=velocity,
            mag=mag,
            constrain=constrain,
            sc=sc,
            lambda_=lambda_,
        )

        assert os.path.isfile("STRU_tmp")
        with open("STRU_tmp") as f:
            lines = f.read()
        ref_c = """C
0.0
1
0.000000000000 0.000000000000 0.000000000000 0 1 1 v 2.000000000000 2.000000000000 2.000000000000 mag 22.000000000000 22.000000000000 22.000000000000 sc 0 0 1 lambda 0.400000000000 0.500000000000 0.600000000000
H
0.0
4
1.000000000000 1.000000000000 1.000000000000 1 0 0 v 1.000000000000 1.000000000000 1.000000000000 mag 11.000000000000 11.000000000000 11.000000000000 sc 0 1 1 lambda 0.100000000000 0.200000000000 0.300000000000
2.000000000000 2.000000000000 2.000000000000 1 1 1 v 3.000000000000 3.000000000000 3.000000000000 mag 33.000000000000 33.000000000000 33.000000000000 sc 1 1 1 lambda 0.700000000000 0.800000000000 0.900000000000
3.000000000000 3.000000000000 3.000000000000 1 1 1 v 4.000000000000 4.000000000000 4.000000000000 mag 44.000000000000 44.000000000000 44.000000000000 sc 1 1 1 lambda 1.000000000000 1.100000000000 1.200000000000
4.000000000000 4.000000000000 4.000000000000 1 1 1 v 5.000000000000 5.000000000000 5.000000000000 mag 55.000000000000 55.000000000000 55.000000000000 sc 1 1 1 lambda 1.300000000000 1.400000000000 1.500000000000"""

        self.assertTrue(ref_c in lines)


class TestStruRepeatAtomtype(unittest.TestCase):
    def test_read_stru_with_repeat_atomtype(self):
        sys_tmp = dpdata.System("abacus.scf/STRU-repeat-atomtype.ch4", fmt="stru")
        self.assertEqual(sys_tmp.data["atom_names"], ["C", "H"])
        self.assertEqual(sys_tmp.data["atom_numbs"], [1, 4])
        self.assertEqual(sys_tmp.data["atom_types"].tolist(), [0, 1, 1, 1, 1])
        self.assertEqual(sys_tmp.data["masses"].tolist(), [1.0, 1.0])
        self.assertEqual(
            sys_tmp.data["pp_files"], ["C_ONCV_PBE-1.0.upf", "H_ONCV_PBE-1.0.upf"]
        )
        self.assertEqual(sys_tmp.data["orb_files"], ["c.orb", "h.orb"])
        self.assertEqual(sys_tmp.data["coords"].shape, (1, 5, 3))

    def test_dump_stru_with_repeat_atomtype(self):
        sys_tmp = dpdata.System("abacus.scf/STRU-repeat-atomtype.ch4", fmt="stru")
        sys_tmp.to("stru", "STRU_tmp", mass=[12, 1])
        with open("STRU_tmp") as f:
            c = f.read()
        self.assertTrue(
            "ATOMIC_SPECIES\nC 12.000 C_ONCV_PBE-1.0.upf\nH 1.000 H_ONCV_PBE-1.0.upf"
            in c
        )
        self.assertTrue("H\n0.0\n4\n" in c)
        os.remove("STRU_tmp")

    def test_read_stru_with_conflicting_duplicate_atomtype(self):
        with self.assertRaisesRegex(
            RuntimeError,
            "Conflicting duplicate species 'H'.*mass 2.0 != 1.0",
        ):
            dpdata.System("abacus.scf/STRU-conflict-atomtype.ch4", fmt="stru")

    def test_validate_duplicate_species(self):
        from dpdata.formats.abacus.stru import validate_duplicate_species

        validate_duplicate_species(
            ["C", "H", "H"],
            [1.0, 1.0, 1.0],
            ["C.upf", "H.upf", "H.upf"],
            ["c.orb", "h.orb", "h.orb"],
        )
        with self.assertRaisesRegex(RuntimeError, "mass"):
            validate_duplicate_species(
                ["C", "H", "H"],
                [1.0, 1.0, 2.0],
                ["C.upf", "H.upf", "H.upf"],
                ["c.orb", "h.orb", "h.orb"],
            )
        with self.assertRaisesRegex(RuntimeError, "pp_file"):
            validate_duplicate_species(
                ["C", "H", "H"],
                [1.0, 1.0, 1.0],
                ["C.upf", "H.upf", "O.upf"],
                ["c.orb", "h.orb", "h.orb"],
            )
        with self.assertRaisesRegex(RuntimeError, "orb_file"):
            validate_duplicate_species(
                ["C", "H", "H"],
                [1.0, 1.0, 1.0],
                ["C.upf", "H.upf", "H.upf"],
                ["c.orb", "h.orb", "o.orb"],
            )


class TestABACUSParseStru(unittest.TestCase):
    def test_parse_pos_oneline(self):
        pos, move, velocity, magmom, angle1, angle2, constrain, lambda1 = (
            parse_pos_oneline(
                "1.0 2.0 3.0 1 1 1 mag 1.0 2.0 3.0 v 1 1 1 angle1 100 angle2 90 sc 1 0 1 lambda 0.1 0.2 0.3"
            )
        )
        self.assertEqual(pos, [1.0, 2.0, 3.0])
        self.assertEqual(move, [1, 1, 1])
        self.assertEqual(velocity, [1.0, 1.0, 1.0])
        self.assertEqual(magmom, [1.0, 2.0, 3.0])
        self.assertEqual(angle1, 100)
        self.assertEqual(angle2, 90)
        self.assertEqual(constrain, [1, 0, 1])
        self.assertEqual(lambda1, [0.1, 0.2, 0.3])

        pos, move, velocity, magmom, angle1, angle2, constrain, lambda1 = (
            parse_pos_oneline("1 2 3 mag 1 sc 1 lambda 0.1")
        )
        self.assertEqual(pos, [1, 2, 3])
        self.assertEqual(move, None)
        self.assertEqual(velocity, None)
        self.assertEqual(magmom, 1.0)
        self.assertEqual(angle1, None)
        self.assertEqual(angle2, None)
        self.assertEqual(constrain, 1)
        self.assertEqual(lambda1, 0.1)

    def test_parse_stru_error(self):
        line = "1.0 2.0 3.0 1 1"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 mag 1.0 3.0 v 1 1 1"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 mag 1 2 3 4"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 v 1"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 v 1 1"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 v 1 1 1 1"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 1"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 angle1 "
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 angle1 1 2"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 1 1 1 angle2"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 angle2 1 2"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 sc"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 sc 1 2"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 lambda"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 lambda 1 2"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 lambda 1 2 3 4"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

        line = "1.0 2.0 3.0 m 1 1 1 f 0.1 0.2"
        self.assertRaises(RuntimeError, parse_pos_oneline, line), line

    def test_parse_pos_oneline_force(self):
        # ABACUS writes forces into output STRU files (STRU_NOW, STRU_FINAL, ...)
        for key in ("f", "force", "forces"):
            pos, move, velocity, magmom, angle1, angle2, constrain, lambda1 = (
                parse_pos_oneline(f"1.0 2.0 3.0 m 1 0 1 {key} 0.1 -0.2 0.3 mag 2.0")
            )
            self.assertEqual(pos, [1.0, 2.0, 3.0])
            self.assertEqual(move, [1, 0, 1])
            self.assertEqual(magmom, 2.0)
            self.assertIsNone(velocity)
            self.assertIsNone(angle1)
            self.assertIsNone(angle2)
            self.assertIsNone(constrain)
            self.assertIsNone(lambda1)


class TestABACUSStruCoordinateTypes(unittest.TestCase):
    # LATTICE_CONSTANT is 2 bohr = 1.058354421806 angstrom (CODATA 2018 bohr
    # radius, as in dpdata.unit), written out instead of taken from bohr2ang so
    # that a wrong celldm * bohr2ang conversion makes the test fail
    celldm = 2.0
    alat = 1.058354421806
    # non-orthogonal cell, in units of LATTICE_CONSTANT
    lattice = np.array([[3.0, 0.0, 0.0], [-1.5, 2.6, 0.0], [0.4, 0.3, 10.0]])
    cell = lattice * alat  # angstrom
    direct = np.array([[0.1, 0.2, 0.3], [0.6, 0.7, 0.8]])

    def read_stru(self, coord_type, positions, extra="", lattice=None):
        if lattice is None:
            lattice = self.lattice
        lattice = "\n".join(" ".join(f"{x:.12f}" for x in row) for row in lattice)
        atoms = "\n".join(
            " ".join(f"{x:.12f}" for x in pos) + " m 1 1 1" + extra for pos in positions
        )
        stru = f"""ATOMIC_SPECIES
Si 28.0850 Si.upf

LATTICE_CONSTANT
{self.celldm}

LATTICE_VECTORS
{lattice}

ATOMIC_POSITIONS
{coord_type}

Si
0.0
{len(positions)}
{atoms}
"""
        with tempfile.TemporaryDirectory() as tmpdir:
            fname = os.path.join(tmpdir, "STRU")
            with open(fname, "w") as f:
                f.write(stru)
            return dpdata.System(fname, fmt="abacus/stru")["coords"][0]

    def test_coordinate_types(self):
        cart = self.direct @ self.cell  # angstrom
        half = self.cell.sum(axis=0) / 2
        cases = {
            "Direct": self.direct,
            "Cartesian": self.direct @ self.lattice,  # in units of LATTICE_CONSTANT
            "Cartesian_angstrom": cart,
            "Cartesian_au": self.direct @ self.lattice * self.celldm,  # in bohr
            # origin at half of the sum of the cell vectors, along the named axes
            "Cartesian_angstrom_center_xy": cart - half * [1, 1, 0],
            "Cartesian_angstrom_center_xz": cart - half * [1, 0, 1],
            "Cartesian_angstrom_center_yz": cart - half * [0, 1, 1],
            "Cartesian_angstrom_center_xyz": cart - half,
        }
        for coord_type, positions in cases.items():
            with self.subTest(coord_type=coord_type):
                np.testing.assert_allclose(
                    self.read_stru(coord_type, positions), cart, atol=1e-8
                )

    def test_center_origin_matches_abacus(self):
        # Lattice and xyz center from ABACUS's own unit test
        # CalculateLatticeCenterNonCubic (source/source_cell/test/read_atoms_hlp_test.cpp);
        # for xy/xz/yz, calculate_lattice_center keeps only the named components.
        # With the Direct (0.5, 0.5, 0) reading of the docs, xy would give (5, 3, 0).
        lattice = np.array([[8.0, 0.0, 0.0], [2.0, 6.0, 0.0], [1.0, 1.0, 10.0]])
        centers = {  # in units of LATTICE_CONSTANT
            "xy": [5.5, 3.5, 0.0],
            "xz": [5.5, 0.0, 5.0],
            "yz": [0.0, 3.5, 5.0],
            "xyz": [5.5, 3.5, 5.0],
        }
        offsets = np.array([[0.0, 0.0, 0.0], [1.0, -0.5, 2.0]])  # angstrom
        for axes, center in centers.items():
            with self.subTest(axes=axes):
                coords = self.read_stru(
                    f"Cartesian_angstrom_center_{axes}", offsets, lattice=lattice
                )
                np.testing.assert_allclose(
                    coords, np.array(center) * self.alat + offsets, atol=1e-8
                )

    def test_center_origin_matches_abacus_run(self):
        # STRU.center_* were read by ABACUS v3.10.1 (conda-forge build, one relax
        # step with fixed atoms), and STRU_ION_D.center_* is the Direct STRU it
        # wrote back. Lattice: CalculateLatticeCenterNonCubic, as in
        # test_center_origin_matches_abacus, with LATTICE_CONSTANT = 2 bohr.
        # ABACUS 3.10.1 converts angstrom with a bohr radius of 0.529177, so the
        # positions agree to about 3e-6 angstrom. With the Direct (0.5, 0.5, 0)
        # reading of the docs, xy/xz/yz would be off by 0.5 to 1.6 angstrom.
        for axes in ("xy", "xz", "yz", "xyz"):
            with self.subTest(axes=axes):
                read = dpdata.System(
                    f"abacus.stru.center/STRU.center_{axes}", fmt="abacus/stru"
                )
                ref = dpdata.System(
                    f"abacus.stru.center/STRU_ION_D.center_{axes}", fmt="abacus/stru"
                )
                np.testing.assert_allclose(read["cells"], ref["cells"], atol=1e-10)
                np.testing.assert_allclose(read["coords"], ref["coords"], atol=1e-5)

    def test_unsupported_coordinate_type(self):
        with self.assertRaisesRegex(
            RuntimeError,
            "Unsupported coordinate type: cartesian_bohr. Supported: direct, cartesian,",
        ):
            self.read_stru("Cartesian_bohr", self.direct)

    def test_output_stru_with_forces(self):
        cart = self.direct @ self.cell
        coords = self.read_stru(
            "Cartesian_angstrom", cart, extra=" f 0.000004 -0.000002 0.000464"
        )
        np.testing.assert_allclose(coords, cart, atol=1e-8)


if __name__ == "__main__":
    unittest.main()
