from __future__ import annotations

import os
import tempfile
import unittest

import numpy as np
from context import dpdata


class TestQEPWMD(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.prefix = os.path.join(self.tmpdir.name, "md")
        with open(self.prefix + ".in", "w") as fp:
            fp.write(
                """&CONTROL
 calculation = 'md'
/
&SYSTEM
 ibrav = 0, nat = 2, ntyp = 1
/
CELL_PARAMETERS (angstrom)
 4.0 0.0 0.0
 0.0 4.0 0.0
 0.0 0.0 4.0
ATOMIC_SPECIES
H 1.0 H.UPF
ATOMIC_POSITIONS (angstrom)
H 0.0 0.0 0.0
H 1.0 1.0 1.0
"""
            )
        with open(self.prefix + ".out", "w") as fp:
            fp.write(
                """     Program PWSCF
!    total energy              =   -1.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.10000000 0.00000000 0.00000000
     atom 2 type 1 force = 0.00000000 0.10000000 0.00000000

ATOMIC_POSITIONS (bohr)
H 0.5 0.5 0.5
H 1.5 1.5 1.5

!    total energy              =   -2.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.20000000 0.00000000 0.00000000
     atom 2 type 1 force = 0.00000000 0.20000000 0.00000000

ATOMIC_POSITIONS (bohr)
H 1.0 1.0 1.0
H 2.0 2.0 2.0
"""
            )

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_pw_md_frames_and_sampling(self):
        system = dpdata.LabeledSystem(
            self.prefix + ".out", fmt="qe/pw/md", begin=1, step=1
        )
        self.assertEqual(system.get_nframes(), 1)
        self.assertEqual(system["coords"].shape, (1, 2, 3))
        self.assertAlmostEqual(
            system["energies"][0], -2.0 * dpdata.formats.qe.scf.ry2ev
        )
        np.testing.assert_allclose(
            system["coords"][0, 0], [0.5 * dpdata.formats.qe.scf.bohr2ang] * 3
        )
        self.assertNotIn("virials", system.data)
        npy_dir = os.path.join(self.tmpdir.name, "npy")
        system.to("deepmd/npy", npy_dir)
        self.assertTrue(os.path.isfile(os.path.join(npy_dir, "set.000", "coord.npy")))

        # The original issue used the existing qe/pw/scf entry point for a
        # pw.x AIMD output. It should now retain every labeled frame too.
        scf_system = dpdata.LabeledSystem(self.prefix + ".out", fmt="qe/pw/scf")
        self.assertEqual(scf_system.get_nframes(), 2)
        np.testing.assert_allclose(scf_system["coords"][0, 0], [0.0, 0.0, 0.0])
        self.assertAlmostEqual(
            scf_system["energies"][0], -1.0 * dpdata.formats.qe.scf.ry2ev
        )

    def test_variable_cell_units(self):
        output = self.prefix + ".vc.out"
        with open(self.prefix + ".vc.in", "w") as fp:
            with open(self.prefix + ".in") as source:
                fp.write(source.read())
        with open(output, "w") as fp:
            fp.write(
                """     Program PWSCF
!    total energy = -1.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.0 0.0 0.0
     atom 2 type 1 force = 0.0 0.0 0.0

CELL_PARAMETERS (bohr)
 5.0 0.0 0.0
 0.0 5.0 0.0
 0.0 0.0 5.0
ATOMIC_POSITIONS (crystal)
H 0.0 0.0 0.0
H 0.5 0.5 0.5

!    total energy = -2.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.0 0.0 0.0
     atom 2 type 1 force = 0.0 0.0 0.0

CELL_PARAMETERS (bohr)
 6.0 0.0 0.0
 0.0 6.0 0.0
 0.0 0.0 6.0
ATOMIC_POSITIONS (crystal)
H 0.0 0.0 0.0
H 0.25 0.25 0.25
"""
            )
        system = dpdata.LabeledSystem(output, fmt="qe/pw/md", begin=1)
        cell = 5.0 * dpdata.formats.qe.scf.bohr2ang
        np.testing.assert_allclose(system["cells"][0], np.eye(3) * cell)
        np.testing.assert_allclose(system["coords"][0, 1], [cell / 2] * 3)

    def test_incomplete_output_positions_are_rejected(self):
        with self.assertRaisesRegex(RuntimeError, "incomplete ATOMIC_POSITIONS"):
            dpdata.formats.qe.scf._output_position_frames(
                ["ATOMIC_POSITIONS (angstrom)", "H 0.0 0.0 0.0", ""],
                natoms=2,
                cell=np.eye(3),
            )

    def test_cell_parameters_alat_and_bohr_units(self):
        bohr2ang = dpdata.formats.qe.scf.bohr2ang
        # CELL_PARAMETERS (alat) with Angstrom parameter `a` in &SYSTEM
        in_a = [
            "&SYSTEM",
            " ibrav = 0, a = 4.0, nat = 1, ntyp = 1",
            "/",
            "CELL_PARAMETERS (alat)",
            " 1.0 0.0 0.0",
            " 0.0 1.0 0.0",
            " 0.0 0.0 1.0",
        ]
        np.testing.assert_allclose(
            dpdata.formats.qe.scf.get_cell(in_a), np.eye(3) * 4.0
        )

        # CELL_PARAMETERS (alat) with Bohr parameter `celldm(1)` in &SYSTEM
        in_celldm = [
            "&SYSTEM",
            " ibrav = 0, celldm(1) = 10.0, nat = 1, ntyp = 1",
            "/",
            "CELL_PARAMETERS (alat)",
            " 1.0 0.0 0.0",
            " 0.0 1.0 0.0",
            " 0.0 0.0 1.0",
        ]
        np.testing.assert_allclose(
            dpdata.formats.qe.scf.get_cell(in_celldm), np.eye(3) * (10.0 * bohr2ang)
        )

        # CELL_PARAMETERS (bohr)
        in_bohr = [
            "&SYSTEM",
            " ibrav = 0, nat = 1, ntyp = 1",
            "/",
            "CELL_PARAMETERS (bohr)",
            " 2.0 0.0 0.0",
            " 0.0 2.0 0.0",
            " 0.0 0.0 2.0",
        ]
        np.testing.assert_allclose(
            dpdata.formats.qe.scf.get_cell(in_bohr), np.eye(3) * (2.0 * bohr2ang)
        )

    def test_atomic_positions_alat_non_cubic_ibrav(self):
        # For FCC (ibrav = 2), |cell[0]| = a / sqrt(2) != a. ATOMIC_POSITIONS (alat)
        # must scale by `a` from &SYSTEM, not |cell[0]|.
        inlines = [
            "&SYSTEM",
            " ibrav = 2, a = 4.0, nat = 2, ntyp = 1",
            "/",
            "ATOMIC_SPECIES",
            "H 1.0 H.UPF",
            "ATOMIC_POSITIONS (alat)",
            "H 0.0 0.0 0.0",
            "H 0.25 0.25 0.25",
        ]
        cell = dpdata.formats.qe.scf.get_cell(inlines)
        _, _, _, coords = dpdata.formats.qe.scf.get_coords(inlines, cell)
        np.testing.assert_allclose(coords[1], [1.0, 1.0, 1.0])

    def test_interrupted_aimd_preserves_frame_alignment(self):
        # Interrupted AIMD where step 3 wrote energy + forces before stopping
        # prior to printing the 3rd ATOMIC_POSITIONS block: energies must stay
        # aligned with frames 0 and 1 instead of dropping energy[0].
        output = self.prefix + ".interrupted.out"
        with open(self.prefix + ".interrupted.in", "w") as fp:
            with open(self.prefix + ".in") as source:
                fp.write(source.read())
        with open(output, "w") as fp:
            fp.write(
                """     Program PWSCF
!    total energy              =   -1.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.1 0.0 0.0
     atom 2 type 1 force = 0.0 0.1 0.0

ATOMIC_POSITIONS (angstrom)
H 0.5 0.5 0.5
H 1.5 1.5 1.5

!    total energy              =   -2.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.2 0.0 0.0
     atom 2 type 1 force = 0.0 0.2 0.0

ATOMIC_POSITIONS (angstrom)
H 1.0 1.0 1.0
H 2.0 2.0 2.0

!    total energy              =   -3.00000000 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.3 0.0 0.0
     atom 2 type 1 force = 0.0 0.3 0.0
"""
            )
        system = dpdata.LabeledSystem(output, fmt="qe/pw/md")
        self.assertEqual(system.get_nframes(), 2)
        np.testing.assert_allclose(
            system["energies"],
            np.array([-1.0, -2.0]) * dpdata.formats.qe.scf.ry2ev,
        )

    def test_interrupted_vc_md_with_extra_cell_and_positions(self):
        # Interrupted vc-md with 3 CELL_PARAMETERS + 3 ATOMIC_POSITIONS blocks
        # but only 2 complete force blocks.
        output = self.prefix + ".vc_interrupted.out"
        with open(self.prefix + ".vc_interrupted.in", "w") as fp:
            with open(self.prefix + ".in") as source:
                fp.write(source.read())
        with open(output, "w") as fp:
            fp.write(
                """     Program PWSCF
     lattice parameter (alat)  =       7.5589045 a.u.
!    total energy = -1.0 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.1 0.0 0.0
     atom 2 type 1 force = 0.0 0.1 0.0
          total   stress  (Ry/bohr**3)                   (kbar)     P=   10.00
   0.0001   0.0000   0.0000        10.00      0.00      0.00
   0.0000   0.0001   0.0000         0.00     10.00      0.00
   0.0000   0.0000   0.0001         0.00      0.00     10.00
CELL_PARAMETERS (alat= 7.5589045)
 1.0 0.0 0.0
 0.0 1.0 0.0
 0.0 0.0 1.0
ATOMIC_POSITIONS (alat)
H 0.0 0.0 0.0
H 0.25 0.25 0.25

!    total energy = -2.0 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.2 0.0 0.0
     atom 2 type 1 force = 0.0 0.2 0.0
          total   stress  (Ry/bohr**3)                   (kbar)     P=   20.00
   0.0002   0.0000   0.0000        20.00      0.00      0.00
   0.0000   0.0002   0.0000         0.00     20.00      0.00
   0.0000   0.0000   0.0002         0.00      0.00     20.00
CELL_PARAMETERS (alat= 7.5589045)
 1.1 0.0 0.0
 0.0 1.1 0.0
 0.0 0.0 1.1
ATOMIC_POSITIONS (alat)
H 0.0 0.0 0.0
H 0.30 0.30 0.30

!    total energy = -3.0 Ry
CELL_PARAMETERS (alat= 7.5589045)
 1.2 0.0 0.0
 0.0 1.2 0.0
 0.0 0.0 1.2
ATOMIC_POSITIONS (alat)
H 0.0 0.0 0.0
H 0.35 0.35 0.35
"""
            )
        system = dpdata.LabeledSystem(output, fmt="qe/pw/md")
        self.assertEqual(system.get_nframes(), 2)
        self.assertIn("virials", system.data)
        self.assertEqual(system["virials"].shape, (2, 3, 3))

    def test_aimd_alias_matches_md_and_restarted_output(self):
        # Coordinates outside the cell should be wrapped consistently by both
        # qe/pw/md and qe/pw/aimd, and restarted outputs keep only the latest run.
        output = self.prefix + ".restart.out"
        with open(self.prefix + ".restart.in", "w") as fp:
            with open(self.prefix + ".in") as source:
                fp.write(source.read())
        with open(output, "w") as fp:
            fp.write(
                """     Program PWSCF
!    total energy = -99.0 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.0 0.0 0.0
     atom 2 type 1 force = 0.0 0.0 0.0
ATOMIC_POSITIONS (angstrom)
H 0.0 0.0 0.0
H 1.0 1.0 1.0

     Program PWSCF
!    total energy = -5.0 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.1 0.0 0.0
     atom 2 type 1 force = 0.0 0.1 0.0
ATOMIC_POSITIONS (angstrom)
H -0.5 0.0 0.0
H 1.0 1.0 1.0

!    total energy = -6.0 Ry
     Forces acting on atoms (Ry/au):
     atom 1 type 1 force = 0.2 0.0 0.0
     atom 2 type 1 force = 0.0 0.2 0.0
ATOMIC_POSITIONS (angstrom)
H 0.0 0.0 0.0
H 1.0 1.0 1.0
"""
            )
        md_sys = dpdata.LabeledSystem(
            [self.prefix + ".restart.in", output], fmt="qe/pw/md"
        )
        aimd_sys = dpdata.LabeledSystem(output, fmt="qe/pw/aimd")
        self.assertEqual(md_sys.get_nframes(), 2)
        np.testing.assert_allclose(md_sys["coords"], aimd_sys["coords"])
        np.testing.assert_allclose(md_sys["energies"], aimd_sys["energies"])
        # Wrapped coordinate -0.5 in 4.0 A box -> 3.5 A
        np.testing.assert_allclose(aimd_sys["coords"][1, 0], [3.5, 0.0, 0.0])

        # Backward-compatible get_frame returns only the first frame.
        frame = dpdata.formats.qe.scf.get_frame(output)
        self.assertEqual(frame[5].shape, (1,))
        self.assertAlmostEqual(frame[5][0], -5.0 * dpdata.formats.qe.scf.ry2ev)

    def test_invalid_begin_or_step_raises(self):
        with self.assertRaises(ValueError):
            dpdata.formats.qe.scf.get_frames(self.prefix + ".out", begin=-1)
        with self.assertRaises(ValueError):
            dpdata.formats.qe.scf.get_frames(self.prefix + ".out", step=0)

    def test_bare_unit_tokens_and_missing_forces_rejected(self):
        bohr2ang = dpdata.formats.qe.scf.bohr2ang
        self.assertEqual(
            dpdata.formats.qe.scf._cell_unit("CELL_PARAMETERS bohr"), "bohr"
        )
        self.assertEqual(
            dpdata.formats.qe.scf._position_unit("ATOMIC_POSITIONS crystal"), "crystal"
        )
        inlines = [
            "&SYSTEM",
            " ibrav = 0, nat = 1, ntyp = 1",
            "/",
            "CELL_PARAMETERS bohr",
            " 2.0 0.0 0.0",
            " 0.0 2.0 0.0",
            " 0.0 0.0 2.0",
            "ATOMIC_SPECIES",
            "H 1.0 H.UPF",
            "ATOMIC_POSITIONS crystal",
            "H 0.5 0.0 0.0",
        ]
        cell = dpdata.formats.qe.scf.get_cell(inlines)
        _, _, _, coords = dpdata.formats.qe.scf.get_coords(inlines, cell)
        np.testing.assert_allclose(coords[0], [bohr2ang, 0.0, 0.0])

        # Output without any complete force block must raise rather than return
        # empty forces alongside nonempty coordinates.
        output = self.prefix + ".noforce.out"
        with open(self.prefix + ".noforce.in", "w") as fp:
            with open(self.prefix + ".in") as source:
                fp.write(source.read())
        with open(output, "w") as fp:
            fp.write("     Program PWSCF\n!    total energy = -1.0 Ry\n")
        with self.assertRaisesRegex(RuntimeError, "complete labeled frame"):
            dpdata.LabeledSystem(output, fmt="qe/pw/md")

        # Empty slice selection preserves coordinate shape.
        empty = dpdata.LabeledSystem(self.prefix + ".out", fmt="qe/pw/md", begin=10)
        self.assertEqual(empty["coords"].shape, (0, 2, 3))
