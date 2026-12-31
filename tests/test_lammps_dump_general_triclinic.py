from __future__ import annotations

import io
import unittest

import numpy as np
from context import dpdata

# The fourth column contains the three components of a single origin.
FRAME = """ITEM: TIMESTEP
{step}
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS abc origin pp pp pp
4 1 0 2
-1 5 1 -3
1 -1 6 4
ITEM: ATOMS id type {columns}
1 1 {first}
2 1 {second}
"""


class TestGeneralTriclinicDump(unittest.TestCase):
    def test_scaled_and_cartesian(self):
        cartesian = FRAME.format(
            step=0, columns="x y z", first="3.25 -1 9", second="5.25 -1.5 7.25"
        )
        scaled = FRAME.format(
            step=1, columns="xs ys zs", first="0.25 0.5 0.75", second="0.75 0.25 0.5"
        )
        system = dpdata.System(io.StringIO(cartesian + scaled), fmt="lammps/dump")
        cell = [[4, 1, 0], [-1, 5, 1], [1, -1, 6]]
        expected = [[1.25, 2, 5], [3.25, 1.5, 3.25]]
        np.testing.assert_allclose(system["cells"], [cell, cell])
        np.testing.assert_allclose(system["orig"], [0, 0, 0])
        np.testing.assert_allclose(system["coords"], [expected, expected])

    def test_unwrapped(self):
        # The second atom is displaced by A - C from its primary image.
        data = FRAME.format(
            step=0, columns="xu yu zu", first="3.25 -1 9", second="8.25 0.5 1.25"
        )
        system = dpdata.System(io.StringIO(data), fmt="lammps/dump", unwrap=True)
        np.testing.assert_allclose(system["coords"][0, 1], [6.25, 3.5, -2.75])

    def test_dump_round_trip(self):
        data = FRAME.format(
            step=0, columns="xs ys zs", first="0.25 0.5 0.75", second="0.75 0.25 0.5"
        )
        system = dpdata.System(io.StringIO(data), fmt="lammps/dump")
        output = io.StringIO()
        system.to("lammps/dump", output)
        output.seek(0)
        restored = dpdata.System(output, fmt="lammps/dump")
        # The restricted box can be rotated, but its metric and the fractional
        # coordinates must be preserved.
        cell = system["cells"][0]
        rotated = restored["cells"][0]
        np.testing.assert_allclose(rotated @ rotated.T, cell @ cell.T, atol=1e-8)
        np.testing.assert_allclose(
            restored["coords"][0] @ np.linalg.inv(rotated),
            [[0.25, 0.5, 0.75], [0.75, 0.25, 0.5]],
        )

    def test_missing_origin_component(self):
        data = FRAME.format(
            step=0, columns="x y z", first="3.25 -1 9", second="5.25 -1.5 7.25"
        )
        truncated = data.replace("1 -1 6 4", "1 -1 6")
        with self.assertWarnsRegex(UserWarning, "truncated box bound line"):
            system = dpdata.System(io.StringIO(truncated + data), fmt="lammps/dump")
        self.assertEqual(system.get_nframes(), 1)
