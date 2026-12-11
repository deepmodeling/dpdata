from __future__ import annotations

import io
import os
import re
import tempfile
import unittest
import xml.etree.ElementTree as ET

import numpy as np
from comp_sys import CompLabeledSys, CompSys, IsPBC
from context import dpdata

from dpdata.formats.vasp.xml import analyze as analyze_vasp_xml


class TestVaspXml(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.places = 6
        xml_sys = dpdata.LabeledSystem()
        xml_sys.from_vasp_xml("poscars/vasprun.h2o.md.xml")
        # init_sys = dpdata.System()
        # init_sys.from_vasp_poscar('poscars/POSCAR.h2o.md')
        finl_sys = dpdata.System()
        finl_sys.from_vasp_poscar("poscars/CONTCAR.h2o.md")
        self.system_1 = finl_sys
        self.system_2 = xml_sys.sub_system([-1])


class TestVaspXmlConvTrue(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.system_1 = dpdata.LabeledSystem()
        # the first frame is not converged.
        self.system_1.from_vasp_xml(
            "poscars/vasprun.h2o.md.conv.xml", convergence_check=True
        )
        self.system_2 = dpdata.LabeledSystem()
        self.system_2.from_vasp_xml("poscars/vasprun.h2o.md.xml")
        # check if frames 1:3 match
        self.system_2 = self.system_2[1:]
        self.places = 6


class TestVaspXmlConvFalse(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.system_1 = dpdata.LabeledSystem()
        self.system_1.from_vasp_xml(
            "poscars/vasprun.h2o.md.conv.xml", convergence_check=False
        )
        self.system_2 = dpdata.LabeledSystem()
        self.system_2.from_vasp_xml("poscars/vasprun.h2o.md.xml")
        self.places = 6


class TestVaspXmlDup(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.places = 6
        xml_sys = dpdata.LabeledSystem()
        xml_sys.from_vasp_xml("poscars/vasprun.h2o.md.duplicate.xml")
        finl_sys = dpdata.System()
        finl_sys.from_vasp_poscar("poscars/CONTCAR.h2o.md")
        self.system_1 = finl_sys
        self.system_2 = xml_sys.sub_system([-1])


class TestVaspXmlRotSys(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.places = 4
        # rotated vasp computation, subject to numerical error
        self.e_places = 3
        self.f_places = 2
        self.v_places = 1
        self.system_1 = dpdata.LabeledSystem("poscars/vasprun.h2o.md.tribox.xml")
        self.system_2 = dpdata.LabeledSystem("poscars/vasprun.h2o.md.tribox.lower.xml")


class TestVaspXmlSkip(unittest.TestCase, CompLabeledSys, IsPBC):
    def setUp(self):
        self.places = 6
        # rotated vasp computation, subject to numerical error
        self.e_places = 6
        self.f_places = 6
        self.v_places = 6
        begin = 2
        end = 10
        step = 3
        self.system_1 = dpdata.LabeledSystem(
            "poscars/vasprun.h2o.md.10.xml", begin=begin, step=step
        )
        self.system_2 = dpdata.LabeledSystem(
            "poscars/vasprun.h2o.md.10.xml"
        ).sub_system(np.arange(2, 10, 3))


class TestVaspXmlNoVirial(unittest.TestCase, CompSys, IsPBC):
    def setUp(self):
        self.places = 6
        xml_sys = dpdata.LabeledSystem()
        xml_sys.from_vasp_xml("poscars/vasprun.h2o.md.novirial.xml")
        finl_sys = dpdata.System()
        finl_sys.from_vasp_poscar("poscars/CONTCAR.h2o.md")
        self.system_1 = finl_sys
        self.system_2 = xml_sys.sub_system([-1])


class TestVaspOUTCARNWRITE0(unittest.TestCase):
    def test(self):
        # all frames are written to vasprun.xml that have forces are read
        # even though the nwrite parameter is set to 0
        ss = dpdata.LabeledSystem("poscars/Ti-aimd-nwrite0/vasprun.xml")
        self.assertEqual(ss.get_nframes(), 10)


class TestVaspAtomNamesV6(unittest.TestCase):
    def test(self):
        ss = dpdata.LabeledSystem("poscars/Ti-O-Ti-v6/vasprun.xml")
        self.assertEqual(ss.get_atom_names(), ["Ti", "O"])
        self.assertEqual(ss.get_atom_numbs(), [6, 2])
        np.testing.assert_equal(ss.get_atom_types(), [0, 0, 0, 1, 1, 0, 0, 0])


class TestVaspXmlBroken(unittest.TestCase):
    def _write_temp_xml(self, content: str) -> str:
        tmpdir = tempfile.mkdtemp()
        self.addCleanup(self._cleanup_dir, tmpdir)
        path = os.path.join(tmpdir, "vasprun.xml")
        with open(path, "w", encoding="utf-8") as fp:
            fp.write(content)
        return path

    @staticmethod
    def _cleanup_dir(path: str) -> None:
        import shutil

        shutil.rmtree(path, ignore_errors=True)

    def test_broken_xml_convergence_check_true(self):
        # Frame 0 is unconverged, frame 1 is converged, and frame 2 is truncated mid-block.
        with open("poscars/vasprun.h2o.md.conv.xml", encoding="utf-8") as fp:
            text = fp.read()
        cut = text.rfind("<calculation>") + 200
        broken_path = self._write_temp_xml(text[:cut])

        reference = dpdata.LabeledSystem("poscars/vasprun.h2o.md.xml", fmt="vasp/xml")
        recovered = dpdata.LabeledSystem(
            broken_path, fmt="vasp/xml", convergence_check=True
        )
        self.assertEqual(recovered.get_nframes(), 1)
        np.testing.assert_allclose(recovered["energies"], reference["energies"][1:2])
        np.testing.assert_allclose(recovered["coords"], reference["coords"][1:2])
        np.testing.assert_allclose(recovered["forces"], reference["forces"][1:2])
        np.testing.assert_allclose(recovered["cells"], reference["cells"][1:2])
        np.testing.assert_allclose(recovered["virials"], reference["virials"][1:2])

        recovered_no_check = dpdata.LabeledSystem(
            broken_path, fmt="vasp/xml", convergence_check=False
        )
        self.assertEqual(recovered_no_check.get_nframes(), 2)
        np.testing.assert_allclose(
            recovered_no_check["energies"], reference["energies"][:2]
        )

    def test_broken_xml_missing_closing_root_tag(self):
        with open("poscars/vasprun.h2o.md.xml", encoding="utf-8") as fp:
            text = fp.read()
        cut = text.rfind("<calculation>")
        broken_path = self._write_temp_xml(text[:cut])

        reference = dpdata.LabeledSystem("poscars/vasprun.h2o.md.xml", fmt="vasp/xml")
        recovered = dpdata.LabeledSystem(broken_path, fmt="vasp/xml")
        self.assertEqual(recovered.get_nframes(), 2)
        np.testing.assert_allclose(recovered["energies"], reference["energies"][:2])
        np.testing.assert_allclose(recovered["forces"], reference["forces"][:2])

    def test_broken_xml_truncated_before_atominfo_raises_parse_error(self):
        with open("poscars/vasprun.h2o.md.xml", encoding="utf-8") as fp:
            text = fp.read()
        cut = text.index("<atominfo>")
        broken_path = self._write_temp_xml(text[:cut])

        with self.assertRaises(ET.ParseError):
            dpdata.LabeledSystem(broken_path, fmt="vasp/xml", convergence_check=True)
        with self.assertRaises(ET.ParseError):
            dpdata.LabeledSystem(broken_path, fmt="vasp/xml", convergence_check=False)

    def test_missing_nelm_raises_when_convergence_check_true(self):
        with open("poscars/vasprun.h2o.md.xml", encoding="utf-8") as fp:
            text = fp.read()
        no_nelm = re.sub(r'<i[^>]*name="NELM"[^>]*>[^<]*</i>', "", text)
        path = self._write_temp_xml(no_nelm)

        with self.assertRaisesRegex(ValueError, "NELM"):
            dpdata.LabeledSystem(path, fmt="vasp/xml", convergence_check=True)
        recovered = dpdata.LabeledSystem(path, fmt="vasp/xml", convergence_check=False)
        self.assertEqual(recovered.get_nframes(), 3)

    def test_file_like_object_with_convergence_check(self):
        with open("poscars/vasprun.h2o.md.conv.xml", "rb") as fp:
            raw = fp.read()
        eles, types, cells, posis, energies, forces, stresses = analyze_vasp_xml(
            io.BytesIO(raw), type_idx_zero=True, convergence_check=True
        )
        self.assertEqual(eles, ["O", "H"])
        self.assertEqual(len(energies), 2)
        self.assertEqual(cells.shape, (2, 3, 3))
        self.assertEqual(posis.shape, (2, len(types), 3))
        self.assertEqual(forces.shape, (2, len(types), 3))
        self.assertEqual(stresses.shape, (2, 3, 3))


if __name__ == "__main__":
    unittest.main()
