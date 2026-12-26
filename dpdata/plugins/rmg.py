from __future__ import annotations

from typing import TYPE_CHECKING

import dpdata.formats.rmg.input
import dpdata.formats.rmg.log
from dpdata.format import Format
from dpdata.utils import open_file

if TYPE_CHECKING:
    from dpdata.utils import FileType


@Format.register("rmg/log")
class RMGLogFormat(Format):
    """Text log of the RMG electronic-structure code.

    `RMG <http://www.rmgdft.org/>`_ (Real-space MultiGrid) is an open-source DFT
    code that represents wavefunctions, charge density, and potentials on
    real-space grids.

    The reader handles the ``<input>.NN.log`` files of single-point,
    structure-optimization, variable-cell, and molecular-dynamics calculations.
    Virials are loaded when the calculation was run with ``stress="true"``.

    RMG prints the input lattice vectors with a limited number of digits. The
    lost digits are recovered from the cell volume for cubic cells only.

    RMG prints the positions and forces of variable-cell calculations in the
    input cell, or, if it was built before October 2020, in the current cell. The
    build date in the log decides how they are read.
    """

    @Format.post("rot_lower_triangular")
    def from_system(self, file_name, begin=0, step=1, **kwargs):
        """Load geometries from an RMG log.

        Parameters
        ----------
        file_name : str or os.PathLike
            RMG log file.
        begin : int, default=0
            Index of the first frame to load.
        step : int, default=1
            Load every ``step``-th frame.
        **kwargs : dict
            Additional format arguments accepted for API compatibility.

        Returns
        -------
        dict
            Unlabeled system data.
        """
        return dpdata.formats.rmg.log.to_system_data(file_name, begin=begin, step=step)

    @Format.post("rot_lower_triangular")
    def from_labeled_system(
        self, file_name, begin=0, step=1, convergence_check=True, **kwargs
    ):
        """Load geometries and labels from an RMG log.

        Frames without a total energy (such as Ehrenfest-dynamics steps),
        without newly computed forces, or with NaN forces are skipped.

        Parameters
        ----------
        file_name : str or os.PathLike
            RMG log file.
        begin : int, default=0
            Index of the first valid frame to load.
        step : int, default=1
            Load every ``step``-th frame.
        convergence_check : bool, default=True
            Skip frames whose SCF cycle did not converge.
        **kwargs : dict
            Additional format arguments accepted for API compatibility.

        Returns
        -------
        dict
            Labeled system data with energies, forces, and, if available,
            virials.
        """
        return dpdata.formats.rmg.log.to_labeled_system_data(
            file_name, begin=begin, step=step, convergence_check=convergence_check
        )


@Format.register("rmg/input")
class RMGInputFormat(Format):
    """Input file of the RMG electronic-structure code.

    `RMG <http://www.rmgdft.org/>`_ (Real-space MultiGrid) is an open-source DFT
    code based on real-space grids. This write-only format combines the structure
    of one frame with RMG options given as keyword arguments.

    Examples
    --------
    Write a single-point calculation that provides energies, forces, and virials:

    >>> system.to(
    ...     "rmg/input",
    ...     "input",
    ...     wavefunction_grid=[36, 36, 36],
    ...     kpoint_mesh=[2, 2, 2],
    ...     stress=True,
    ... )
    """

    def to_system(
        self, data, file_name: FileType, frame_idx=0, init_spin=None, **kwargs
    ):
        """Write one frame to an RMG input file.

        Parameters
        ----------
        data : dict
            System data.
        file_name : str or os.PathLike
            Output file name.
        frame_idx : int, default=0
            Index of the frame to write.
        init_spin : dict or array_like, optional
            Initial spin polarization for each element or atom.
        **kwargs : dict
            RMG input options. See
            :meth:`dpdata.formats.rmg.input.make_rmg_input`.
        """
        text = dpdata.formats.rmg.input.make_rmg_input(
            data, frame_idx=frame_idx, init_spin=init_spin, **kwargs
        )
        with open_file(file_name, "w") as fp:
            fp.write(text)
