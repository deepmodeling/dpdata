"""Parser for the text log written by RMG (Real-space MultiGrid) DFT."""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass
from datetime import date, datetime

import numpy as np

from dpdata.unit import (
    EnergyConversion,
    ForceConversion,
    LengthConversion,
    PressureConversion,
)

BOHR = LengthConversion("bohr", "angstrom").value()
KBAR = PressureConversion("kbar", "eV/angstrom^3").value()
# RMG prints labels in Hartree (default) or Rydberg (``energy_output_units``).
ENERGY = {
    "Ha": EnergyConversion("hartree", "eV").value(),
    "Ry": EnergyConversion("rydberg", "eV").value(),
}
FORCE = {
    "Ha": ForceConversion("hartree/bohr", "eV/angstrom").value(),
    "Ry": ForceConversion("rydberg/bohr", "eV/angstrom").value(),
}

# Old releases print "final total energy = ..."; newer ones append "from eig
# sum". The optional "from direct" energy is a cross-check and is not used.
_ENERGY_RE = re.compile(r"final total energy(?: from eig sum)?\s*=\s*(\S+)\s+(Ha|Ry)\b")
_FORCE_HEADER_RE = re.compile(r"IONIC POSITIONS \[a0\] AND FORCES \[(Ha|Ry)/a0\]")
_VOLUME_RE = re.compile(r"volume and energy per atom\s*=\s*(\S+)")
_NATOMS_RE = re.compile(r"Number of ions:\s+(\d+)")
_CALC_TYPE_RE = re.compile(r"Calculation type:\s+(.*\S)")
_BASIS_RE = re.compile(r"[XYZ] Basis Vector:\s+(\S+)\s+(\S+)\s+(\S+)\s+a0")
_LATTICE_RE = re.compile(r"^\s*lattice a([012]):\s+(\S+)\s+(\S+)\s+(\S+)")
_BUILD_DATE_RE = re.compile(r"Build Date:\s+(\w{3}\s+\d+\s+\d{4})")

# Since this day (RMG commit 90103c210), positions and forces are printed in the
# input cell. Before, they were printed in the current cell.
_INPUT_CELL_SINCE = date(2020, 9, 28)


@dataclass
class _Frame:
    """One ``@ION`` table and the quantities printed for it, in RMG units."""

    symbols: list[str]
    coords: np.ndarray
    forces: np.ndarray
    force_unit: str
    cell: np.ndarray
    energy: float | None  # eV
    stress: np.ndarray | None  # kbar
    volume: float | None  # angstrom^3 per atom
    forces_computed: bool  # RMG reported evaluating forces for this table
    converged: bool


def _parse_ion_row(line):
    """Return symbol, coordinates and forces of an ``@ION`` row.

    The number of columns depends on the RMG version (charge and magnetization
    may be absent, and the ON module adds a species index). Every variant has
    the coordinates first and the forces last among the non-integer columns.
    """
    fields = line.split()
    values = [float(x) for x in fields[3:] if not x.lstrip("-").isdigit()]
    if len(values) < 6:
        raise ValueError(f"incomplete @ION row: {line.rstrip()}")
    return fields[2], values[:3], values[-3:]


def _read_ion_table(lines, start, natoms):
    """Read the table following a force header; return None if truncated."""
    ii = start
    while ii < len(lines) and not lines[ii].startswith("@ION"):
        ii += 1
    rows = []
    for line in lines[ii + 1 : ii + 1 + natoms]:
        if not line.startswith("@ION"):
            break
        try:
            rows.append(_parse_ion_row(line))
        except (ValueError, IndexError):
            break
    if len(rows) != natoms:
        return None
    symbols, coords, forces = zip(*rows)
    return list(symbols), np.array(coords), np.array(forces)


def _read_matrix(lines, start):
    try:
        matrix = np.array(
            [[float(x) for x in ll.split()] for ll in lines[start : start + 3]]
        )
    except ValueError:
        return None
    return matrix if matrix.shape == (3, 3) else None


def _refine_cubic_cell(cell, volume):
    """Recover digits lost in the header, which has three decimals.

    A cubic (P, F or I) cell has a single length, so the precisely printed
    volume determines it exactly. Other cells are returned unchanged.
    """
    lengths = np.abs(cell[np.abs(cell) > 0])
    gram = cell @ cell.T
    diag = np.diag(gram)
    off = np.abs(gram[np.triu_indices(3, 1)])
    if max(np.ptp(lengths), np.ptp(diag), np.ptp(off)) > 1e-9:
        return cell
    refined = cell * np.cbrt(volume / abs(np.linalg.det(cell)))
    # Never move further than the rounding of the header allows.
    return refined if np.abs(refined - cell).max() <= 6e-4 else cell


def _parse_build_date(text):
    try:
        return datetime.strptime(" ".join(text.split()), "%b %d %Y").date()
    except ValueError:
        return None


def _parse(file_name):
    """Parse all complete ``@ION`` tables of an RMG log.

    Returns
    -------
    tuple
        Input cell in bohr, calculation type, list of frames, and whether
        positions and forces are printed in the input cell even if the cell
        changes (None if the log does not tell).
    """
    with open(file_name) as fp:
        lines = fp.readlines()

    in_input_cell = None
    natoms = None
    calc_type = ""
    basis = []
    cell = None
    new_cell = []
    frames = []
    energy = stress = volume = None
    forces_computed = False
    converged = True

    for ii, line in enumerate(lines):
        if natoms is None and (match := _NATOMS_RE.search(line)):
            natoms = int(match.group(1))
        elif not calc_type and (match := _CALC_TYPE_RE.search(line)):
            calc_type = match.group(1)
        elif len(basis) < 3 and (match := _BASIS_RE.search(line)):
            basis.append([float(x) for x in match.groups()])
            if len(basis) == 3:
                cell = np.array(basis)
        elif in_input_cell is None and (match := _BUILD_DATE_RE.search(line)):
            build_date = _parse_build_date(match.group(1))
            if build_date is not None:
                in_input_cell = build_date >= _INPUT_CELL_SINCE
        elif in_input_cell is None and line.lstrip().startswith("bfgs:"):
            # Only printed by versions newer than the change.
            in_input_cell = True
        elif match := _ENERGY_RE.search(line):
            energy = float(match.group(1)) * ENERGY[match.group(2)]
        elif "stress total" in line:
            stress = _read_matrix(lines, ii + 1)
        elif "SUM FORCE" in line:
            forces_computed = True
        elif "Convergence criterion not met" in line:
            converged = False
        elif match := _VOLUME_RE.search(line):
            volume = float(match.group(1))
        elif match := _LATTICE_RE.match(line):
            # Cell of the *next* step of a variable-cell relaxation.
            if match.group(1) == "0":
                new_cell = []
            new_cell.append([float(x) for x in match.groups()[1:]])
            if len(new_cell) == 3:
                cell = np.array(new_cell)
        elif match := _FORCE_HEADER_RE.search(line):
            if natoms is None or cell is None:
                break
            table = _read_ion_table(lines, ii + 1, natoms)
            if table is not None:
                symbols, coords, forces = table
                frames.append(
                    _Frame(
                        symbols=symbols,
                        coords=coords,
                        forces=forces,
                        force_unit=match.group(1),
                        cell=cell,
                        energy=energy,
                        stress=stress,
                        volume=volume,
                        forces_computed=forces_computed,
                        converged=converged,
                    )
                )
            energy = stress = volume = None
            forces_computed = False
            converged = True

    if natoms is None or len(basis) < 3:
        raise RuntimeError(f"{file_name} is not an RMG log file")
    if not frames:
        raise RuntimeError(f"no complete ionic position table found in {file_name}")
    return np.array(basis), calc_type, frames, in_input_cell


def _restore_cells(input_cell, frames, in_input_cell, file_name):
    """Express every frame in its actual cell.

    RMG converts the current positions and forces to crystal coordinates and
    prints them as Cartesian vectors of the *input* cell (``write_force.cpp``),
    even after the cell has been relaxed. Both are mapped back in the same way
    here. Versions before October 2020 print them in the current cell instead.
    """
    volume0 = frames[0].volume
    if volume0 is not None:
        natoms = len(frames[0].symbols)
        refined = _refine_cubic_cell(input_cell, volume0 * natoms / BOHR**3)
    else:
        refined = input_cell

    for frame in frames:
        if np.array_equal(frame.cell, input_cell):
            # Some relaxation methods do not write the updated cell to the log.
            if (
                volume0 is not None
                and frame.volume is not None
                and abs(frame.volume / volume0 - 1) > 1e-6
            ):
                raise RuntimeError(
                    f"the cell volume changes in {file_name}, but the new lattice "
                    "vectors are not recorded; use the LBFGS relax_method for "
                    "variable-cell relaxations"
                )
            frame.cell = refined
        elif in_input_cell is None:
            raise RuntimeError(
                f"the cell changes in {file_name}, but the log has no build date, "
                "which is needed to know the cell in which RMG printed the "
                "positions and forces"
            )
        elif in_input_cell:
            transform = np.linalg.solve(refined, frame.cell)
            frame.coords = frame.coords @ transform
            frame.forces = frame.forces @ transform
        if np.linalg.det(frame.cell) < 0:
            # RMG allows left-handed cells (its body-centered tetragonal lattice
            # is one), dpdata does not. Inversion leaves the energy and stress
            # unchanged.
            frame.cell = -frame.cell
            frame.coords = -frame.coords
            frame.forces = -frame.forces


def _drop_repeated(frames):
    """Drop tables that repeat the preceding geometry (e.g. final MD quench)."""
    kept = []
    for frame in frames:
        if (
            kept
            and np.array_equal(frame.coords, kept[-1].coords)
            and np.array_equal(frame.cell, kept[-1].cell)
        ):
            continue
        kept.append(frame)
    return kept


def _select_labeled(calc_type, frames, file_name, convergence_check):
    """Keep only frames whose energy and forces belong together."""
    if calc_type.startswith("NSCF"):
        raise RuntimeError(
            f"{file_name} is a non-self-consistent (NSCF) calculation, which has "
            "no valid total energy or forces"
        )
    # Ehrenfest dynamics prints forces but no total energy for later steps.
    frames = [ff for ff in frames if ff.energy is not None]

    # Before and after the MD loop, RMG converges the electrons without
    # computing forces, but still prints the force table.
    if any(ff.forces_computed for ff in frames):
        frames = [ff for ff in frames if ff.forces_computed]
    elif calc_type.startswith("Molecular dynamics"):
        frames = [ff for ff in frames if np.any(ff.forces)]

    finite = [ff for ff in frames if np.isfinite(ff.forces).all()]
    if len(finite) < len(frames):
        warnings.warn(
            f"{len(frames) - len(finite)} frame(s) with NaN or infinite forces "
            f"were skipped in {file_name}"
        )
    frames = finite

    if convergence_check:
        converged = [ff for ff in frames if ff.converged]
        if len(converged) < len(frames):
            warnings.warn(
                f"{len(frames) - len(converged)} frame(s) without SCF convergence "
                f"were skipped in {file_name}; set convergence_check=False to "
                "keep them"
            )
        frames = converged
    return frames


def _structure_data(symbols, frames):
    natoms = len(symbols)
    atom_names = list(dict.fromkeys(symbols))
    return {
        "atom_names": atom_names,
        "atom_numbs": [symbols.count(name) for name in atom_names],
        "atom_types": np.array([atom_names.index(ss) for ss in symbols], dtype=int),
        "cells": np.array([ff.cell for ff in frames]).reshape(-1, 3, 3) * BOHR,
        "coords": np.array([ff.coords for ff in frames]).reshape(-1, natoms, 3) * BOHR,
        "orig": np.zeros(3),
    }


def to_system_data(file_name, begin=0, step=1):
    """Read the geometries of an RMG log.

    Parameters
    ----------
    file_name : str or os.PathLike
        RMG log file.
    begin : int
        Index of the first frame to return.
    step : int
        Stride between returned frames.

    Returns
    -------
    dict
        Unlabeled system data.
    """
    input_cell, _, frames, in_input_cell = _parse(file_name)
    symbols = frames[0].symbols
    _restore_cells(input_cell, frames, in_input_cell, file_name)
    return _structure_data(symbols, _drop_repeated(frames)[begin::step])


def to_labeled_system_data(file_name, begin=0, step=1, convergence_check=True):
    """Read the geometries, energies, forces and virials of an RMG log.

    Parameters
    ----------
    file_name : str or os.PathLike
        RMG log file.
    begin : int
        Index of the first valid labeled frame to return.
    step : int
        Stride between returned frames.
    convergence_check : bool
        Whether to skip frames whose SCF cycle did not converge.

    Returns
    -------
    dict
        Labeled system data. ``virials`` is present only if RMG computed the
        stress of all returned frames.
    """
    input_cell, calc_type, frames, in_input_cell = _parse(file_name)
    symbols = frames[0].symbols
    _restore_cells(input_cell, frames, in_input_cell, file_name)
    frames = _select_labeled(calc_type, frames, file_name, convergence_check)
    frames = _drop_repeated(frames)[begin::step]

    data = _structure_data(symbols, frames)
    data["energies"] = np.array([ff.energy for ff in frames], dtype=float)
    data["forces"] = np.array(
        [ff.forces * FORCE[ff.force_unit] for ff in frames]
    ).reshape(-1, len(symbols), 3)
    if frames and all(ff.stress is not None for ff in frames):
        # Positive RMG stress means that the cell tends to expand, which is the
        # sign convention of the dpdata virial.
        volumes = np.abs(np.linalg.det(data["cells"]))
        stresses = np.array([ff.stress for ff in frames]) * KBAR
        data["virials"] = stresses * volumes[:, None, None]
    return data
