"""Writer for the input file of RMG (Real-space MultiGrid) DFT."""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from dpdata.periodic_table import ELEMENTS
from dpdata.unit import LengthConversion

BOHR = LengthConversion("bohr", "angstrom").value()

# Options derived from the system; overriding them would change the structure.
STRUCTURE_OPTIONS = frozenset(
    {
        "a_length",
        "b_length",
        "c_length",
        "atomic_coordinate_type",
        "atoms",
        "bravais_lattice_type",
        "crds_units",
        "lattice_units",
        "lattice_vector",
    }
)


def _format_value(key, value):
    """Convert a Python value to the text of an RMG option."""
    if isinstance(value, (bool, np.bool_)):
        text = "true" if value else "false"
    elif isinstance(value, Mapping):
        # e.g. pseudopotential={"Ni": "Ni.UPF", "O": "O.UPF"}
        text = "  ".join(f"{kk} {vv}" for kk, vv in value.items())
    elif isinstance(value, (list, tuple, np.ndarray)):
        text = " ".join(str(vv) for vv in np.asarray(value).ravel().tolist())
    else:
        text = str(value).strip()
    # RMG tokenizes the file on these characters even inside quoted values, and
    # an empty value makes it misread the following option.
    if not text or any(char in text for char in '"=#\n'):
        raise ValueError(
            f"invalid value for RMG option {key}: {value!r}; it must not be empty "
            'or contain line breaks or any of the characters " = #'
        )
    return text


def _format_kpoints(value):
    """Write a list of k-points with one ``kx ky kz [weight]`` row per line."""
    if isinstance(value, str):
        rows = [line.split() for line in value.strip().splitlines()]
    else:
        rows = np.atleast_2d(np.asarray(value, dtype=float)).tolist()
    try:
        valid = np.isfinite([[float(xx) for xx in row] for row in rows]).all()
    except ValueError:
        valid = False
    if not rows or not valid or any(len(row) not in (3, 4) for row in rows):
        raise ValueError(
            "RMG option kpoints needs three coordinates and optionally a weight for "
            f"each k-point, but got {value!r}"
        )
    return "\n" + "\n".join(" ".join(str(xx) for xx in row) for row in rows) + "\n"


def _kpoint_options(options):
    """Add the options without which RMG ignores or rejects ``kpoints``."""
    if str(options.get("use_symmetry", 0)).strip().lower() not in {"0", "false"}:
        raise ValueError("RMG cannot use symmetry with an explicit list of kpoints")
    options = {**options, "use_symmetry": 0}
    if str(options["calculation_mode"]).strip() != "Band Structure Only":
        options = {"kpoint_mesh": [0, 0, 0], **options}
        mesh = _format_value("kpoint_mesh", options["kpoint_mesh"]).split()
        if all(int(nn) > 0 for nn in mesh):
            raise ValueError(
                "RMG ignores kpoints if kpoint_mesh is positive; set only one of them"
            )
    return options


def _is_true(value):
    return str(value).strip().lower() in {"true", "1", "yes", "on"}


def _spin_columns(init_spin, symbols, noncollinear):
    """Return the initial spin columns of each atom, or None."""
    if init_spin is None:
        return None
    if isinstance(init_spin, Mapping):
        unknown = set(init_spin) - set(symbols)
        if unknown:
            raise ValueError(f"init_spin contains absent elements: {sorted(unknown)}")
        default = (0.0, 0.0, 0.0) if noncollinear else 0.0
        init_spin = [init_spin.get(ss, default) for ss in symbols]
    ncol = 3 if noncollinear else 1
    spins = np.asarray(init_spin, dtype=float)
    if spins.size != len(symbols) * ncol:
        raise ValueError(
            f"init_spin must provide {ncol} value(s) for each of the "
            f"{len(symbols)} atoms"
        )
    if not np.isfinite(spins).all():
        raise ValueError("init_spin must not contain NaN or infinite values")
    spins = spins.reshape(len(symbols), ncol)
    if np.any(np.abs(spins[:, 0]) > 0.5):
        raise ValueError("RMG requires init_spin values between -0.5 and 0.5")
    return spins


def _avoid_wrong_lattice_type(cell):
    """Keep RMG from replacing the cell by a body-centered cubic one.

    RMG detects the lattice type from ``lattice_vector`` and then uses its own
    standard vectors. If all lengths agree within 1e-5 bohr but the angles
    differ, it can choose a body-centered lattice that does not match the input
    without any warning. This happens, for example, for the primitive cell of
    anatase in the vector order of Quantum ESPRESSO after dpdata rotated it. Lengthening
    one vector by 4e-5 bohr makes RMG keep the given cell.
    """
    lengths = np.linalg.norm(cell, axis=1)
    unit = cell / lengths[:, None]
    cosines = (unit @ unit.T)[np.triu_indices(3, 1)]
    if np.ptp(lengths) < 2e-5 and np.ptp(cosines) > 0.5e-5:
        cell = cell.copy()
        cell[2] *= 1 + 4e-5 / lengths[2]
    return cell


def make_rmg_input(data, frame_idx=0, init_spin=None, **options):
    """Make the text of an RMG input file.

    Parameters
    ----------
    data : dict
        System data. The optional ``move`` flags select the movable components.
    frame_idx : int
        Index of the frame to write.
    init_spin : dict or array_like, optional
        Initial spin polarization, between -0.5 and 0.5, for each element (dict)
        or each atom (array). Noncollinear calculations need the polarization
        and the two angles in degrees. Required if ``spin_polarization``,
        ``noncollinear``, or ``spinorbit`` is enabled.
    **options : dict
        RMG input options. Booleans, sequences, and dicts are converted to the
        RMG notation. ``calculation_mode`` defaults to ``Quench Electrons``; other
        omitted options use the default of RMG. ``kpoints`` takes one row
        ``(kx, ky, kz)`` or ``(kx, ky, kz, weight)`` per k-point and turns off
        ``kpoint_mesh`` and ``use_symmetry``, as RMG requires. The coordinates
        should be fractional (the default ``kpoint_units``), since dpdata and RMG
        may rotate the cell.

    Returns
    -------
    str
        Input file content.
    """
    conflicts = STRUCTURE_OPTIONS.intersection(options)
    if conflicts:
        raise ValueError(
            f"RMG options {sorted(conflicts)} are set from the system and cannot be "
            "overridden"
        )
    if data.get("nopbc", False):
        raise ValueError(
            "RMG needs a periodic cell, but the system is non-periodic; set the "
            "cells and nopbc=False first"
        )
    symbols = [data["atom_names"][tt] for tt in data["atom_types"]]
    unknown = sorted(set(symbols) - set(ELEMENTS))
    if unknown:
        raise ValueError(f"RMG needs chemical element symbols, but got {unknown}")

    noncollinear = any(
        _is_true(options.get(key, False)) for key in ("noncollinear", "spinorbit")
    )
    spins = _spin_columns(init_spin, symbols, noncollinear)
    if spins is None and (
        noncollinear or _is_true(options.get("spin_polarization", False))
    ):
        raise ValueError("init_spin is required for spin-polarized RMG calculations")

    cell = np.asarray(data["cells"][frame_idx])
    # RMG may rotate the lattice to its standard orientation, so the positions
    # are given in crystal coordinates. The second modulo handles values that
    # round to 1.
    fractional = np.linalg.solve(cell.T, np.asarray(data["coords"][frame_idx]).T).T
    fractional = np.round(fractional % 1.0, 12) % 1.0
    if data.get("move") is not None:
        move = np.asarray(data["move"][frame_idx], dtype=int)
    else:
        move = np.ones((len(symbols), 3), dtype=int)

    lattice = _avoid_wrong_lattice_type(cell / BOHR)
    options = {"calculation_mode": "Quench Electrons", **options}
    if "kpoints" in options:
        options = _kpoint_options(options)
        options["kpoints"] = _format_kpoints(options["kpoints"])
    lines = [
        f'{key} = "{val if key == "kpoints" else _format_value(key, val)}"'
        for key, val in options.items()
    ]
    lines += [
        "",
        'bravais_lattice_type = "None"',
        'lattice_units = "Bohr"',
        'lattice_vector = "',
    ]
    lines += ["  ".join(f"{xx:18.12f}" for xx in vec) for vec in lattice]
    lines += ['"', "", 'atomic_coordinate_type = "Cell Relative"', 'atoms = "']
    for idx, symbol in enumerate(symbols):
        line = f"{symbol:<2s}  " + "  ".join(f"{xx:.12f}" for xx in fractional[idx])
        line += "  " + " ".join(str(mm) for mm in move[idx])
        if spins is not None:
            line += "  " + " ".join(f"{ss:.6f}" for ss in spins[idx])
        lines.append(line)
    lines.append('"')
    return "\n".join(lines) + "\n"
