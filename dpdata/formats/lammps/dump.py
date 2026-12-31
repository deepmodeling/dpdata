#!/usr/bin/env python3
from __future__ import annotations

import numbers
import os
import sys
from typing import TYPE_CHECKING

import numpy as np

from dpdata.utils import open_file

if TYPE_CHECKING:
    from dpdata.utils import FileType

lib_path = os.path.dirname(os.path.realpath(__file__))
sys.path.append(lib_path)
import warnings

import lmp


class UnwrapWarning(UserWarning):
    pass


warnings.simplefilter("once", UnwrapWarning)


def _is_data_line(line):
    """Tell payload lines apart from blanks and ``#`` comments.

    LAMMPS itself never writes either, but concatenated or post-processed
    trajectories often carry them, and every consumer of a block parses its
    lines as numbers.
    """
    stripped = line.strip()
    return bool(stripped) and not stripped.startswith("#")


def _is_item_header(line, key=None):
    """Return whether a non-comment line starts with a LAMMPS ITEM header."""
    prefix = "ITEM:" if key is None else f"ITEM: {key}"
    return _is_data_line(line) and line.lstrip().startswith(prefix)


def _get_block(lines, key):
    for idx in range(len(lines)):
        if _is_item_header(lines[idx], key):
            break
    idx_s = idx + 1
    for idx in range(idx_s, len(lines)):
        if _is_item_header(lines[idx]):
            break
    idx_e = idx
    if idx_e == len(lines) - 1:
        idx_e += 1
    return [ii for ii in lines[idx_s:idx_e] if _is_data_line(ii)], lines[idx_s - 1]


def get_atype(lines, type_idx_zero=False):
    blk, head = _get_block(lines, "ATOMS")
    keys = head.split()
    id_idx = keys.index("id") - 2
    tidx = keys.index("type") - 2
    atype = []
    for ii in blk:
        atype.append([int(ii.split()[id_idx]), int(ii.split()[tidx])])
    atype.sort()
    atype = np.array(atype, dtype=int)
    if type_idx_zero:
        return atype[:, 1] - 1
    else:
        return atype[:, 1]


def get_natoms(lines):
    blk, head = _get_block(lines, "NUMBER OF ATOMS")
    return int(blk[0])


def get_natomtypes(lines):
    atype = get_atype(lines)
    return max(atype)


def get_natoms_vec(lines):
    atype = get_atype(lines)
    natoms_vec = []
    natomtypes = get_natomtypes(lines)
    for ii in range(natomtypes):
        natoms_vec.append(sum(atype == ii + 1))
    assert sum(natoms_vec) == get_natoms(lines)
    return natoms_vec


def get_coordtype_and_scalefactor(keys):
    # 4 types in total,with different scaling factor
    key_pc = ["x", "y", "z"]  # plain cartesian, sf = 1
    key_uc = ["xu", "yu", "zu"]  # unwraped cartesian, sf = 1
    key_s = ["xs", "ys", "zs"]  # scaled by lattice parameter, sf = lattice parameter
    key_su = ["xsu", "ysu", "zsu"]  # scaled and unfolded,sf = lattice parameter
    lmp_coor_type = [key_pc, key_uc, key_s, key_su]
    sf = [0, 0, 1, 1]
    uw = [0, 1, 0, 1]  # unwraped or not
    for k in range(4):
        if all(i in keys for i in lmp_coor_type[k]):
            return lmp_coor_type[k], sf[k], uw[k]


def safe_get_posi(lines, cell, orig=np.zeros(3), unwrap=False):
    blk, head = _get_block(lines, "ATOMS")
    keys = head.split()
    coord_tp_and_sf = get_coordtype_and_scalefactor(keys)
    assert coord_tp_and_sf is not None, "Dump file does not contain atomic coordinates!"
    coordtype, sf, uw = coord_tp_and_sf
    id_idx = keys.index("id") - 2
    xidx = keys.index(coordtype[0]) - 2
    yidx = keys.index(coordtype[1]) - 2
    zidx = keys.index(coordtype[2]) - 2
    posis = []
    for ii in blk:
        words = ii.split()
        posis.append(
            [
                float(words[id_idx]),
                float(words[xidx]),
                float(words[yidx]),
                float(words[zidx]),
            ]
        )
    posis.sort()
    posis = np.array(posis)[:, 1:4]
    if not sf:
        posis = (posis - orig) @ np.linalg.inv(
            cell
        )  # Convert to scaled coordinates for unscaled coordinates
    if uw and unwrap:
        return (
            posis @ cell
        )  # convert scaled coordinates back to Cartesien coordinates unwrap at the periodic boundaries
    else:
        if uw and not unwrap:
            warnings.warn(
                message="Your dump file contains unwrapped coordinates, but you did not specify unwrapping (unwrap = True). The default is wrapping at periodic boundaries (unwrap = False).\n",
                category=UnwrapWarning,
            )
        return (
            (posis % 1) @ cell
        )  # Convert scaled coordinates back to Cartesien coordinates with wraping at periodic boundary conditions


def get_dumpbox(lines):
    """Return bounds and tilt factors for orthogonal or restricted boxes."""
    return _bounds_and_tilt(*_get_block(lines, "BOX BOUNDS"))


def _bounds_and_tilt(blk, h):
    bounds = np.zeros([3, 2])
    tilt = np.zeros([3])
    load_tilt = "xy xz yz" in h
    for dd in range(3):
        info = [float(jj) for jj in blk[dd].split()]
        bounds[dd][0] = info[0]
        bounds[dd][1] = info[1]
        if load_tilt:
            tilt[dd] = info[2]
    return bounds, tilt


def _is_general_triclinic(header):
    return header.split()[3:5] == ["abc", "origin"]


def _get_origin_and_cell(lines):
    """Read orthogonal, restricted triclinic or general triclinic dump boxes."""
    block, header = _get_block(lines, "BOX BOUNDS")
    if _is_general_triclinic(header):
        # Each row gives an edge vector and one component of the origin.
        box = np.array([line.split()[:4] for line in block[:3]], dtype=float)
        return box[:, 3], box[:, :3]
    return dumpbox2box(*_bounds_and_tilt(block, header))


def dumpbox2box(bounds, tilt):
    xy = tilt[0]
    xz = tilt[1]
    yz = tilt[2]
    xlo = bounds[0][0] - min(0.0, xy, xz, xy + xz)
    xhi = bounds[0][1] - max(0.0, xy, xz, xy + xz)
    ylo = bounds[1][0] - min(0.0, yz)
    yhi = bounds[1][1] - max(0.0, yz)
    zlo = bounds[2][0]
    zhi = bounds[2][1]
    info = [[xlo, xhi], [ylo, yhi], [zlo, zhi]]
    return lmp.lmpbox2box(info, tilt)


def box2dumpbox(orig, box):
    lohi, tilt = lmp.box2lmpbox(orig, box)
    xy = tilt[0]
    xz = tilt[1]
    yz = tilt[2]
    bounds = np.zeros([3, 2])
    bounds[0][0] = lohi[0][0] + min(0.0, xy, xz, xy + xz)
    bounds[0][1] = lohi[0][1] + max(0.0, xy, xz, xy + xz)
    bounds[1][0] = lohi[1][0] + min(0.0, yz)
    bounds[1][1] = lohi[1][1] + max(0.0, yz)
    bounds[2][0] = lohi[2][0]
    bounds[2][1] = lohi[2][1]
    return bounds, tilt


def _iter_frames(fp):
    """Yield one LAMMPS dump frame at a time without retaining skipped frames."""
    frame = []
    for raw_line in fp:
        line = raw_line.rstrip("\n")
        if _is_item_header(line, "TIMESTEP"):
            if frame:
                yield frame
            frame = [line]
        elif not line:
            # Blank separators are common in concatenated trajectories and do
            # not belong to any numeric dump section.
            continue
        elif frame:
            # Ignore any preamble before the first TIMESTEP marker, matching the
            # historical loader behavior.
            frame.append(line)
    if frame:
        yield frame


def _normalize_frame_indices(f_idx):
    """Validate frame indices while preserving their order and duplicates."""
    if isinstance(f_idx, numbers.Integral) and not isinstance(f_idx, bool):
        indices = [int(f_idx)]
    else:
        try:
            indices = list(f_idx)
        except TypeError as exc:
            raise TypeError(
                "f_idx must be an integer or an iterable of integers"
            ) from exc

    if not indices:
        raise ValueError("f_idx must not be empty")

    normalized = []
    for index in indices:
        if not isinstance(index, numbers.Integral) or isinstance(index, bool):
            raise TypeError("f_idx must contain only integers")
        if index < 0:
            raise ValueError("f_idx must contain only non-negative frame indices")
        normalized.append(int(index))
    return normalized


def load_file(
    fname: FileType,
    begin=0,
    step=1,
    f_idx: int | list[int] | np.ndarray | None = None,
):
    """Load selected frames from a LAMMPS dump file.

    Parameters
    ----------
    fname : FileType
        Dump file path or an open text file object.
    begin : int, optional
        First frame to load when ``f_idx`` is not provided.
    step : int, optional
        Interval between loaded frames when ``f_idx`` is not provided.
    f_idx : int or array-like of int, optional
        Specific non-negative frame indices to load. The requested order and
        duplicate indices are preserved. This option cannot be combined with
        non-default ``begin`` or ``step`` values.

    Returns
    -------
    list[str]
        Lines belonging to the selected frames.

    Raises
    ------
    IndexError
        If any requested frame index is outside the trajectory.
    TypeError
        If ``f_idx`` contains a non-integer value.
    ValueError
        If ``f_idx`` is empty, contains a negative value, or is combined with
        non-default ``begin`` or ``step`` values.
    """
    if f_idx is not None:
        if begin != 0 or step != 1:
            raise ValueError("f_idx cannot be combined with begin or step")

        frame_indices = _normalize_frame_indices(f_idx)
        requested = set(frame_indices)
        last_requested = max(requested)
        selected = {}
        nframes = 0

        with open_file(fname) as fp:
            for frame_index, frame in enumerate(_iter_frames(fp)):
                nframes = frame_index + 1
                if frame_index in requested:
                    selected[frame_index] = frame
                if frame_index == last_requested:
                    # The generator retains only the current frame, so stopping
                    # here avoids reading and parsing the remainder of the file.
                    break

        missing = sorted(requested.difference(selected))
        if missing:
            raise IndexError(
                f"Requested frame indices {missing} are out of range for "
                f"a trajectory containing {nframes} frames"
            )

        lines = []
        for frame_index in frame_indices:
            lines.extend(selected[frame_index])
        return lines

    if begin < 0:
        raise ValueError("begin must be non-negative")
    if step <= 0:
        raise ValueError("step must be positive")

    lines = []
    with open_file(fname) as fp:
        for frame_index, frame in enumerate(_iter_frames(fp)):
            if frame_index >= begin and (frame_index - begin) % step == 0:
                lines.extend(frame)
    return lines


def get_spin_keys(inputfile):
    """
    Read input file and get the keys for spin info in dump.

    Parameters
    ----------
    inputfile : str
        Path to the input file.

    Returns
    -------
    list or None
        List of spin info keys if found, None otherwise.
    """
    if inputfile is None:
        return None

    if not os.path.isfile(inputfile):
        warnings.warn(f"Input file {inputfile} not found.")
        return None

    with open(inputfile) as f:
        for line in f.readlines():
            ls = line.split()
            if (
                len(ls) > 7
                and ls[0] == "compute"
                and all(key in ls for key in ["sp", "spx", "spy", "spz"])
            ):
                compute_name = ls[1]
                return [
                    f"c_{compute_name}[{ls.index(key) - 3}]"
                    for key in ["sp", "spx", "spy", "spz"]
                ]

    return None


def get_spin(lines, spin_keys):
    """
    Get the spin info from the dump file.

    Parameters
    ----------
    lines : list
        The content of the dump file.
    spin_keys : list
        The keys for spin info in dump file.
    the spin info is stored in sp, spx, spy, spz or spin_keys, which is the spin norm and the spin vector
    1 1 0.00141160 5.64868599 0.01005602 1.54706291 0.00000000 0.00000000 1.00000000 -1.40772100 -2.03739417 -1522.64797384 -0.00397809 -0.00190426 -0.00743976
    """
    blk, head = _get_block(lines, "ATOMS")
    heads = head.split()

    if spin_keys is not None and all(i in heads for i in spin_keys):
        key = spin_keys
    else:
        return None

    try:
        idx_id = heads.index("id") - 2
        idx_sp, idx_spx, idx_spy, idx_spz = (heads.index(k) - 2 for k in key)

        norm = []
        vec = []
        atom_ids = []
        for line in blk:
            words = line.split()
            norm.append([float(words[idx_sp])])
            vec.append(
                [float(words[idx_spx]), float(words[idx_spy]), float(words[idx_spz])]
            )
            atom_ids.append(int(words[idx_id]))

        spin = np.array(norm) * np.array(vec)
        atom_ids, spin = zip(*sorted(zip(atom_ids, spin)))
        return np.array(spin)
    except (ValueError, IndexError) as e:
        warnings.warn(f"Error processing spin data: {str(e)}")
        return None


def _atom_line_error(line, head):
    """Return why an ATOMS payload row is unusable, or ``None`` if valid."""
    keys = head.split()
    words = line.split()
    ncols = len(keys) - 2
    if len(words) < ncols:
        return f"truncated atom line {line.strip()!r}"

    try:
        id_idx = keys.index("id") - 2
        type_idx = keys.index("type") - 2
    except ValueError:
        return "ATOMS header is missing an 'id' or 'type' column"

    coord_tp_and_sf = get_coordtype_and_scalefactor(keys)
    if coord_tp_and_sf is None:
        return "ATOMS header does not contain atomic coordinates"
    coordtype, _, _ = coord_tp_and_sf

    try:
        int(words[id_idx])
        int(words[type_idx])
        for key in coordtype:
            float(words[keys.index(key) - 2])
    except (ValueError, IndexError):
        return f"unparsable atom line {line.strip()!r}"
    return None


def _box_line_error(line, head):
    """Return why a BOX BOUNDS row is unusable, or ``None`` if valid."""
    words = line.split()
    if _is_general_triclinic(head):
        ncols = 4
    else:
        ncols = 3 if "xy xz yz" in head else 2
    if len(words) < ncols:
        return f"truncated box bound line {line.strip()!r}"

    try:
        for word in words:
            float(word)
    except ValueError:
        return f"unparsable box bound line {line.strip()!r}"
    return None


def _describe_incomplete_frame(frame_lines):
    """Return why a dump frame is unusable, or ``None`` when it is intact.

    A run killed mid-write leaves a final frame whose sections are missing or
    short. Reporting that here keeps the failure legible instead of surfacing
    as a ragged-array error deep inside the coordinate readers.
    """
    for key in ("NUMBER OF ATOMS", "BOX BOUNDS", "ATOMS"):
        if not any(_is_item_header(line, key) for line in frame_lines):
            return f"missing the 'ITEM: {key}' section"

    natoms_blk, _ = _get_block(frame_lines, "NUMBER OF ATOMS")
    if not natoms_blk:
        return "empty 'ITEM: NUMBER OF ATOMS' section"
    try:
        natoms = int(natoms_blk[0])
    except ValueError:
        return f"unparsable atom count {natoms_blk[0].strip()!r}"

    box_blk, box_head = _get_block(frame_lines, "BOX BOUNDS")
    if len(box_blk) < 3:
        return f"only {len(box_blk)} of 3 box bound lines"
    for ii in box_blk[:3]:
        error = _box_line_error(ii, box_head)
        if error is not None:
            return error

    atoms_blk, head = _get_block(frame_lines, "ATOMS")
    if len(atoms_blk) != natoms:
        return f"{len(atoms_blk)} atom lines for {natoms} atoms"
    for ii in atoms_blk:
        error = _atom_line_error(ii, head)
        if error is not None:
            return error
    return None


def _drop_incomplete_frames(array_lines):
    """Keep the intact frames, warning once per frame that is dropped."""
    kept = []
    for idx, frame_lines in enumerate(array_lines):
        reason = _describe_incomplete_frame(frame_lines)
        if reason is None:
            kept.append(frame_lines)
        else:
            warnings.warn(
                f"incomplete frame {idx} in the dump file ({reason}); it is ignored"
            )
    return kept


def _clamp_after_atom_payload(frame_lines):
    """Discard non-ITEM trailers after the declared atom payload.

    Blank and comment lines may appear inside a post-processed ATOMS block,
    so the physical line count cannot locate its end. Count only payload lines
    and leave short frames untouched for ``_describe_incomplete_frame`` to
    diagnose.
    """
    natoms_blk, _ = _get_block(frame_lines, "NUMBER OF ATOMS")
    if not natoms_blk:
        return frame_lines
    try:
        natoms = int(natoms_blk[0])
    except ValueError:
        return frame_lines

    atoms_header = next(
        (idx for idx, line in enumerate(frame_lines) if _is_item_header(line, "ATOMS")),
        None,
    )
    if atoms_header is None:
        return frame_lines
    if natoms == 0:
        return frame_lines[: atoms_header + 1]

    head = frame_lines[atoms_header]
    payload_lines = 0
    for idx in range(atoms_header + 1, len(frame_lines)):
        if (
            _is_data_line(frame_lines[idx])
            and _atom_line_error(frame_lines[idx], head) is None
        ):
            payload_lines += 1
            if payload_lines == natoms:
                return frame_lines[: idx + 1]
    return frame_lines


def system_data(
    lines, type_map=None, type_idx_zero=True, unwrap=False, input_file=None
):
    array_lines = split_traj(lines)
    if array_lines is None:
        raise RuntimeError(
            "no 'ITEM: TIMESTEP' marker found; this is not a LAMMPS dump file"
        )
    array_lines = _drop_incomplete_frames(array_lines)
    if not array_lines:
        raise RuntimeError("no complete frame found in the dump file")
    lines = array_lines[0]
    system = {}
    system["atom_numbs"] = get_natoms_vec(lines)
    system["atom_names"] = []
    if type_map is None:
        for ii in range(len(system["atom_numbs"])):
            system["atom_names"].append("TYPE_%d" % ii)  # noqa: UP031
    else:
        assert len(type_map) >= len(system["atom_numbs"])
        for ii in range(len(system["atom_numbs"])):
            system["atom_names"].append(type_map[ii])
    orig, cell = _get_origin_and_cell(lines)
    system["orig"] = np.array(orig) - np.array(orig)
    system["cells"] = [np.array(cell)]
    system["atom_types"] = get_atype(lines, type_idx_zero=type_idx_zero)
    system["coords"] = [safe_get_posi(lines, cell, np.array(orig), unwrap)]
    spin_keys = get_spin_keys(input_file)
    spin = get_spin(lines, spin_keys)
    has_spin = False
    if spin is not None:
        system["spins"] = [spin]
        has_spin = True
    for ii in range(1, len(array_lines)):
        orig, cell = _get_origin_and_cell(array_lines[ii])
        system["cells"].append(cell)
        atype = get_atype(array_lines[ii], type_idx_zero=type_idx_zero)
        # map atom type; a[as[a][as[as[b]]]] = b[as[b][as^{-1}[b]]] = b[id]
        idx = np.argsort(atype, kind="stable")[
            np.argsort(np.argsort(system["atom_types"], kind="stable"), kind="stable")
        ]
        system["coords"].append(
            safe_get_posi(array_lines[ii], cell, np.array(orig), unwrap)[idx]
        )
        if has_spin:
            spin = get_spin(array_lines[ii], spin_keys)
            if spin is not None:
                system["spins"].append(spin[idx])
            else:
                warnings.warn(
                    f"Warning: spin info is not found in frame {ii}, remove spin info."
                )
                system.pop("spins")
                has_spin = False
    if has_spin:
        system["spins"] = np.array(system["spins"])
    system["cells"] = np.array(system["cells"])
    system["coords"] = np.array(system["coords"])
    return system


def split_traj(dump_lines):
    marks = []
    for idx, ii in enumerate(dump_lines):
        if _is_item_header(ii, "TIMESTEP"):
            marks.append(idx)
    if len(marks) == 0:
        return None
    # Slice every frame at the next marker instead of reusing the first
    # frame's length. A truncated final frame, or any extra line anywhere in
    # the file, otherwise shifts each later frame out of alignment.
    bounds = [*marks, len(dump_lines)]
    return [
        _clamp_after_atom_payload(dump_lines[bounds[ii] : bounds[ii + 1]])
        for ii in range(len(marks))
    ]


def from_system_data(system, f_idx=0, timestep=0):
    """Convert system data to LAMMPS dump format string.

    Parameters
    ----------
    system : dict
        System data dictionary containing atoms, coordinates, cell, etc.
    f_idx : int, optional
        Frame index to dump (default: 0)
    timestep : int, optional
        Timestep number for the dump (default: 0)

    Returns
    -------
    str
        LAMMPS dump format string
    """
    ret = ""

    # Get basic system info
    natoms = sum(system["atom_numbs"])
    coords = system["coords"][f_idx]
    cell = system["cells"][f_idx]
    atom_types = system["atom_types"]
    orig = system.get("orig", np.zeros(3))

    # The xy/xz/yz format needs a restricted box. Rotate the positions
    # about the box origin along with the cell, as for LAMMPS data files.
    if np.any(np.triu(cell, k=1)) or np.any(np.diag(cell) < 0):
        cell, relative = lmp.rotate_to_lower_triangle(cell, coords - orig)
        coords = relative + orig

    # Convert cell to dump format (bounds and tilt)
    bounds, tilt = box2dumpbox(orig, cell)

    # Write timestep
    ret += "ITEM: TIMESTEP\n"
    ret += f"{timestep}\n"

    # Write number of atoms
    ret += "ITEM: NUMBER OF ATOMS\n"
    ret += f"{natoms}\n"

    # Write box bounds
    ret += "ITEM: BOX BOUNDS xy xz yz pp pp pp\n"
    ret += f"{bounds[0][0]:.10f} {bounds[0][1]:.10f} {tilt[0]:.10f}\n"
    ret += f"{bounds[1][0]:.10f} {bounds[1][1]:.10f} {tilt[1]:.10f}\n"
    ret += f"{bounds[2][0]:.10f} {bounds[2][1]:.10f} {tilt[2]:.10f}\n"

    # Write atoms header
    ret += "ITEM: ATOMS id type x y z\n"

    # Write atom data
    for ii in range(natoms):
        atom_id = ii + 1  # LAMMPS uses 1-based indexing
        atom_type = atom_types[ii] + 1  # LAMMPS uses 1-based type indexing
        x, y, z = coords[ii]
        ret += f"{atom_id} {atom_type} {x:.10f} {y:.10f} {z:.10f}\n"

    return ret


if __name__ == "__main__":
    # fname = 'dump.hti'
    # lines = open(fname).read().split('\n')
    # # print(get_natoms(lines))
    # # print(get_natomtypes(lines))
    # # print(get_natoms_vec(lines))
    # posi = get_posi(lines)
    # dbox1, tilt1 = box2dumpbox(orig, box)
    # print(dbox - dbox1)
    # print(tilt - tilt1)
    # print(orig)
    # print(box)
    # np.savetxt('tmp.out', posi - orig, fmt='%.6f')
    # print(system_data(lines))
    lines = load_file("conf_unfold.dump", begin=0, step=1)
    al = split_traj(lines)
    s = system_data(lines, ["O", "H"])
    # l = np.linalg.norm(s['cells'][1],axis=1)
    # p = s['coords'][0] + l
    # np.savetxt('p',p,fmt='%1.10f')
