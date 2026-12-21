"""Read periodic MD data and preserve atom identity through folding and export."""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import re

import numpy as np
from scipy.spatial import cKDTree


def check_cell(cell):
    if not np.isfinite(cell).all() or np.linalg.det(cell) <= 0 or np.linalg.cond(cell) > 1e6:
        raise ValueError("Expected a finite, nonsingular, right-handed cell.")
    return cell


def wrap(frac):
    # Remainder can round a tiny negative input to exactly 1.0.
    wrapped = np.remainder(frac, 1.0)
    wrapped[wrapped == 1] = 0
    return wrapped


@dataclass
class Snapshot:
    step: int
    source: np.ndarray
    rw: np.ndarray
    cell: np.ndarray
    lattice_round: int

    @property
    def key(self):
        return self.step, self.lattice_round

    def positions(self, frames):
        return frames[self.source, np.arange(len(self.source))]


@dataclass
class Frame:
    cell: np.ndarray
    species: np.ndarray
    frac: np.ndarray
    ids: np.ndarray | None = None
    time: str | None = None


def read_poscar(path):
    """VASP 5/6 POSCAR, including volume, Cartesian, and selective dynamics."""
    lines = Path(path).read_text(encoding="utf-8-sig").splitlines()
    if len(lines) < 9:
        raise ValueError("Truncated POSCAR.")
    scale = np.array(lines[1].split(), float)
    lattice = np.array([line.split()[:3] for line in lines[2:5]], float)
    check_cell(lattice)
    if scale.size == 1 and scale[0] < 0:
        scale = (-scale / np.linalg.det(lattice)) ** (1 / 3)
    if scale.size not in (1, 3) or np.any(scale <= 0):
        raise ValueError("Invalid POSCAR scale.")
    cell = check_cell(lattice * scale)
    labels = lines[5].split()
    counts = np.array(lines[6].split(), int)
    if (
        not all(re.fullmatch("[A-Z][a-z]?", s) for s in labels)
        or len(labels) != len(counts)
        or np.any(counts <= 0)
        or not labels
    ):
        raise ValueError("Expected POSCAR element labels and positive counts.")
    start = 7 + int(lines[7].strip().lower().startswith("s"))
    mode = lines[start].strip().lower()
    rows = lines[start + 1 : start + 1 + sum(counts)]
    positions = np.array([row.split()[:3] for row in rows], float)
    if positions.shape != (sum(counts), 3) or not np.isfinite(positions).all():
        raise ValueError("Incomplete or invalid POSCAR positions.")
    if mode.startswith(("c", "k")):
        positions = (positions * scale) @ np.linalg.inv(cell)
    elif not mode.startswith("d"):
        raise ValueError("Expected Direct or Cartesian coordinates.")
    return Frame(cell, np.repeat(labels, counts), wrap(positions))


def xyz_frames(path, fallback_cell=None):
    """Stream GPUMD/extxyz. Plain XYZ requires a separately known fixed box."""
    with Path(path).open(encoding="utf-8-sig") as stream:
        for line in stream:
            if not line.strip():
                continue
            count = int(line)
            header = stream.readline()
            if count < 1 or not header:
                raise ValueError("Invalid XYZ atom count or truncated header.")
            fields = {
                k.lower(): v.strip("\"'")
                for k, v in re.findall(r"""(\w+)\s*=\s*("[^"]*"|'[^']*'|\S+)""", header)
            }
            if "pbc" in fields:
                pbc = fields["pbc"].lower().split()
                if len(pbc) != 3 or not all(x in ("t", "true", "1") for x in pbc):
                    raise ValueError("Only three-dimensional periodic cells are supported.")
            if "lattice" in fields:
                cell = check_cell(np.array(fields["lattice"].split(), float).reshape(3, 3))
            elif fallback_cell is not None:
                cell = fallback_cell
            else:
                raise ValueError("model.xyz needs Lattice or explicit --repeats.")
            props = fields.get("properties", "species:S:1:pos:R:3").split(":")
            columns = {}
            width = 0
            if len(props) % 3:
                raise ValueError("Malformed XYZ Properties.")
            for name, kind, size in zip(props[::3], props[1::3], props[2::3]):
                name = name.lower()
                if name in columns or int(size) <= 0:
                    raise ValueError("Invalid or repeated XYZ property.")
                columns[name] = (width, kind.upper(), int(size))
                width += int(size)
            required = {"species": ("S", 1), "pos": ("R", 3)}
            if "id" in columns:
                required["id"] = ("I", 1)
            for name, spec in required.items():
                if name not in columns or columns[name][1:] != spec:
                    raise ValueError(f"Invalid or missing XYZ property {name}.")
            element = columns["species"][0]
            pos = columns["pos"][0]
            symbols = []
            cart = np.empty((count, 3))
            ids = np.empty(count, dtype=np.int64) if "id" in columns else None
            for i in range(count):
                row = stream.readline().split()
                if len(row) != width:
                    raise ValueError(f"{path}, atom {i + 1}: expected {width} fields.")
                symbols.append(row[element])
                cart[i] = row[pos : pos + 3]
                if ids is not None:
                    ids[i] = int(row[columns["id"][0]])
            if ids is not None and len(np.unique(ids)) != count:
                raise ValueError("Duplicate atom IDs.")
            if not np.isfinite(cart).all():
                raise ValueError("Nonfinite XYZ position.")
            yield Frame(
                cell, np.array(symbols), wrap(cart @ np.linalg.inv(cell)), ids, fields.get("time")
            )


def read_model(path, unit, repeats=None):
    if repeats is not None and min(repeats) < 1:
        raise ValueError("--repeats must be positive.")
    fallback = None if repeats is None else np.diag(repeats) @ unit.cell
    frames = xyz_frames(path, fallback)
    model = next(frames, None)
    if model is None or next(frames, None) is not None:
        raise ValueError("model.xyz must contain exactly one frame.")
    return model, supercell_matrix(model, unit, repeats)


def supercell_matrix(model, unit, repeats=None):
    """Verify the integer cell mapping and stoichiometry for a reference frame."""
    transform = np.rint(model.cell @ np.linalg.inv(unit.cell)).astype(int)
    if repeats is not None and not np.array_equal(transform, np.diag(repeats)):
        raise ValueError("--repeats disagrees with model.xyz.")
    if not np.allclose(transform @ unit.cell, model.cell, atol=2e-5, rtol=1e-6):
        raise ValueError("model.xyz is not an integer supercell of the POSCAR.")
    copies = round(np.linalg.det(transform))
    composition = {s: n * copies for s, n in Counter(unit.species).items()}
    if copies < 1 or Counter(model.species) != composition:
        raise ValueError("POSCAR composition times det(S) differs from model.xyz.")
    return transform


def align_frame(frame, model):
    if not np.allclose(frame.cell, model.cell, atol=1e-7, rtol=1e-8):
        raise ValueError("Changing MD cell. Supply a fixed-box trajectory matching model.xyz.")
    if (frame.ids is None) != (model.ids is None):
        raise ValueError("Supply id:I:1 in both files or neither.")
    if frame.ids is not None:
        order = np.argsort(frame.ids)
        order = order[np.argsort(np.argsort(model.ids))]
        if not np.array_equal(frame.ids[order], model.ids):
            raise ValueError("MD atom IDs differ from the model.")
        frame.species = frame.species[order]
        frame.frac = frame.frac[order]
    if not np.array_equal(frame.species, model.species):
        raise ValueError("MD atom count, species, or order differs from model.xyz.")
    return frame.frac


def face_heights(cell):
    return 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)


def periodic_squared(frac, reference, cell):
    """Squared shortest-image distances, including oblique cells."""
    diff = frac - reference
    diff -= np.rint(diff)
    squared = np.sum((diff @ cell) ** 2, axis=1)
    heights = face_heights(cell)
    far = squared > (min(heights) / 2) ** 2
    gram = cell @ cell.T
    if far.any() and not np.array_equal(gram, np.diag(np.diag(gram))):
        # A shorter vector has |fractional component k| <= length / height[k].
        bound = np.floor(np.sqrt(squared.max()) / heights + 0.5).astype(int)
        candidates = diff[far]
        shortest = squared[far]
        for offset in product(*(range(-b, b + 1) for b in bound)):
            d2 = np.sum(((candidates + offset) @ cell) ** 2, axis=1)
            np.minimum(shortest, d2, out=shortest)
        squared[far] = shortest
    return squared


def periodic_rms(frac, reference, cell):
    return float(np.sqrt(periodic_squared(frac, reference, cell).mean()))


def site_mapping(model, unit, matrix):
    """Label unambiguous diagonal replicas from the reference, never from a moved atom."""
    repeats = np.diag(matrix)
    if np.any(repeats <= 0) or not np.array_equal(matrix, np.diag(repeats)):
        return None
    scaled = model.frac * repeats
    site = np.empty(len(scaled), int)
    for symbol in set(model.species):
        slots = np.flatnonzero(unit.species == symbol)
        rows = np.flatnonzero(model.species == symbol)
        tree = cKDTree(unit.frac[slots], boxsize=1.0)
        distance, index = tree.query(wrap(scaled[rows]))
        if np.max(distance) > 1e-4:
            return None
        site[rows] = slots[index]
    index = np.rint(scaled - unit.frac[site]).astype(int) % repeats
    if len(np.unique(np.column_stack((site, index)), axis=0)) != len(scaled):
        return None
    return repeats, site + 1, index


def nearest_distances(frac, cell, types):
    """Nearest neighbor of each species per atom, censored at half a face height."""
    cutoff = min(face_heights(cell)) / 2
    lengths = np.linalg.norm(cell, axis=1)
    orthogonal = np.allclose(cell @ cell.T, np.diag(lengths**2), atol=1e-10, rtol=0)
    groups = [frac[types == i] for i in range(types.max() + 1)]
    nearest = {}
    for i, group in enumerate(groups):
        if orthogonal:
            tree = cKDTree((group * lengths) % lengths, boxsize=lengths)
        else:
            images = np.array(list(product((-1, 0, 1), repeat=3)))
            points = (group + images[:, None, :]).reshape(-1, 3) @ cell
            tree = cKDTree(points)
        for j, other in enumerate(groups):
            points = (other * lengths) % lengths if orthogonal else other @ cell
            k = 2 if i == j else 1
            distances = tree.query(points, k=[k], distance_upper_bound=cutoff)[0]
            nearest[j, i] = np.minimum(distances.ravel(), cutoff)
    return nearest


def contact_limits(frac, cell, types):
    """Shortest observed unlike/like pair distances in the specified metric."""
    distances = nearest_distances(frac, cell, types)
    return np.array(
        [[distances[i, j].min() for j in range(types.max() + 1)] for i in range(types.max() + 1)]
    )


class ContactEnvelope:
    """Empirical lower envelope of nearest-neighbor order statistics in the MD cell."""

    def __init__(self, pdf):
        self.cell = pdf.cell
        self.types = pdf.types
        self.labels = pdf.labels
        self.lower = {}
        self.tail_end = {}
        self.limits = np.full(pdf.pair_index.shape, np.inf)

    def observe(self, frac):
        for pair, d in nearest_distances(frac, self.cell, self.types).items():
            d.sort()
            self.lower[pair] = np.minimum(self.lower.get(pair, d), d)
            self.tail_end[pair] = max(self.tail_end.get(pair, 0.0), d[0])
            self.limits[pair] = self.lower[pair][0]

    def check(self, frac):
        # At rank k, a smaller distance than the minimum kth distance over MD
        # implies a larger cumulative count than any sampled frame at that radius.
        reports = []
        for (i, j), d in nearest_distances(frac, self.cell, self.types).items():
            d.sort()
            end = self.tail_end[i, j]
            mask = (d <= end + 1e-9) & (d < self.lower[i, j] - 1e-9)
            reports.append(
                dict(
                    center=self.labels[i],
                    neighbor=self.labels[j],
                    reference_tail_end_A=float(end),
                    ranks_outside_md=int(mask.sum()),
                    shortest_reference_A=float(d[0]),
                )
            )
        return reports


def vector_text(values):
    return " ".join(f"{x:.16g}" for x in values)


def write_xyz(stream, cell, frac, model, sources, metadata):
    ids = model.ids if model.ids is not None else np.arange(1, len(frac) + 1)
    stream.write(
        f'{len(frac)}\nLattice="{vector_text(cell.ravel())}" pbc="T T T" '
        "Properties=species:S:1:pos:R:3:id:I:1:md_frame:I:1 " + metadata + "\n"
    )
    for symbol, xyz, atom, frame in zip(model.species, frac @ cell, ids, sources, strict=True):
        stream.write(f"{symbol} {vector_text(xyz)} {atom} {frame + 1}\n")


def cell_parameters(cell):
    lengths = np.linalg.norm(cell, axis=1)
    axes = cell / lengths[:, None]
    angles = [
        np.degrees(np.arccos(np.clip(axes[a] @ axes[b], -1.0, 1.0)))
        for a, b in ((1, 2), (0, 2), (0, 1))
    ]
    return [*lengths, *angles]


def write_cloud(path, cell, frames, species, copies, count):
    """P1 statistical cloud with one unit cell of total statistical weight."""
    with path.open("w", encoding="ascii") as out:
        out.write(f"data_folded_spatial_ensemble\n# Spatial samples, {count} configuration(s).\n")
        keys = "length_a length_b length_c angle_alpha angle_beta angle_gamma".split()
        for key, value in zip(keys, cell_parameters(cell)):
            out.write(f"_cell_{key} {value:.14g}\n")
        out.write(
            "_space_group_name_H-M_alt 'P 1'\nloop_\n_space_group_symop_operation_xyz\n"
            "'x,y,z'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n"
            "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n"
        )
        weight = 1 / (copies * count)
        for step, frac in enumerate(frames):
            for index, (s, f) in enumerate(
                zip(species, frac, strict=True), step * len(species) + 1
            ):
                out.write(f"{s}{index} {s} {vector_text(f)} {weight:.16g}\n")
