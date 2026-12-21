"""Equal-frame neutron PDF and unweighted structural RDF from a periodic trajectory."""

from dataclasses import dataclass
from itertools import chain
from pathlib import Path

import numpy as np

from structures import align_frame, face_heights, read_poscar, supercell_matrix, xyz_frames


@dataclass
class SimulationGrid:
    r: np.ndarray
    obs: None = None


def inputs(args):
    """A self-describing dump is sufficient. Validate supplied references if present."""
    paths = {"dump": args.dump}
    unit = None
    if args.unit.is_file() or args.unit != Path("POSCAR") or args.repeats is not None:
        paths["unit"] = args.unit
        unit = read_poscar(args.unit)
    cell = None
    if args.repeats is not None:
        if min(args.repeats) < 1:
            raise ValueError("--repeats must be positive.")
        cell = np.diag(args.repeats) @ unit.cell
    if args.model.is_file() or args.model != Path("model.xyz"):
        paths["model"] = args.model
        reference = xyz_frames(args.model, cell)
        model = next(reference, None)
        if model is None or next(reference, None) is not None:
            raise ValueError("model.xyz must contain exactly one frame.")
        frames = xyz_frames(args.dump, model.cell)
    else:
        stream = xyz_frames(args.dump, cell)
        model = next(stream, None)
        if model is None:
            raise ValueError("Empty trajectory.")
        frames = chain([model], stream)
    if unit is not None:
        supercell_matrix(model, unit, args.repeats)
    return model, frames, paths


def grid(args, model):
    if not np.isfinite(args.dr) or args.dr <= 0:
        raise ValueError("Require positive finite --dr.")
    height = min(face_heights(model.cell))
    radius = args.rmax
    if radius is None:
        radius = min(50.0, height / 2 - args.dr)
        if args.support is not None:
            radius = min(radius, args.support)
    if not np.isfinite(radius) or not args.dr <= radius < height:
        raise ValueError("Require dr <= rmax < minimum supercell face height.")
    size = int(np.floor(radius / args.dr + 1e-10))
    return SimulationGrid(args.dr * np.arange(1, size + 1))


def simulate(frames, model, pdf, histogram, out, stride):
    """Compute a population standard deviation online, retaining no trajectory cache."""
    count = read = 0
    total = np.zeros((len(pdf.pair_weights), pdf.size), dtype=np.int64)
    mean = np.zeros_like(pdf.obs_r)
    m2 = np.zeros_like(mean)
    for read, frame in enumerate(frames, 1):
        frac = align_frame(frame, model)
        if (read - 1) % stride:
            continue
        hist = histogram(pdf, frac, "simulation")
        total += hist
        curve = pdf.curve(hist)
        count += 1
        delta = curve - mean
        mean += delta / count
        m2 += delta * (curve - mean)
        if count == 1 or count % 100 == 0:
            print(f"Evaluated {count} frames through MD frame {read}", flush=True)
    if not count:
        raise ValueError("Empty trajectory.")
    average = total / count
    if not np.allclose(pdf.curve(average), mean, rtol=1e-10, atol=1e-10):
        raise ArithmeticError("Averaging G(r) and averaging pair counts disagree.")

    partials = pdf.partials(average)
    neutron = pdf.coefficients @ partials
    number = 2 * pdf.volume * average.sum(axis=0) / (pdf.n**2 * pdf.shell)
    stop = len(mean)
    std = np.sqrt(np.maximum(m2 / count, 0.0))
    np.savetxt(
        out / "simulation.csv",
        np.column_stack((pdf.obs_r, mean, std, neutron[:stop], number[:stop])),
        header="r_A,G_mean,G_std,g_neutron,g_number",
        delimiter=",",
        comments="",
        fmt="%.17g",
    )
    names = [f"{pdf.labels[i]}-{pdf.labels[j]}" for i, j in zip(*pdf.pairs)]
    np.savetxt(
        out / "partials.csv",
        np.column_stack((pdf.obs_r, partials[:, :stop].T)),
        header=",".join(["r_A", *names]),
        delimiter=",",
        comments="",
        fmt="%.17g",
    )
    np.savetxt(out / "G_sim.dat", np.column_stack((pdf.obs_r, mean)), fmt="%.17g")
    return dict(
        frames=read,
        frames_used=count,
        stride=stride,
        frame_weighting="equal",
        points=stop,
        full_range_A=[float(pdf.obs_r[0]), float(pdf.obs_r[-1])],
        number_density_A3=pdf.density,
        supercell_A=pdf.cell.tolist(),
        mean_histogram_verified=True,
    )
