"""Fit a neutron G(r) with RMC moves restricted to observed positions of each atom."""

import argparse
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
import json
import mmap
from pathlib import Path
import tempfile

import numpy as np

from pdf_model import PairPDF, read_spectrum
from rmc_native import find_executable, native_histogram, write_rmc6f
from structures import (
    align_frame,
    contact_limits,
    periodic_rms,
    read_model,
    read_poscar,
    site_mapping,
    wrap,
    write_cloud,
    write_xyz,
    xyz_frames,
)


@contextmanager
def trajectory(path, model, pdf):
    """Cache one pass over XYZ on disk. Retain the multiplicity of all MD samples."""
    limits = np.full((len(pdf.labels), len(pdf.labels)), np.inf)
    rms = []
    times = []
    with tempfile.TemporaryFile() as cache:
        for index, frame in enumerate(xyz_frames(path, model.cell)):
            frac = align_frame(frame, model)
            limits = np.minimum(limits, contact_limits(frac, pdf.cell, pdf.types))
            if limits.min() < pdf.dr / 2:
                raise ValueError(
                    f"Overlapping atoms or unresolved distance in MD frame {index + 1}."
                )
            rms.append(periodic_rms(frac, model.frac, pdf.cell))
            time = float(frame.time) if frame.time is not None else None
            if time is not None and not np.isfinite(time):
                raise ValueError("Nonfinite MD time.")
            times.append(time)
            cache.write(frac.tobytes())
        if len(rms) < 2:
            raise ValueError("dump.xyz must contain at least two complete MD frames.")
        cache.flush()
        with mmap.mmap(cache.fileno(), 0, access=mmap.ACCESS_READ) as buffer:
            frames = np.ndarray((len(rms), pdf.n, 3), dtype=np.float64, buffer=buffer)
            yield frames, limits, times, rms


@dataclass
class Snapshot:
    step: int
    source: np.ndarray
    rw: np.ndarray

    def positions(self, frames):
        return frames[self.source, np.arange(len(self.source))]


def optimize(pdf, spectrum, frames, limits, start, hist, moves, seed, save_every):
    """Metropolis annealing on atom/frame indices. All proposals stay on MD support."""
    rng = np.random.default_rng(seed)
    frac = frames[start].copy()
    source = np.full(pdf.n, start, dtype=np.int64)
    curve = pdf.curve(hist)
    rw = spectrum.rw(curve)

    def objective(errors):
        ratios = errors / spectrum.targets
        return float(np.mean(ratios**2))

    def rank(errors):
        return (float(np.max(errors / spectrum.targets)), objective(errors))

    energy = objective(rw)
    temperature = max(energy, 1.0) / pdf.n
    best = Snapshot(0, source.copy(), rw)
    best_hist = hist.copy()
    history = [best]
    accepted = rejected = step = 0
    print("Initial Rw (%)", rw, flush=True)
    while step < moves and not spectrum.converged(rw):
        step += 1
        atom = rng.integers(pdf.n)
        # A uniform choice over other *indices* retains repeated MD samples.
        candidate = rng.integers(len(frames) - 1)
        candidate += int(candidate >= source[atom])
        position = frames[candidate, atom]
        change = pdf.change(frac, atom, position, limits)
        if change is None:
            rejected += 1
        else:
            trial_curve = curve + pdf.curve(change, delta=True)
            trial_rw = spectrum.rw(trial_curve)
            trial_energy = objective(trial_rw)
            cost = trial_energy - energy
            temp = temperature * 0.001 ** (step / moves)
            # A feasible proposal is always retained, even if a mean score worsens.
            if (
                spectrum.converged(trial_rw)
                or cost <= 0
                or rng.random() < np.exp(-0.5 * cost / temp)
            ):
                accepted += 1
                source[atom] = candidate
                frac[atom] = position
                hist += change
                curve, rw, energy = trial_curve, trial_rw, trial_energy
                if rank(rw) < rank(best.rw):
                    best = Snapshot(step, source.copy(), rw)
                    best_hist = hist.copy()
        if step % save_every == 0 or step == moves or spectrum.converged(rw):
            if not np.array_equal(frac, frames[source, np.arange(pdf.n)]):
                raise ArithmeticError("A sampled atom left its MD support.")
            if np.any(hist < 0) or not np.allclose(curve, pdf.curve(hist), atol=1e-9, rtol=1e-10):
                raise ArithmeticError("Incremental PDF drift at a checkpoint.")
            history.append(Snapshot(step, source.copy(), rw))
            print(f"{step} attempts, {accepted} accepted, best Rw (%) {best.rw}", flush=True)
    if all(h.step != best.step for h in history):
        history.append(best)
        history.sort(key=lambda h: h.step)
    return (
        best,
        best_hist,
        history,
        dict(attempts=step, accepted=accepted, contact_rejections=rejected),
    )


def save_trajectories(out, model, unit, matrix, frames, times, best, history):
    """Keep physical MD time and the RMC search path in different trajectories."""
    copies = round(np.linalg.det(matrix))
    with (out / "md_unitcell.xyz").open("w", encoding="ascii") as md:
        for index, frac in enumerate(frames):
            stamp = "" if times[index] is None else f" Time={float(times[index]):.16g}"
            write_xyz(
                md,
                unit.cell,
                wrap(frac @ matrix),
                model,
                np.full(len(frac), index),
                f"MD={index + 1} copies={copies}{stamp}",
            )
    with (
        (out / "rmc_supercell.xyz").open("w", encoding="ascii") as large,
        (out / "rmc_unitcell.xyz").open("w", encoding="ascii") as folded,
    ):
        for snapshot in history:
            frac = snapshot.positions(frames)
            metadata = f"RMC_step={snapshot.step}"
            write_xyz(large, model.cell, frac, model, snapshot.source, metadata)
            write_xyz(
                folded,
                unit.cell,
                wrap(frac @ matrix),
                model,
                snapshot.source,
                f"{metadata} copies={copies}",
            )
    frac = best.positions(frames)
    with (out / "best.xyz").open("w", encoding="ascii") as stream:
        write_xyz(stream, model.cell, frac, model, best.source, f"RMC_step={best.step}")
    folded = wrap(frac @ matrix)
    residual = (frac @ model.cell - folded @ unit.cell) @ np.linalg.inv(unit.cell)
    error = float(np.max(np.abs(residual - np.rint(residual))))
    if error > 1e-4:
        raise ArithmeticError("Folding does not preserve periodic equivalence.")
    write_cloud(
        out / "unitcell_accumulated_atoms.cif", unit.cell, [folded], model.species, copies, 1
    )
    samples = (wrap(h.positions(frames) @ matrix) for h in history)
    write_cloud(
        out / "rmc_accumulated.cif", unit.cell, samples, model.species, copies, len(history)
    )
    return error


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(2**20):
            h.update(chunk)
    return h.hexdigest()


def run(args):
    if args.moves < 0 or args.seed < 0 or (args.save_every is not None and args.save_every < 1):
        raise ValueError("Invalid move budget, seed, or snapshot interval.")
    if args.engine == "python" and args.rmcprofile:
        raise ValueError("Choose the native engine to use --rmcprofile.")
    executable = find_executable(args.rmcprofile) if args.engine == "rmcprofile" else None
    unit = read_poscar(args.unit)
    model, matrix = read_model(args.model, unit, args.repeats)
    spectrum = read_spectrum(args.gr, args.targets, args.use_sigma)
    values = dict(pair.split("=") for pair in args.b)
    if len(values) != len(args.b):
        raise ValueError("Repeated --b scattering length override.")
    pdf = PairPDF(
        model,
        spectrum,
        dr=args.dr,
        support=args.support,
        qmin=args.qmin,
        qmax=args.qmax,
        window=args.window,
        qdamp=args.qdamp,
        lengths={k: float(v) for k, v in values.items()},
    )
    out = args.out
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Use an empty --out folder to protect existing files: {out}")

    def histogram(frac, stage):
        if executable is None:
            return pdf.histogram(frac)
        return native_histogram(pdf, spectrum, frac, executable, out / f"{stage}.log")

    print(
        f"{pdf.n} atoms, PDF support {pdf.r[-1]:g} angstrom, periodic tiling {pdf.tile}", flush=True
    )
    with trajectory(args.dump, model, pdf) as (frames, limits, times, rms):
        start = int(np.argmin(rms))
        out.mkdir(exist_ok=True, parents=True)
        print(f"Using complete MD frame {start + 1}/{len(frames)} closest to model.xyz", flush=True)
        first = histogram(frames[start], "initial")
        save_every = args.save_every or max(1, (args.moves + 19) // 20)
        best, incremental, history, stats = optimize(
            pdf, spectrum, frames, limits, start, first, args.moves, args.seed, save_every
        )
        final = best.positions(frames)
        verified = histogram(final, "best")
        if not np.array_equal(verified, incremental):
            raise ArithmeticError("Final histogram differs from the incremental counts.")
        curve = pdf.curve(verified)
        rw = spectrum.rw(curve)
        if not np.allclose(best.rw, rw, rtol=1e-9, atol=1e-8):
            raise ArithmeticError("Final Rw failed full recomputation.")
        closest = contact_limits(final, pdf.cell, pdf.types)
        if np.any(closest < limits - 1e-9):
            raise ArithmeticError("Final hard contact constraint failed.")
        error = save_trajectories(out, model, unit, matrix, frames, times, best, history)
        mapping = site_mapping(model, unit, matrix)
        write_rmc6f(out / "best.rmc6f", pdf, final, mapping=mapping)
        columns = [spectrum.r, spectrum.obs, curve, spectrum.obs - curve]
        header = "r_A,Gobs,Gcalc,Gobs_minus_Gcalc"
        if spectrum.sigma is not None:
            columns.append(spectrum.sigma)
            header += ",sigma"
        np.savetxt(
            out / "fit.csv",
            np.column_stack(columns),
            delimiter=",",
            comments="",
            fmt="%.17g",
            header=header,
        )
        order = ["1-4", "1-10", "full"]
        summary = dict(
            converged=spectrum.converged(rw),
            engine=args.engine,
            **stats,
            input_sha256={k: digest(getattr(args, k)) for k in ("model", "dump", "unit", "gr")},
            seed=args.seed,
            move_budget=args.moves,
            save_every=save_every,
            atoms=pdf.n,
            frames=len(frames),
            initial_md_frame=start + 1,
            initial_rms_to_model_A=rms[start],
            best_atoms_per_md_frame=np.bincount(best.source, minlength=len(frames)).tolist(),
            atom_mapping="id" if model.ids is not None else "row",
            rmc6f_site_mapping="POSCAR" if mapping is not None else "explicit P1",
            supercell_matrix=matrix.tolist(),
            pdf_tiling=pdf.tile.tolist(),
            fold_error_fractional=error,
            periodic_support_A=float(pdf.r[-1]),
            dr_A=args.dr,
            qmin=args.qmin,
            qmax=args.qmax,
            qdamp=args.qdamp,
            window=args.window,
            elements=pdf.labels,
            b_fm=pdf.b.tolist(),
            limits_A=limits.tolist(),
            final_contacts_A=closest.tolist(),
            histogram_verified=True,
            best_pair_count=int(verified.sum()),
            full_range_A=[float(spectrum.r[0]), float(spectrum.r[-1])],
            weighting="1/sigma^2" if args.use_sigma else "uniform",
            points=dict(zip(order, spectrum.points)),
            targets_percent=dict(zip(order, spectrum.targets.tolist())),
            initial_rw_percent=dict(zip(order, history[0].rw.tolist())),
            rw_percent=dict(zip(order, rw.tolist())),
            best_step=best.step,
            snapshots=[dict(step=h.step, rw_percent=h.rw.tolist()) for h in history],
        )
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        "Converged" if summary["converged"] else "Budget exhausted",
        "Best Rw (%)",
        summary["rw_percent"],
        flush=True,
    )
    return summary


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, default=Path("model.xyz"))
    p.add_argument("--dump", type=Path, default=Path("dump.xyz"))
    p.add_argument("--unit", type=Path, default=Path("POSCAR"))
    p.add_argument(
        "--gr", type=Path, default=Path("G.dat"), help="r G(r) [sigma] in angstrom units"
    )
    p.add_argument("--out", type=Path, default=Path("fit"))
    p.add_argument("--repeats", type=int, nargs=3, help="Diagonal repetitions for plain XYZ")
    p.add_argument("--engine", choices=["rmcprofile", "python"], default="rmcprofile")
    p.add_argument("--rmcprofile", type=Path, help="RMCProfile 6.7.9 executable")
    p.add_argument("--b", action="append", default=[], metavar="ELEMENT=FM")
    p.add_argument("--dr", type=float, default=0.005, help="Pair histogram spacing (angstrom)")
    p.add_argument("--support", type=float, help="Pair histogram radius (angstrom)")
    p.add_argument("--window", choices=["lorch", "box"], default="lorch")
    p.add_argument("--qmin", type=float, default=0.45)
    p.add_argument("--qmax", type=float, default=31.5)
    p.add_argument("--qdamp", type=float, default=0.0)
    p.add_argument("--use-sigma", action="store_true")
    p.add_argument(
        "--targets",
        nargs=3,
        type=float,
        default=(3.0, 4.0, 5.0),
        metavar=("RW_1_4", "RW_1_10", "RW_FULL"),
        help="Strict limits in percent",
    )
    p.add_argument("--moves", type=int, default=50000)
    p.add_argument("--save-every", type=int, help="Snapshot interval in attempted moves")
    p.add_argument("--seed", type=int, default=42)
    return p


def main():
    p = parser()
    try:
        summary = run(p.parse_args())
    except (ValueError, OSError, RuntimeError, ArithmeticError) as exc:
        p.error(str(exc))
    return 0 if summary["converged"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
